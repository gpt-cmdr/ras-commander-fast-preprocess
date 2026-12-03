//! A thread-safe, byte-bounded cache of decoded raster blocks.
//!
//! This is a transitional adapter for a `BlockCache` proposed for terrio-clb. It is generic over the key and the
//! shared value, and holds every value behind an `Arc`, so readers keep using a block after it is
//! evicted. Loads run on the requesting thread, outside the cache lock.
//!
//! **No blocking waits.** A request for a block that another request is loading does not wait
//! for it: it decodes its own copy (counted as `joined`) and the first finished load is kept.
//! Waiting is unsafe under Rayon. Decoders (terrio, hdf5-reader) parallelize internally, and a
//! worker waiting on such nested work may steal another task. If that task needs the block the
//! worker is itself loading, a blocking wait would never return. Duplicate decodes only happen
//! on concurrent first touches of the same block.
//!
//! Eviction is least-recently-used by a logical clock, triggered when the resident bytes exceed
//! the budget after an insertion. A single block larger than the budget is still returned (and
//! evicted at the next insertion). The budget bounds resident decoded blocks only, not decoder
//! transients.

use std::collections::HashMap;
use std::hash::Hash;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, Mutex};
use std::time::Instant;

/// Counters of a [`BlockCache`]; all monotone except `resident_*`.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct CacheStats {
    /// Requests served from a resident block.
    pub hits: u64,
    /// Requests that loaded the block.
    pub misses: u64,
    /// Requests that found the block being loaded elsewhere and decoded their own copy.
    pub joined: u64,
    pub evictions: u64,
    pub failed_loads: u64,
    pub resident_bytes: u64,
    pub resident_blocks: u64,
    pub peak_bytes: u64,
    pub budget_bytes: u64,
    /// Time spent inside loaders, summed over threads.
    pub load_nanos: u64,
}

impl CacheStats {
    /// Fraction of requests served from a resident block.
    pub fn hit_rate(&self) -> f64 {
        let total = self.hits + self.misses + self.joined;
        if total == 0 {
            0.0
        } else {
            self.hits as f64 / total as f64
        }
    }

    pub fn to_json(&self) -> String {
        format!(
            "{{\"hits\":{},\"misses\":{},\"joined\":{},\"evictions\":{},\"failed_loads\":{},\"resident_bytes\":{},\"resident_blocks\":{},\"peak_bytes\":{},\"budget_bytes\":{},\"load_seconds\":{:.6},\"hit_rate\":{:.6}}}",
            self.hits,
            self.misses,
            self.joined,
            self.evictions,
            self.failed_loads,
            self.resident_bytes,
            self.resident_blocks,
            self.peak_bytes,
            self.budget_bytes,
            self.load_nanos as f64 * 1e-9,
            self.hit_rate()
        )
    }
}

enum Slot<V: ?Sized> {
    Ready {
        value: Arc<V>,
        bytes: u64,
        used: u64,
    },
    Loading,
}

struct State<K, V: ?Sized> {
    map: HashMap<K, Slot<V>>,
    clock: u64,
    resident: u64,
}

/// See the module documentation.
pub struct BlockCache<K, V: ?Sized> {
    budget: u64,
    state: Mutex<State<K, V>>,
    hits: AtomicU64,
    misses: AtomicU64,
    joined: AtomicU64,
    evictions: AtomicU64,
    failed: AtomicU64,
    peak: AtomicU64,
    load_nanos: AtomicU64,
}

impl<K: Eq + Hash + Clone, V: ?Sized> BlockCache<K, V> {
    pub fn new(budget_bytes: u64) -> Self {
        Self {
            budget: budget_bytes,
            state: Mutex::new(State {
                map: HashMap::new(),
                clock: 0,
                resident: 0,
            }),
            hits: AtomicU64::new(0),
            misses: AtomicU64::new(0),
            joined: AtomicU64::new(0),
            evictions: AtomicU64::new(0),
            failed: AtomicU64::new(0),
            peak: AtomicU64::new(0),
            load_nanos: AtomicU64::new(0),
        }
    }

    fn lock(&self) -> std::sync::MutexGuard<'_, State<K, V>> {
        self.state.lock().unwrap_or_else(|p| p.into_inner())
    }

    /// The block for `key`, loading it with `load` (returning the value and its byte size) when
    /// it is not resident. See the module documentation for concurrent loads.
    pub fn get_or_load<E: std::fmt::Display>(
        &self,
        key: &K,
        load: impl FnOnce() -> Result<(Arc<V>, u64), E>,
    ) -> Result<Arc<V>, String> {
        let owner = {
            let mut st = self.lock();
            st.clock += 1;
            let now = st.clock;
            match st.map.get_mut(key) {
                Some(Slot::Ready { value, used, .. }) => {
                    *used = now;
                    self.hits.fetch_add(1, Ordering::Relaxed);
                    return Ok(value.clone());
                }
                Some(Slot::Loading) => false,
                None => {
                    st.map.insert(key.clone(), Slot::Loading);
                    true
                }
            }
        };
        if owner {
            self.misses.fetch_add(1, Ordering::Relaxed);
        } else {
            self.joined.fetch_add(1, Ordering::Relaxed);
        }
        let start = Instant::now();
        let loaded = load().map_err(|e| e.to_string());
        self.load_nanos
            .fetch_add(start.elapsed().as_nanos() as u64, Ordering::Relaxed);

        let mut st = self.lock();
        match loaded {
            Ok((value, bytes)) => {
                // A copy that lost the race: hand back the resident one when it exists.
                if let Some(Slot::Ready { value: v, .. }) = st.map.get(key) {
                    return Ok(v.clone());
                }
                st.clock += 1;
                let used = st.clock;
                st.resident += bytes;
                st.map.insert(
                    key.clone(),
                    Slot::Ready {
                        value: value.clone(),
                        bytes,
                        used,
                    },
                );
                self.peak.fetch_max(st.resident, Ordering::Relaxed);
                self.evict(&mut st, key);
                Ok(value)
            }
            Err(e) => {
                self.failed.fetch_add(1, Ordering::Relaxed);
                if owner && matches!(st.map.get(key), Some(Slot::Loading)) {
                    st.map.remove(key);
                }
                Err(e)
            }
        }
    }

    /// Evict least-recently-used resident blocks (never `keep`) until within budget.
    fn evict(&self, st: &mut State<K, V>, keep: &K) {
        while st.resident > self.budget {
            let victim = st
                .map
                .iter()
                .filter_map(|(k, s)| match s {
                    Slot::Ready { used, bytes, .. } if k != keep => {
                        Some((k.clone(), *used, *bytes))
                    }
                    _ => None,
                })
                .min_by_key(|(_, used, _)| *used);
            let Some((k, _, bytes)) = victim else {
                break;
            };
            st.map.remove(&k);
            st.resident -= bytes;
            self.evictions.fetch_add(1, Ordering::Relaxed);
        }
    }

    /// Drop every resident block (readers keep theirs alive through their `Arc`). The counters
    /// are kept. Use it when no later work will read the cached blocks, to return the memory.
    pub fn clear(&self) {
        let mut st = self.lock();
        st.map.retain(|_, s| !matches!(s, Slot::Ready { .. }));
        st.resident = 0;
    }

    pub fn stats(&self) -> CacheStats {
        let st = self.lock();
        let resident_blocks = st
            .map
            .values()
            .filter(|s| matches!(s, Slot::Ready { .. }))
            .count() as u64;
        CacheStats {
            hits: self.hits.load(Ordering::Relaxed),
            misses: self.misses.load(Ordering::Relaxed),
            joined: self.joined.load(Ordering::Relaxed),
            evictions: self.evictions.load(Ordering::Relaxed),
            failed_loads: self.failed.load(Ordering::Relaxed),
            resident_bytes: st.resident,
            resident_blocks,
            peak_bytes: self.peak.load(Ordering::Relaxed),
            budget_bytes: self.budget,
            load_nanos: self.load_nanos.load(Ordering::Relaxed),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::AtomicUsize;

    #[test]
    fn hit_miss_and_lru_eviction() {
        let c: BlockCache<u32, [f32]> = BlockCache::new(8);
        let load = |v: f32| move || Ok::<_, String>((Arc::<[f32]>::from(vec![v]), 4));
        assert_eq!(c.get_or_load(&1, load(1.0)).unwrap()[0], 1.0);
        assert_eq!(c.get_or_load(&2, load(2.0)).unwrap()[0], 2.0);
        // Touch 1 so 2 is the LRU victim.
        c.get_or_load(&1, load(9.0)).unwrap();
        c.get_or_load(&3, load(3.0)).unwrap();
        let s = c.stats();
        assert_eq!((s.hits, s.misses, s.evictions), (1, 3, 1));
        assert_eq!(s.resident_bytes, 8);
        assert_eq!(s.peak_bytes, 12);
        assert_eq!(c.get_or_load(&1, load(9.0)).unwrap()[0], 1.0);
        assert_eq!(c.get_or_load(&2, load(5.0)).unwrap()[0], 5.0);
    }

    #[test]
    fn concurrent_requests_all_succeed_and_keep_one_copy() {
        let c: Arc<BlockCache<u32, [f32]>> = Arc::new(BlockCache::new(1 << 20));
        let loads = Arc::new(AtomicUsize::new(0));
        std::thread::scope(|s| {
            for _ in 0..8 {
                let (c, loads) = (c.clone(), loads.clone());
                s.spawn(move || {
                    let v = c
                        .get_or_load(&7, || {
                            loads.fetch_add(1, Ordering::SeqCst);
                            std::thread::sleep(std::time::Duration::from_millis(50));
                            Ok::<_, String>((Arc::<[f32]>::from(vec![7.0; 4]), 16))
                        })
                        .unwrap();
                    assert_eq!(v.len(), 4);
                });
            }
        });
        let n = loads.load(Ordering::SeqCst);
        assert!((1..=8).contains(&n));
        let s = c.stats();
        assert_eq!(s.misses, 1);
        assert_eq!(s.hits + s.joined, 7);
        assert_eq!(s.joined as usize, n - 1);
        assert_eq!(s.resident_blocks, 1);
        assert_eq!(s.resident_bytes, 16);
    }

    #[test]
    fn failed_load_is_not_cached() {
        let c: BlockCache<u32, [f32]> = BlockCache::new(64);
        assert!(
            c.get_or_load(&1, || Err::<(Arc<[f32]>, u64), _>("boom"))
                .is_err()
        );
        assert!(
            c.get_or_load(&1, || Ok::<_, String>((Arc::<[f32]>::from(vec![1.0]), 4)))
                .is_ok()
        );
        assert_eq!(c.stats().failed_loads, 1);
    }
}
