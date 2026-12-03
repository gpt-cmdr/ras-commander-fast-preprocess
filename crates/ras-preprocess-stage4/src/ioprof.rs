//! Lightweight I/O profiling: wall time plus this process's read counters per phase.
//!
//! On Windows the counters come from `GetProcessIoCounters`. They count every read request the
//! process issued (`ReadFile` and memory-mapped page-ins are not distinguished), including reads
//! served from the system file cache, so `read_bytes` is requested bytes, not device traffic.
//! Comparing a run on a file that is not in the cache (for example the first run after an
//! unbuffered `robocopy /J` copy) with a repeat run separates device time from cached time.
//! Elsewhere the counters read zero and only wall time is recorded.

use std::time::Instant;

use serde::Serialize;

/// A point-in-time reading of the process I/O counters.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct IoCounters {
    pub read_ops: u64,
    pub read_bytes: u64,
    pub write_ops: u64,
    pub write_bytes: u64,
}

#[cfg(windows)]
mod sys {
    #[repr(C)]
    #[derive(Default)]
    pub struct IoCountersRaw {
        pub read_operation_count: u64,
        pub write_operation_count: u64,
        pub other_operation_count: u64,
        pub read_transfer_count: u64,
        pub write_transfer_count: u64,
        pub other_transfer_count: u64,
    }
    #[link(name = "kernel32")]
    unsafe extern "system" {
        pub fn GetCurrentProcess() -> *mut core::ffi::c_void;
        pub fn GetProcessIoCounters(
            process: *mut core::ffi::c_void,
            counters: *mut IoCountersRaw,
        ) -> i32;
    }
}

impl IoCounters {
    /// The current process counters (zero where unsupported).
    pub fn now() -> Self {
        #[cfg(windows)]
        {
            let mut raw = sys::IoCountersRaw::default();
            // SAFETY: a pseudo-handle for the current process and a correctly sized out struct.
            let ok = unsafe { sys::GetProcessIoCounters(sys::GetCurrentProcess(), &mut raw) };
            if ok != 0 {
                return Self {
                    read_ops: raw.read_operation_count,
                    read_bytes: raw.read_transfer_count,
                    write_ops: raw.write_operation_count,
                    write_bytes: raw.write_transfer_count,
                };
            }
        }
        Self::default()
    }

    pub fn since(&self, earlier: &Self) -> Self {
        Self {
            read_ops: self.read_ops.saturating_sub(earlier.read_ops),
            read_bytes: self.read_bytes.saturating_sub(earlier.read_bytes),
            write_ops: self.write_ops.saturating_sub(earlier.write_ops),
            write_bytes: self.write_bytes.saturating_sub(earlier.write_bytes),
        }
    }
}

/// One measured phase.
#[derive(Debug, Clone, Default, Serialize)]
pub struct Phase {
    pub name: String,
    pub seconds: f64,
    pub read_ops: u64,
    pub read_bytes: u64,
    /// Bytes produced by the phase after decompression, when the phase knows it.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub decoded_bytes: Option<u64>,
}

/// A running phase; [`PhaseTimer::finish`] turns it into a [`Phase`].
pub struct PhaseTimer {
    name: String,
    t0: Instant,
    io0: IoCounters,
}

impl PhaseTimer {
    pub fn start(name: impl Into<String>) -> Self {
        Self {
            name: name.into(),
            t0: Instant::now(),
            io0: IoCounters::now(),
        }
    }

    pub fn finish(self, decoded_bytes: Option<u64>) -> Phase {
        let io = IoCounters::now().since(&self.io0);
        Phase {
            name: self.name,
            seconds: self.t0.elapsed().as_secs_f64(),
            read_ops: io.read_ops,
            read_bytes: io.read_bytes,
            decoded_bytes,
        }
    }
}

/// Sum phases whose name starts with `prefix`.
pub fn total(phases: &[Phase], prefix: &str) -> Phase {
    let mut t = Phase {
        name: format!("{prefix}*"),
        ..Default::default()
    };
    for p in phases.iter().filter(|p| p.name.starts_with(prefix)) {
        t.seconds += p.seconds;
        t.read_ops += p.read_ops;
        t.read_bytes += p.read_bytes;
        if let Some(d) = p.decoded_bytes {
            *t.decoded_bytes.get_or_insert(0) += d;
        }
    }
    t
}
