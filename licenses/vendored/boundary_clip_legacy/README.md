# Clipper port: license texts

`crates/ras-preprocess-stage4/src/mods/clipper/` is the classic Clipper 6 integer polygon
clipping core, ported unchanged (apart from a local `IntPoint` type) from
`ras-commander-fast-map` (`src/boundary_clip_legacy/`, MIT). That code adapts the Rust core of
solidmesh-clipper 0.2.0 (Lars Brubaker, BSD-2-Clause), itself a port of Angus Johnson's
Clipper (Boost Software License 1.0). Its sort routines follow Microsoft's reference-source
`ArraySortHelper` (MIT). `crates/ras-preprocess-stage4/src/mods/buffer.rs` implements
Clipper 6.4.2's `ClipperOffset` algorithm.

The files in this folder are copied from `ras-commander-fast-map`'s
`licenses/vendored/boundary_clip_legacy/`:

- `LICENSE-solidmesh-clipper-BSD-2-Clause.txt`: the solidmesh-clipper package license.
- `solidmesh-clipper-THIRD_PARTY_NOTICES.md`: solidmesh-clipper's notice.
- `LICENSE-Clipper-BSL-1.0.txt`: the Clipper license.
- `LICENSE-Microsoft-MIT.txt`: the Microsoft reference-source license.
- `UPSTREAM.json`: upstream locations and checksums, as recorded by ras-commander-fast-map.

See also [THIRD_PARTY_NOTICES](../../../THIRD_PARTY_NOTICES).
