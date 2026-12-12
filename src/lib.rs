//! `juicer-rs` — a Rust reimplementation of selected `juicer_tools` commands.
//!
//! Design goal: the `.hic` files it writes are **byte-for-byte identical** to
//! those produced by `juicer_tools 1.22.01`.  Compatibility at the level of
//! `dump` output is explicitly not sufficient: third-party readers depend on the
//! physical record order in the Body and on the exact zlib streams, so every
//! serialisation step here mirrors the Java original instruction for instruction.
//!
//! Verified equivalences (see `tests/` and the crate README):
//!
//! * zlib level 6 from `flate2` with the **system libz** backend is byte-identical
//!   to Java's `new Deflater()` + `DEFAULT_COMPRESSION`.
//! * `BufferedByteWriter` and htsjdk 1.139 `LittleEndianOutputStream` are both
//!   little-endian; their string encoders differ and both are modelled.
//! * The whole-genome (`All`/`All`, key `"0_0"`) matrix record must be the first
//!   Body record — readers reject files where it is not.

pub mod chrom;
pub mod dump;
pub mod ev;
pub mod hicread;
pub mod io;
pub mod matrix;
pub mod norm;
pub mod pairs;
pub mod pre;
pub mod validate;
