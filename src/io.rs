//! Byte-level I/O primitives.
//!
//! These mirror two *different* little-endian encoders used by juicer_tools 1.22:
//!
//! * [`LittleEndianOutputStream`] — htsjdk 1.139, used for the `.hic` file itself.
//!   Its `writeString` is **not UTF-8**: it emits `s.charAt(i) as u8`, i.e. the low
//!   8 bits of each UTF-16 code unit, followed by a single NUL.  For ASCII this
//!   coincides with UTF-8, but it must be modelled as char-truncation.
//!   Position tracking is a pure logical counter; it is the file position because
//!   the underlying stream is append-only.
//!
//! * [`BufferedByteWriter`] — IGV 2.4.16, used for compressed block payloads and
//!   for back-patched index entries.  `getBytes()` returns exactly the bytes
//!   written (never the spare capacity).

use std::fs::{File, OpenOptions};
use std::io::{BufWriter, Read, Seek, SeekFrom, Write};
use std::path::Path;

/// A growable little-endian byte buffer (IGV `BufferedByteWriter`).
#[derive(Default, Clone)]
pub struct BufferedByteWriter {
    buf: Vec<u8>,
}

impl BufferedByteWriter {
    /// `new BufferedByteWriter(size)` — Java throws for `size <= 0`.
    pub fn with_capacity(size: usize) -> Self {
        assert!(size > 0, "Buffer size <= 0");
        Self {
            buf: Vec::with_capacity(size),
        }
    }

    #[inline]
    pub fn bytes_written(&self) -> usize {
        self.buf.len()
    }

    /// Exactly the bytes written (`ByteArrayOutputStream.toByteArray()`).
    #[inline]
    pub fn get_bytes(&self) -> &[u8] {
        &self.buf
    }

    #[inline]
    pub fn into_bytes(self) -> Vec<u8> {
        self.buf
    }

    /// `put(int b)` — a single byte, low 8 bits.
    #[inline]
    pub fn put_u8(&mut self, b: u8) {
        self.buf.push(b);
    }

    #[inline]
    pub fn put_slice(&mut self, b: &[u8]) {
        self.buf.extend_from_slice(b);
    }

    #[inline]
    pub fn put_short(&mut self, v: i16) {
        self.buf.extend_from_slice(&(v as u16).to_le_bytes());
    }

    #[inline]
    pub fn put_int(&mut self, v: i32) {
        self.buf.extend_from_slice(&(v as u32).to_le_bytes());
    }

    #[inline]
    pub fn put_long(&mut self, v: i64) {
        self.buf.extend_from_slice(&(v as u64).to_le_bytes());
    }

    /// `putFloat` uses `Float.floatToIntBits`, which canonicalises NaN.  Rust's
    /// `f32::to_bits` already does the same.
    #[inline]
    pub fn put_float(&mut self, f: f32) {
        self.buf.extend_from_slice(&f.to_bits().to_le_bytes());
    }

    #[inline]
    pub fn put_double(&mut self, d: f64) {
        self.buf.extend_from_slice(&d.to_bits().to_le_bytes());
    }
}

/// Java `(short) someFloat`: narrow to `int` (truncate toward zero, NaN -> 0,
/// saturate out-of-range), then take the low 16 bits.
#[inline]
pub fn float_to_short(f: f32) -> i16 {
    (f as i32) as i16
}

/// htsjdk 1.139 `LittleEndianOutputStream` writing into an in-memory buffer.
///
/// Used for the `.hic` header/body/footer, where random-access back-patching is
/// handled by [`HicFileWriter`] rather than here.
#[derive(Default, Clone)]
pub struct LittleEndianOutputStream {
    buf: Vec<u8>,
}

impl LittleEndianOutputStream {
    pub fn new() -> Self {
        Self { buf: Vec::new() }
    }

    pub fn with_capacity(n: usize) -> Self {
        Self {
            buf: Vec::with_capacity(n),
        }
    }

    #[inline]
    pub fn written_count(&self) -> usize {
        self.buf.len()
    }

    #[inline]
    pub fn as_slice(&self) -> &[u8] {
        &self.buf
    }

    #[inline]
    pub fn into_vec(self) -> Vec<u8> {
        self.buf
    }

    #[inline]
    pub fn write_u8(&mut self, b: u8) {
        self.buf.push(b);
    }

    #[inline]
    pub fn write_slice(&mut self, d: &[u8]) {
        self.buf.extend_from_slice(d);
    }

    #[inline]
    pub fn write_short(&mut self, s: i32) {
        self.buf.extend_from_slice(&((s as u16).to_le_bytes()));
    }

    #[inline]
    pub fn write_int(&mut self, i: i32) {
        self.buf.extend_from_slice(&(i as u32).to_le_bytes());
    }

    #[inline]
    pub fn write_long(&mut self, l: i64) {
        self.buf.extend_from_slice(&(l as u64).to_le_bytes());
    }

    #[inline]
    pub fn write_float(&mut self, f: f32) {
        self.buf.extend_from_slice(&f.to_bits().to_le_bytes());
    }

    #[inline]
    pub fn write_double(&mut self, d: f64) {
        self.buf.extend_from_slice(&d.to_bits().to_le_bytes());
    }

    /// htsjdk 1.139: NOT UTF-8.  Writes `s.charAt(i) as u8` then a NUL.
    pub fn write_string(&mut self, s: &str) {
        self.write_bytes_str(s);
        self.buf.push(0);
    }

    /// `writeBytes(String)` — low byte of each UTF-16 code unit, no terminator.
    pub fn write_bytes_str(&mut self, s: &str) {
        for cu in s.encode_utf16() {
            self.buf.push(cu as u8);
        }
    }
}

/// Append-only little-endian writer over a real file, with explicit logical
/// position tracking and support for back-patching.
///
/// This mirrors `LittleEndianOutputStream` + the `RandomAccessFile` patching that
/// `Preprocessor.updateIndexPositions` performs: positions recorded in the footer
/// and block indexes are absolute file offsets, so they must be patched in place
/// once the block payloads have been written.
pub struct HicFileWriter {
    file: BufWriter<File>,
    /// Logical number of bytes written == current file position.
    written: u64,
}

impl HicFileWriter {
    pub fn create<P: AsRef<Path>>(path: P) -> std::io::Result<Self> {
        let f = OpenOptions::new()
            .create(true)
            .truncate(true)
            .write(true)
            .read(true)
            .open(path)?;
        Ok(Self {
            file: BufWriter::with_capacity(4 << 20, f),
            written: 0,
        })
    }

    #[inline]
    pub fn written_count(&self) -> u64 {
        self.written
    }

    #[inline]
    pub fn write_slice(&mut self, d: &[u8]) -> std::io::Result<()> {
        self.file.write_all(d)?;
        self.written += d.len() as u64;
        Ok(())
    }

    #[inline]
    pub fn write_u8(&mut self, b: u8) -> std::io::Result<()> {
        self.file.write_all(&[b])?;
        self.written += 1;
        Ok(())
    }

    #[inline]
    pub fn write_short(&mut self, s: i32) -> std::io::Result<()> {
        self.write_slice(&(s as u16).to_le_bytes())
    }

    #[inline]
    pub fn write_int(&mut self, i: i32) -> std::io::Result<()> {
        self.write_slice(&(i as u32).to_le_bytes())
    }

    #[inline]
    pub fn write_long(&mut self, l: i64) -> std::io::Result<()> {
        self.write_slice(&(l as u64).to_le_bytes())
    }

    #[inline]
    pub fn write_float(&mut self, f: f32) -> std::io::Result<()> {
        self.write_slice(&f.to_bits().to_le_bytes())
    }

    #[inline]
    pub fn write_double(&mut self, d: f64) -> std::io::Result<()> {
        self.write_slice(&d.to_bits().to_le_bytes())
    }

    /// htsjdk 1.139 `writeString`: low byte per UTF-16 code unit, then NUL.
    pub fn write_string(&mut self, s: &str) -> std::io::Result<()> {
        for cu in s.encode_utf16() {
            self.write_u8(cu as u8)?;
        }
        self.write_u8(0)
    }

    /// Overwrite `len` bytes at absolute `offset` without disturbing the
    /// logical end-of-file position.  Equivalent to Java's
    /// `RandomAccessFile.seek` + write, followed by resuming the append.
    pub fn patch_at(&mut self, offset: u64, data: &[u8]) -> std::io::Result<()> {
        self.file.flush()?;
        let f = self.file.get_mut();
        f.seek(SeekFrom::Start(offset))?;
        f.write_all(data)?;
        f.seek(SeekFrom::End(0))?;
        Ok(())
    }

    pub fn finish(mut self) -> std::io::Result<u64> {
        self.file.flush()?;
        Ok(self.written)
    }
}

/// Read a whole file into memory (helper for readers/tests).
pub fn read_file(path: &Path) -> std::io::Result<Vec<u8>> {
    let mut f = File::open(path)?;
    let mut v = Vec::new();
    f.read_to_end(&mut v)?;
    Ok(v)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bbw_layout_matches_java() {
        // Verified against a Java program using the real igv.jar:
        // putInt(0x01020304) putShort(0x0506) putFloat(1.0) put(0x07)
        // put({0x11,0x12}) putLong(0x08090a0b0c0d0e0f) => 21 bytes
        let mut w = BufferedByteWriter::with_capacity(4);
        w.put_int(0x01020304);
        w.put_short(0x0506);
        w.put_float(1.0);
        w.put_u8(0x07);
        w.put_slice(&[0x11, 0x12]);
        w.put_long(0x08090a0b0c0d0e0f);
        assert_eq!(w.bytes_written(), 21);
        assert_eq!(
            w.get_bytes(),
            &[
                0x04, 0x03, 0x02, 0x01, 0x06, 0x05, 0x00, 0x00, 0x80, 0x3f, 0x07, 0x11, 0x12,
                0x0f, 0x0e, 0x0d, 0x0c, 0x0b, 0x0a, 0x09, 0x08
            ]
        );
    }

    #[test]
    fn leos_string_is_not_utf8() {
        // Java writes charAt(i) as byte: U+0141 becomes 0x41, not UTF-8 C5 81.
        let mut w = LittleEndianOutputStream::new();
        w.write_string("\u{141}AB");
        assert_eq!(w.as_slice(), &[0x41, 0x41, 0x42, 0x00]);
    }

    #[test]
    fn float_to_short_narrowing() {
        assert_eq!(float_to_short(3.7), 3);
        assert_eq!(float_to_short(-3.7), -3);
        assert_eq!(float_to_short(32768.0), -32768);
        assert_eq!(float_to_short(65536.0), 0);
        assert_eq!(float_to_short(f32::NAN), 0);
        assert_eq!(float_to_short(1e9), -13824);
    }
}
