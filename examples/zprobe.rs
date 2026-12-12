// Compress a file with zlib level 6 (== Java `new Deflater()`), for byte-comparison.
use std::io::{Read, Write};
fn main() -> anyhow::Result<()> {
    let a: Vec<String> = std::env::args().collect();
    let data = std::fs::read(&a[1])?;
    let mut e = flate2::write::ZlibEncoder::new(Vec::new(), flate2::Compression::new(6));
    e.write_all(&data)?;
    let out = e.finish()?;
    std::fs::write(&a[2], &out)?;
    println!("rust flate2(zlib backend): {} -> {}", data.len(), out.len());
    Ok(())
}
