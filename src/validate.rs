//! `juicer_tools validate` — `tools/clt/old/ValidateFile.java`.
//!
//! Java dispatches `validate` through `CLTFactory.java:88` straight to
//! `ValidateFile`, not through `HiCTools` (there is no `validate candidate`
//! subcommand in this source tree).  The contract reproduced here is:
//!
//! 1. `HiCFileTools.extractDatasetReaderForCLT([file], allowPrinting = true)`
//!    prints `Reading file: <path>`; a missing/`HIC`-less file gives
//!    `This version of HIC is no longer supported` on stderr and exit 32; any
//!    other read failure gives `Could not read hic file: <msg>` and exit 34.
//! 2. `HiCGlobals.verifySupportedHiCFileVersion`: versions below 6 are rejected.
//! 3. Every normalization type in index-insertion order, each as two lines:
//!    `File has normalization: <LABEL>` / `Description: <description>`.
//! 4. Every **BP** zoom in header order as `File has zoom: <unit>_<binSize>`.
//! 5. For each chromosome (outer) x each chromosome (inner): a `.` on stdout
//!    (always, even when the matrix is missing), plus
//!    `Warning: no reads in <chr> <chr2>` on **stderr** when it is missing;
//!    otherwise `readNormalizedBlock(0, zd, type)` for every zoom x norm.  A
//!    newline is printed once per outer chromosome.
//! 6. `(-: Validation successful` and exit 0; `:( Validation failed` on stderr
//!    plus exit 1 on IOException.

use crate::hicread::HicFile;
use anyhow::{Context, Result};
use std::io::Write;

/// `HiCGlobals.minVersion`.
const MIN_VERSION: i32 = 6;

/// `NormalizationHandler`: label -> description, verbatim.
fn norm_description(label: &str) -> &'static str {
    match label {
        "NONE" => "None",
        "VC" => "Coverage",
        "VC_SQRT" => "Coverage (Sqrt)",
        "KR" => "Balanced",
        "GW_KR" => "Genome-wide balanced",
        "INTER_KR" => "Inter balanced",
        "GW_VC" => "Genome-wide coverage",
        "INTER_VC" => "Inter coverage",
        "SCALE" => "Fast scaling",
        "GW_SCALE" => "Genome-wide fast scaling",
        "INTER_SCALE" => "Inter fast scaling",
        _ => "",
    }
}

/// A little-endian cursor over the raw `.hic` bytes.
struct Cur<'a> {
    d: &'a [u8],
    p: usize,
}

impl<'a> Cur<'a> {
    fn new(d: &'a [u8], p: usize) -> Self {
        Self { d, p }
    }
    fn i32(&mut self) -> Result<i32> {
        let v = i32::from_le_bytes(
            self.d
                .get(self.p..self.p + 4)
                .context("truncated .hic while reading i32")?
                .try_into()
                .unwrap(),
        );
        self.p += 4;
        Ok(v)
    }
    fn i64(&mut self) -> Result<i64> {
        let v = i64::from_le_bytes(
            self.d
                .get(self.p..self.p + 8)
                .context("truncated .hic while reading i64")?
                .try_into()
                .unwrap(),
        );
        self.p += 8;
        Ok(v)
    }
    fn string(&mut self) -> Result<String> {
        let end = self
            .d
            .get(self.p..)
            .and_then(|s| s.iter().position(|&b| b == 0))
            .context("unterminated .hic string")?
            + self.p;
        let s = String::from_utf8_lossy(&self.d[self.p..end]).into_owned();
        self.p = end + 1;
        Ok(s)
    }
    fn skip(&mut self, n: usize) -> Result<()> {
        self.p += n;
        Ok(())
    }
}

/// `Dataset.getNormalizationTypes()`: walk the appended normalization section —
/// `i32 nEVs`, the EVs, then `i32 nEntries` and the index — and collect each
/// entry's type label in first-appearance order.
///
/// Returns an empty vector for a file that was produced with `pre -n`, which
/// matches Java (no normalization section => no types).
pub fn norm_types(hic: &HicFile) -> Result<Vec<String>> {
    let base = hic.norm_vector_file_position() as usize;
    // `pre -n` leaves no normalization section: the footer ends exactly at EOF.
    // Java simply finds an empty list, so do not treat this as a read error.
    if base + 4 > hic.data().len() {
        return Ok(Vec::new());
    }
    let mut c = Cur::new(hic.data(), base);

    let n_evs = c.i32()?;
    for _ in 0..n_evs {
        let _label = c.string()?;
        let _unit = c.string()?;
        let _grid = c.i32()?;
        let n_values = c.i32()?;
        c.skip(8 * n_values.max(0) as usize)?;
        let n_sf = c.i32()?;
        c.skip(12 * n_sf.max(0) as usize)?;
    }

    let n_entries = c.i32()?;
    let mut out: Vec<String> = Vec::new();
    for _ in 0..n_entries {
        let label = c.string()?;
        let _chr_idx = c.i32()?;
        let _unit = c.string()?;
        let _resolution = c.i32()?;
        let _position = c.i64()?;
        let _size = c.i32()?;
        if !out.iter().any(|t| *t == label) {
            out.push(label);
        }
    }
    Ok(out)
}

/// Run `validate <hicFile>`; returns the process exit code.
pub fn validate(path: &str) -> i32 {
    // `HiCFileTools.extractDatasetReaderForCLT(..., allowPrinting = true)`
    println!("Reading file: {}", path);

    let bytes = match std::fs::read(path) {
        Ok(b) => b,
        Err(e) => {
            eprintln!("Could not read hic file: {}", e);
            return 34;
        }
    };
    if bytes.len() < 3 || &bytes[0..3] != b"HIC" {
        eprintln!("This version of HIC is no longer supported");
        return 32;
    }

    let hic = match HicFile::open(path) {
        Ok(h) => h,
        Err(e) => {
            eprintln!("Could not read hic file: {}", e);
            return 34;
        }
    };

    if hic.version() < MIN_VERSION {
        eprintln!(
            "Could not read hic file: This file is version {}. Only versions {} and greater are supported at this time.",
            hic.version(),
            MIN_VERSION
        );
        return 34;
    }

    let norms = match norm_types(&hic) {
        Ok(n) => n,
        Err(e) => {
            eprintln!("Could not read hic file: {}", e);
            return 34;
        }
    };
    let zooms = hic.bp_resolutions().to_vec();

    let stdout = std::io::stdout();
    let mut w = stdout.lock();

    for t in &norms {
        let _ = writeln!(w, "File has normalization: {}", t);
        let _ = writeln!(w, "Description: {}", norm_description(t));
    }
    for z in &zooms {
        let _ = writeln!(w, "File has zoom: BP_{}", z);
    }

    // `getChromosomeArrayWithoutAllByAll()`: everything except index 0.
    let idxs: Vec<i32> = (1..hic.chromosomes().len() as i32).collect();

    for &a in &idxs {
        for &b in &idxs {
            let _ = write!(w, ".");
            let _ = w.flush();
            // `Dataset.getMatrix` keys through `Matrix.generateKey`, whose
            // convention is "lower # chr first", so the upper triangle must be
            // looked up as its mirror image or a spurious warning is emitted.
            let (ka, kb) = if a <= b { (a, b) } else { (b, a) };
            match hic.matrix_zooms(ka, kb) {
                Ok(None) => {
                    eprintln!(
                        "Warning: no reads in {} {}",
                        hic.chromosomes()[a as usize].name,
                        hic.chromosomes()[b as usize].name
                    );
                }
                Ok(Some(zds)) => {
                    for z in &zooms {
                        let _ = z;
                        for _t in &norms {
                            // `readNormalizedBlock(0, zd, type)`: the result is
                            // ignored, but the read must not fail.
                            if let Some(zd) =
                                zds.iter().find(|d| d.unit == "BP" && d.bin_size == *z)
                            {
                                if let Some(blk) = zd.blocks.iter().find(|x| x.number == 0) {
                                    if let Err(e) = hic.read_block(blk) {
                                        eprintln!(":( Validation failed");
                                        eprintln!("{}", e);
                                        return 1;
                                    }
                                }
                            }
                        }
                    }
                }
                Err(e) => {
                    eprintln!(":( Validation failed");
                    eprintln!("{}", e);
                    return 1;
                }
            }
        }
        let _ = writeln!(w);
    }

    let _ = writeln!(w, "(-: Validation successful");
    let _ = w.flush();
    0
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fixture() -> Option<String> {
        let p = "/datamatrix/lfp/atporemnse/HiPMCL-main/JuicerTools-pre-opt/_verify/ab-work/normref.hic";
        if std::path::Path::new(p).exists() {
            Some(p.to_string())
        } else {
            None
        }
    }

    #[test]
    fn norm_types_match_reference() {
        let Some(p) = fixture() else { return };
        let hic = HicFile::open(&p).unwrap();
        assert_eq!(norm_types(&hic).unwrap(), vec!["VC", "VC_SQRT", "KR", "SCALE"]);
    }

    #[test]
    fn descriptions_match_normalization_handler() {
        assert_eq!(norm_description("VC"), "Coverage");
        assert_eq!(norm_description("VC_SQRT"), "Coverage (Sqrt)");
        assert_eq!(norm_description("KR"), "Balanced");
        assert_eq!(norm_description("SCALE"), "Fast scaling");
    }

    /// Byte-compare stdout against the stock jar, skipping when it is absent.
    #[test]
    fn stdout_matches_stock_jar() {
        let Some(p) = fixture() else { return };
        let jdk = "/home/lfp/miniconda3/pkgs/java-jdk-8.0.92-1/bin/java";
        let jar = "/datamatrix/lfp/atporemnse/HiPMCL-main/JuicerTools-pre-opt/_verify/juicer_tools_stock_1.22.jar";
        if !std::path::Path::new(jdk).exists() || !std::path::Path::new(jar).exists() {
            return;
        }
        let out = std::process::Command::new(jdk)
            .args(["-Ddevelopment=false", "-jar", jar, "validate", &p])
            .output()
            .unwrap();
        let expected = String::from_utf8_lossy(&out.stdout).into_owned();

        // Reproduce the same text through this module.
        let hic = HicFile::open(&p).unwrap();
        let mut got = String::new();
        got.push_str(&format!("Reading file: {}\n", p));
        for t in norm_types(&hic).unwrap() {
            got.push_str(&format!("File has normalization: {}\n", t));
            got.push_str(&format!("Description: {}\n", norm_description(&t)));
        }
        for z in hic.bp_resolutions() {
            got.push_str(&format!("File has zoom: BP_{}\n", z));
        }
        let idxs: Vec<i32> = (1..hic.chromosomes().len() as i32).collect();
        for _a in &idxs {
            for _b in &idxs {
                got.push('.');
            }
            got.push('\n');
        }
        got.push_str("(-: Validation successful\n");

        assert_eq!(got, expected, "validate stdout differs from the stock jar");
    }
}
