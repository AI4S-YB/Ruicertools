//! End-to-end equivalence test for `juicer-rs pre` **with normalization**:
//! the output must be byte-identical to `juicer_tools 1.22 pre` (no `-n`).
//!
//! Uses the committed 199,999-pair fixture in
//! `JuicerTools-pre-opt/_verify/ab-work/` when present (that is the fixture the
//! reference `.hic` was generated from); otherwise it falls back to a small
//! deterministic generated fixture, so the test still exercises the code path.
//!
//! Skipped when the reference jar or a JDK is unavailable.

use std::path::{Path, PathBuf};
use std::process::Command;

fn find_java() -> Option<PathBuf> {
    if let Ok(j) = std::env::var("JAVA8_HOME") {
        let p = PathBuf::from(j).join("bin/java");
        if p.exists() {
            return Some(p);
        }
    }
    for cand in [
        "/home/lfp/miniconda3/pkgs/java-jdk-8.0.92-1/bin/java",
        "/usr/bin/java",
        "/usr/lib/jvm/default/bin/java",
    ] {
        let p = PathBuf::from(cand);
        if p.exists() {
            return Some(p);
        }
    }
    None
}

fn stock_jar() -> Option<PathBuf> {
    let manifest = Path::new(env!("CARGO_MANIFEST_DIR"));
    for rel in [
        "../JuicerTools-pre-opt/_verify/juicer_tools_stock_1.22.jar",
        "../_verify/juicer_tools_stock_1.22.jar",
    ] {
        let p = manifest.join(rel);
        if p.exists() {
            return Some(p);
        }
    }
    None
}

struct Lcg(u64);
impl Lcg {
    fn next(&mut self) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        self.0
    }
    fn below(&mut self, n: u64) -> u64 {
        (self.next() >> 11) % n
    }
}

const CHROMS: [(&str, u64); 3] = [("chr1", 1_000_000), ("chr2", 1_000_000), ("chr3", 500_000)];

fn generate_fixture(dir: &Path, pairs_per_chrom_pair: usize) {
    let mut sizes = String::new();
    for (name, len) in CHROMS {
        sizes.push_str(&format!("{}\t{}\n", name, len));
    }
    std::fs::write(dir.join("chrom.sizes"), sizes).unwrap();

    let mut rng = Lcg(0x5EED_1234_ABCD_0001);
    let mut out = String::new();
    let mut n = 0usize;
    for c1 in 0..CHROMS.len() {
        for c2 in c1..CHROMS.len() {
            let (n1, _) = CHROMS[c1];
            let (n2, _) = CHROMS[c2];
            for _ in 0..pairs_per_chrom_pair {
                let p1 = if rng.below(10) == 0 {
                    rng.below(400_000) + 1
                } else {
                    rng.below(40_000) + 1
                };
                let p2 = if rng.below(10) == 0 {
                    rng.below(400_000) + 1
                } else {
                    rng.below(40_000) + 1
                };
                out.push_str(&format!(
                    "r{} {} {} {} 0 {} {} {} 0 30 30\n",
                    n,
                    rng.below(2),
                    n1,
                    p1,
                    rng.below(2),
                    n2,
                    p2,
                ));
                n += 1;
            }
        }
    }
    std::fs::write(dir.join("pairs.txt"), out).unwrap();
}

#[test]
fn pre_with_normalization_matches_stock_juicer_tools() {
    let manifest = Path::new(env!("CARGO_MANIFEST_DIR"));
    let dir = manifest.join("target").join("norm-fixture");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();

    // The committed fixture comes with the reference `.hic` produced by
    // `juicer_tools 1.22 pre pairs.txt normref.hic chrom.sizes` (no `-n`).
    let committed = manifest.join("../JuicerTools-pre-opt/_verify/ab-work");
    let expected = dir.join("expected.hic");
    if committed.join("pairs.txt").exists()
        && committed.join("chrom.sizes").exists()
        && committed.join("normref.hic").exists()
    {
        std::fs::copy(committed.join("pairs.txt"), dir.join("pairs.txt")).unwrap();
        std::fs::copy(committed.join("chrom.sizes"), dir.join("chrom.sizes")).unwrap();
        std::fs::copy(committed.join("normref.hic"), &expected).unwrap();
    } else {
        let (java, jar) = match (find_java(), stock_jar()) {
            (Some(j), Some(k)) => (j, k),
            _ => {
                eprintln!(
                    "skipping: neither the committed reference nor a JDK + reference jar are available"
                );
                return;
            }
        };
        generate_fixture(&dir, 40_000);
        let o = Command::new(&java)
            .current_dir(&dir)
            .args(["-Xmx4g", "-jar"])
            .arg(&jar)
            .args(["pre", "pairs.txt", "expected.hic", "chrom.sizes"])
            .output()
            .expect("failed to spawn stock jar");
        assert!(
            o.status.success(),
            "stock jar failed:\n{}\n{}",
            String::from_utf8_lossy(&o.stdout),
            String::from_utf8_lossy(&o.stderr)
        );
    }

    let pairs = dir.join("pairs.txt");
    let sizes = dir.join("chrom.sizes");

    // Rust, in-process (main.rs owns the CLI wiring of `-n`).
    let handler =
        juicer_rs::chrom::ChromosomeHandler::from_sizes_file(&sizes, "chrom.sizes").unwrap();
    let mut pp = juicer_rs::pre::Preprocessor::new(handler, "chrom.sizes".to_string());
    pp.do_normalize = true;
    pp.preprocess(&pairs, &dir.join("rust_norm.hic"))
        .expect("rust pre failed");

    let a = std::fs::read(&expected).unwrap();
    let b = std::fs::read(dir.join("rust_norm.hic")).unwrap();

    assert_eq!(
        a.len(),
        b.len(),
        "file sizes differ: reference {} vs rust {}",
        a.len(),
        b.len()
    );
    if a != b {
        let first = a.iter().zip(b.iter()).position(|(x, y)| x != y).unwrap();
        let differing = a.iter().zip(b.iter()).filter(|(x, y)| x != y).count();
        panic!(
            "outputs differ: first difference at byte {}, {} of {} bytes differ",
            first,
            differing,
            a.len()
        );
    }
}
