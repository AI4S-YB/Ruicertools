//! End-to-end equivalence test: `juicer-rs pre` must produce a byte-identical
//! `.hic` to the stock `juicer_tools 1.22` jar.
//!
//! The test generates a deterministic fixture, so it is a real correctness check
//! (Rust vs Java), not merely a Rust regression check.  It is skipped when the
//! reference jar or a JDK is unavailable, so the crate still builds and tests
//! cleanly on a machine without them.

use std::path::{Path, PathBuf};
use std::process::Command;

/// Deterministic 64-bit LCG — no external crates, same sequence everywhere.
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

fn write_fixture(dir: &Path, pairs_per_chrom_pair: usize) {
    // chrom.sizes
    let mut sizes = String::new();
    for (name, len) in CHROMS {
        sizes.push_str(&format!("{}\t{}\n", name, len));
    }
    std::fs::write(dir.join("chrom.sizes"), sizes).unwrap();

    // `pre` requires the input to be grouped by chromosome pair, exactly like
    // real sorted output from a aligner.  Positions are concentrated in the
    // first 40 kb (and mirrored back into a second window) so that cells are
    // hit many times and the encoder has to choose the dense branch as well as
    // the list-of-rows branch.
    let mut rng = Lcg(0x5EED_1234_ABCD_0001);
    let mut out = String::with_capacity(CHROMS.len() * CHROMS.len() * pairs_per_chrom_pair * 60);
    let mut n = 0usize;
    for c1 in 0..CHROMS.len() {
        for c2 in c1..CHROMS.len() {
            let (n1, _l1) = CHROMS[c1];
            let (n2, _l2) = CHROMS[c2];
            for _ in 0..pairs_per_chrom_pair {
                // 40 kb window -> ~40 bins at 1 kb, so 40x40 cells get hammered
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

#[test]
fn pre_n_matches_stock_juicer_tools() {
    let (java, jar) = match (find_java(), stock_jar()) {
        (Some(j), Some(k)) => (j, k),
        _ => {
            eprintln!("skipping: reference jar or JDK not available");
            return;
        }
    };

    let manifest = Path::new(env!("CARGO_MANIFEST_DIR"));
    let dir = manifest.join("target").join("equiv-fixture");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    write_fixture(&dir, 40_000);

    let rust_bin = env!("CARGO_BIN_EXE_juicer-rs");
    let java_s = java.to_string_lossy().to_string();
    let jar_s = jar.to_string_lossy().to_string();
    let res_arg = "25000,5000,1000";

    let run = |argv: &[&str], out: &str| {
        let (prog, extra) = argv.split_first().expect("empty argv");
        let mut c = Command::new(prog);
        c.current_dir(&dir)
            .args(extra)
            .args(["pre", "-n", "-r", res_arg, "pairs.txt", out, "chrom.sizes"]);
        let o = c.output().expect("failed to spawn");
        assert!(
            o.status.success(),
            "{} failed:\n{}\n{}",
            prog,
            String::from_utf8_lossy(&o.stdout),
            String::from_utf8_lossy(&o.stderr)
        );
    };

    run(&[rust_bin], "rust.hic");
    run(&[&java_s, "-Xmx4g", "-jar", &jar_s], "stock.hic");

    let a = std::fs::read(dir.join("stock.hic")).unwrap();
    let b = std::fs::read(dir.join("rust.hic")).unwrap();

    assert_eq!(
        a.len(),
        b.len(),
        "file sizes differ: stock {} vs rust {}",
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
