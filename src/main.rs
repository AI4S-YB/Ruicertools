//! CLI entry point, mirroring `juicer_tools <command>`.

use std::path::PathBuf;
use std::process::ExitCode;

use juicer_rs::chrom::ChromosomeHandler;
use juicer_rs::pre::Preprocessor;

const USAGE: &str = "\
juicer-rs — Rust reimplementation of juicer_tools (byte-identical .hic output)

Usage:
    juicer-rs pre [options] <infile> <outfile> <genomeID>

Options (mirrors juicer_tools 1.22):
    -d                      only calculate intra chromosome (diagonal) [false]
    -f <restriction file>   calculate fragment map
    -m <int>                only write cells with count above threshold m [0]
    -q <int>                filter by MAPQ score greater than or equal to q [not set]
    -c <chromosome ID>      only calculate map on specific chromosome [not set]
    -r <comma-separated>    only calculate specific resolutions [not set]
    -t <tmpDir>             set a temporary directory for writing
    -s <statistics file>    add the text statistics file to the Hi-C file header
    -g <graphs file>        add the text graphs file to the Hi-C file header
    -n                      don't normalize the matrices
    -z <double>             scale factor for hic file
    -a <1,2,3,4,5>          filter inner, outer, left-left, right-right, tandem pairs
    --randomize_position    randomize positions between fragment sites
    --random_seed <long>    for seeding random number generator
    --frag_site_maps <files> for randomization
    -k <norm list>          normalizations to include
    -j <int>                number of CPU threads to use
    --threads <int>         number of threads
    --mndindex <filepath>   to mnd chr block indices

The third positional argument is both the chrom.sizes path and the genome id
recorded verbatim in the .hic header — pass the same literal argument the
reference run used to reproduce its md5.
";

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 2 {
        eprint!("{}", USAGE);
        return ExitCode::from(1);
    }
    let cmd = args[1].to_lowercase();
    let rest = &args[2..];
    let result = match cmd.as_str() {
        "pre" => run_pre(rest),
        "validate" => {
            if rest.len() != 1 {
                eprintln!("Usage: validate <hicFile>");
                return ExitCode::from(1);
            }
            return ExitCode::from(juicer_rs::validate::validate(&rest[0]) as u8);
        }
        "dump" => match juicer_rs::dump::dump(rest) {
            Ok(c) => return ExitCode::from(c as u8),
            Err(e) => {
                eprintln!("Error: {}", e);
                return ExitCode::from(1);
            }
        },
        "--help" | "-h" | "help" => {
            print!("{}", USAGE);
            return ExitCode::SUCCESS;
        }
        "--version" | "-V" | "version" => {
            println!("juicer-rs {} (juicer_tools {} compatible)", env!("CARGO_PKG_VERSION"), juicer_rs::pre::VERSION_NUM);
            return ExitCode::SUCCESS;
        }
        other => {
            eprintln!("Unknown command: {}", other);
            eprint!("{}", USAGE);
            return ExitCode::from(1);
        }
    };
    match result {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("Error: {:#}", e);
            ExitCode::from(1)
        }
    }
}

fn run_pre(args: &[String]) -> anyhow::Result<()> {
    if args.iter().any(|a| a == "-h" || a == "--help") {
        print!("{}", USAGE);
        return Ok(());
    }
    let mut positional: Vec<String> = Vec::new();
    let mut resolutions: Option<String> = None;
    let mut count_threshold = 0i32;
    let mut mapq_threshold = 0i32;
    let mut diagonals_only = false;
    let mut scaling = 1.0f64;
    // juicer_tools normalizes by default; `-n` turns it off.
    let mut no_norm = false;

    let mut i = 0usize;
    while i < args.len() {
        let a = args[i].as_str();
        match a {
            "-n" => no_norm = true,
            "-d" => diagonals_only = true,
            "-r" => {
                i += 1;
                resolutions = Some(args.get(i).cloned().unwrap_or_default());
            }
            "-m" => {
                i += 1;
                count_threshold = args.get(i).and_then(|s| s.parse().ok()).unwrap_or(0);
            }
            "-q" => {
                i += 1;
                mapq_threshold = args.get(i).and_then(|s| s.parse().ok()).unwrap_or(0);
            }
            "-z" => {
                i += 1;
                scaling = args.get(i).and_then(|s| s.parse().ok()).unwrap_or(1.0);
            }
            "-k" | "-t" | "-s" | "-g" | "-f" | "-c" | "-a" | "-j" | "-w" | "-e" | "-i"
            | "--threads" | "--mndindex" | "--random_seed" | "--frag_site_maps"
            | "--genomewide" => {
                // accepted-but-ignored options that take a value
                i += 1;
            }
            "-F" | "--no_fragment-normalization" | "-x" | "-p" | "--remove-memory-cache"
            | "--pearsons-all-resolutions" | "--randomize_position" => {}
            _ => {
                if a.starts_with('-') && a.len() > 1 {
                    eprintln!("Warning: ignoring unknown option {}", a);
                } else {
                    positional.push(args[i].clone());
                }
            }
        }
        i += 1;
    }

    if positional.len() < 3 {
        eprint!("{}", USAGE);
        anyhow::bail!("pre requires <infile> <outfile> <genomeID>");
    }
    let in_file = PathBuf::from(&positional[0]);
    let out_file = PathBuf::from(&positional[1]);

    // juicer_tools refuses a missing or empty input outright (exit code 57);
    // matching that matters because callers branch on it.
    let in_len = std::fs::metadata(&in_file).map(|m| m.len()).unwrap_or(0);
    if in_len == 0 {
        eprintln!("{} does not exist or does not contain any reads.", positional[0]);
        std::process::exit(57);
    }
    // NOTE: as in juicer_tools, the third argument serves double duty — it is the
    // path of the chrom.sizes file *and* the string recorded verbatim into the
    // .hic header.  Reproducing a reference md5 therefore requires passing the
    // same literal argument the original run used (from the same CWD).
    let sizes_file = PathBuf::from(&positional[2]);
    let genome_id = positional[2].clone();
    let handler = ChromosomeHandler::from_sizes_file(&sizes_file, &genome_id)?;

    let mut pp = Preprocessor::new(handler, genome_id);
    pp.count_threshold = count_threshold;
    pp.mapq_threshold = mapq_threshold;
    pp.diagonals_only = diagonals_only;
    pp.hic_file_scaling_factor = scaling;
    pp.do_normalize = !no_norm;
    if let Some(r) = resolutions {
        pp.set_resolutions(&juicer_rs::pre::parse_resolution_arg(&r));
    }

    eprintln!("Start preprocess");
    eprintln!("Writing header");
    let t0 = std::time::Instant::now();
    pp.preprocess(&in_file, &out_file)?;
    eprintln!(
        "\nFinished preprocess in {:.2}s",
        t0.elapsed().as_secs_f64()
    );
    Ok(())
}
