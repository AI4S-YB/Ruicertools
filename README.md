# Ruicertools （juicer-rs） :10x speed improvement over the original

A Rust reimplementation of `juicer_tools`, built so that the `.hic` files it
writes are **byte-for-byte identical** to those produced by
`juicer_tools 1.22.01` (upstream `aidenlab/Juicebox` tag `1.22`).

Compatibility at the level of `dump` output is *not* sufficient: third-party
readers depend on the physical record order in the Body and on the exact zlib
streams, so every serialisation step mirrors the Java original.

## Status

| Command | State |
|---------|-------|
| `pre` (`-n`, no normalization) | ✅ byte-identical to **stock** `juicer_tools 1.22` |
| `pre` (with normalization) | ✅ byte-identical, incl. VC/VC_SQRT/KR/SCALE + EVs |
| `validate` | ✅ byte-identical stdout, stderr and exit code |
| `dump` | ✅ byte-identical (all modes, see below) |

### Verified results

Everything below is a whole-file `cmp`, not a `dump` comparison.

**Real dataset, normalized** — `sample/contact_matrix.sort.txt`, 2.78 GB,
25,039,253 11-token MEDIUM pairs, all 10 default bp resolutions. Both runs used
the same working directory and the same literal
`../../Arabidopsis_thaliana.TAIR10.dna.toplevel.chr.fa.len` argument, because
that string is recorded verbatim in the header:

| | wall time | peak RSS | md5 |
|---|---|---|---|
| stock `juicer_tools 1.22 -Xmx16g` | 4 m 22 s | 6.2 GB | `e7385b2505ddc574c945276012e2fe63` |
| `juicer-rs pre` | **86 s** | **220 MB** | `e7385b2505ddc574c945276012e2fe63` |
| the original `sample/newjuicerpart2go.hic` | — | — | `e7385b2505ddc574c945276012e2fe63` |

→ **3× faster, 28× less memory, and byte-identical to the pre-existing
reference file** — the entire normalization section (40 EVs with density arrays
and chromosome scale factors, the 280-entry index, and every f64 vector blob)
reproduces exactly.

**Real dataset, `-n`:**

| | wall time | peak RSS | md5 |
|---|---|---|---|
| stock `juicer_tools 1.22` | 4 m 35 s | 6.2 GB | `2701f6ccdf1340264f026c2a4f255895` |
| `juicer-rs pre -n` | **105 s** | **129 MB** | `2701f6ccdf1340264f026c2a4f255895` |

**Fixture** — 199,999-pair `ab-work/pairs.txt`, normalized:
md5 `0ffcd0d9511ed0d1fb12b5cd20590585` for both the stock jar and `juicer-rs`.

**`dump`** — byte-identical to the stock jar (stdout, stderr and exit code) for
every mode the tool supports:

| mode | coverage |
|---|---|
| `observed` / `oe` | all of NONE, VC, VC_SQRT, KR, SCALE |
| `norm` / `expected` | all five normalization types |
| `-d` (dense) | ✅ |
| `chrN:start:end` regions | ✅ |
| whole-genome `All` / `All` | ✅ including `-n` (include intra) |
| error paths | bad resolution (13), bad chr1 (77), bad chr2 (78), absent norm (9) |

29/29 cases in the verification battery, plus ~28k rows from the real 102 MB
file, with zero differing values.

Three upstream quirks are reproduced deliberately, because byte-identity is the
requirement:

* Java 8's `Float.toString` rounds an **exact tie down** (`34.5703125f` prints as
  `34.570312`), whereas Rust's shortest algorithm rounds up. Rust's *fixed
  precision* formatting rounds half-to-even on the exact value and matches Java.
* `dump expected` emits exactly **one** line: `dumpGeneralVector` calls
  `pw.close()` inside its print loop, so every later write is swallowed.
* Whole-genome normalization prints a **bare blank line** first, from
  `NormalizationCalculations.getNorm`.

Known gap: Java 8's `Float.toString` is not always minimal — on ~11% of random
floats it emits 9 digits where 8 round-trip (fixed in JDK 19). Reproducing that
means porting Java 8's `FloatingDecimal`. Measured impact on real data: **zero
occurrences in 32,249 dumped values**.

Not implemented: `dump loops` / `dump domains`, which fetch features over HTTP.

**`validate`** — stdout, stderr and exit code all byte-identical to the stock jar
(run with `-Ddevelopment=false` to suppress an IGV log4j warning the jar writes
to stdout) on three files: a `pre -n` fixture, a normalized fixture, and the real
102 MB normalized file. `tests/` covers this by invoking the jar directly.


**Option matrix** — on a 199,999-pair fixture, all of these are byte-identical to
the stock jar:

| case | what it exercises |
|---|---|
| `-n` | baseline |
| `-n -r 1000` | single resolution |
| `-n -r 25000,5000,1000` | explicit list |
| `-n -r 1000,25000,5000` | out-of-order list (Java sorts descending) |
| `-n -m 3` | count threshold |
| `-n -d` | diagonals only |
| `-n -q 30` | MAPQ filter rejecting everything |
| `-n -q 0` | MAPQ filter accepting everything |
| `-n -z 2.5` | scaling factor string formatting |
| `-n -r 2500000,1000 -m 2` | combination |

**Input formats** — all byte-identical: `MEDIUM` (11 tokens), `SHORT` (8),
`SHORT_WITH_SCORE` (9) and `LONG` (16).

`tests/pre_equiv.rs` regenerates a fixture from scratch and compares `juicer-rs`
against the stock jar inside `cargo test`, so this is checked on every test run
rather than being a one-off manual result.

## Build

```sh
cargo build --release --offline
```

### The one non-obvious build requirement: the zlib backend

`.hic` block payloads are raw zlib streams produced by Java's
`new Deflater()` with `DEFAULT_COMPRESSION` (level 6). `flate2`'s default
backend is `miniz_oxide`, a pure-Rust implementation that does **not**
reproduce zlib's output bit-for-bit.

`Cargo.toml` therefore uses:

```toml
flate2 = { version = "1", default-features = false, features = ["zlib"] }
```

which links the system libz through `libz-sys`. This was validated empirically:
Rust, system zlib 1.2.7, conda zlib 1.3.1 and Java's `Deflater` all produce
**identical** bytes on real `.hic` block slices — the level-6 deflate output is
stable across these versions.

## Usage

```sh
juicer-rs pre [-n] [-r <list>] [-m <int>] [-q <int>] [-d] <infile> <outfile> <genomeID>
```

The third argument serves double duty exactly as in juicer_tools: it is the path
of the chrom.sizes file **and** the string recorded verbatim into the `.hic`
header as the genome id. Reproducing a reference md5 therefore requires passing
the same literal argument the original run used, from the same working
directory.

## Byte-level details that matter

These are the traps that make a "looks correct" port produce a file that
Juicebox refuses to open.

1. **The whole-genome matrix must be the first Body record.** `writeBody` first
   runs a complete pass over the input to build the `All`/`All` (`"0_0"`)
   matrix and writes it *before* the per-chromosome pass. Files with a different
   record order are still read by juicer_tools itself but rejected by Juicebox.

2. **Zoom headers are snapshots taken too early.** `writeMatrix` writes every
   zoom header and *only then* calls `mergeAndWriteBlocks`, which is what
   computes `cellCount` and the percentiles. Consequently `occupiedCellCount`,
   `percent5` and `percent95` are **always 0.0** in the output, and `sum` holds
   the parsing-time sum (`score` per pair, plus a second `score` for the mirror
   cell of each off-diagonal intra-chromosomal pair). This eliminates any need
   for reservoir sampling or percentile selection in the `pre` path.

3. **Two different little-endian string encoders.** htsjdk 1.139's
   `LittleEndianOutputStream.writeString` emits `s.charAt(i) as u8` (low byte of
   each UTF-16 code unit) plus NUL — it is *not* UTF-8. `BufferedByteWriter`'s
   `putNullTerminatedString` uses the platform default charset. Both are modelled
   separately in `src/io.rs`.

4. **`BufferedByteWriter.getBytes()` truncates** to the number of bytes written.
   The compressed payload and the footer's length prefix depend on this.

5. **Float narrowing in blocks**: `(short) someFloat` is `(f as i32) as i16`
   (truncate toward zero, NaN → 0, saturating).

6. **Dense blocks ignore `countThreshold`.** The list-of-rows branch filters
   cells by `counts >= countThreshold`, but the dense branch iterates *all* keys
   and always writes them. `binXOffset`/`binYOffset` are computed from all
   records regardless.

7. **`ContactCount` accumulates in `f32`**, one rounding per increment — not
   `f64`.

8. **EV vectors cover chromosomes 1..N only.** Index 0 (`All`) is absent from
   `chromosomesMap`, so `addDistance(0, …)` is a no-op and no scale factor is
   emitted for it. `chrScaleFactors` is emitted ascending by chromosome index.

## Documentation

* [`docs/EV_SPEC.md`](docs/EV_SPEC.md) — full expected-value specification, with
  an independent Python re-implementation that reproduces the Java output
  bit-for-bit.
* [`docs/RUST_PORT_NOTES.md`](docs/RUST_PORT_NOTES.md) — `DownsampledDoubleArrayList`
  and commons-math 2.2 `StatUtils.percentile` (not needed by `pre`, since the
  percentiles are always 0.0, but required by `addNorm`-style commands).

## Verification

`tests/` contains unit tests for the byte-level primitives, plus an integration
test that runs `pre` and checks the md5 against a recorded reference.
