# rrad

`rrad` is the RAD companion R package for SIRUP. It embeds the
[RAD](https://github.com/indianewok/rad) C++ engines for demultiplexing,
layout and barcode whitelist discovery, spatial assignment, and tagged-read
reformatting. Native code is
compiled during installation; no separate `rad` executable is required.

The package also provides streaming FASTQ readers and compact read tables for
identifiers, sequences, and Phred qualities. It is intended for Linux and macOS.

**Important: this package is still in development as I work to port over all 
of the cool features from RAD into its R version; if any issues come up, please let me
know ASAP!**

## Docs map

| Need | Where to start |
| --- | --- |
| Install rrad and check the native build | [Installation](#installation) |
| Run the C++ RAD test dataset end to end in R | [scTagger test-data vignette](vignettes/rrad-sctagger.Rmd) |
| Try the workflow offline with a small example | [Offline workflow vignette](vignettes/rrad-workflow.Rmd) |
| Check function arguments, input formats, and outputs | `?rad_scan_wl`, `?rad_demux`, `?rad_reformat` |
| Understand RAD layouts and whitelist roles | [RAD layouts and whitelists](https://github.com/indianewok/rad/blob/main/docs/layouts-and-whitelists.md) |

## Installation

Install the published GitHub release:

```r
install.packages("remotes")
remotes::install_github("indianewok/rrad@v1.2.2")
```

For the current development version with both vignettes:

```r
install.packages(c("remotes", "knitr", "rmarkdown"))
remotes::install_github("indianewok/rrad", build_vignettes = TRUE)
```

Building the vignettes also requires Pandoc (available with RStudio or as a
standalone installation). Omit `build_vignettes = TRUE` to install without
building the guides.

Source installation requires R >= 4.0.0, a 64-bit GCC or Clang C++17 compiler
with unsigned 128-bit integer support, GNU make, zlib development headers,
and POSIX threads. Configuration verifies the required compiler features.
R dependencies are installed by `remotes`.

- On macOS, install R and Apple's Command Line Tools (`xcode-select --install`).
  The default build uses one native worker and does not require a separate
  OpenMP runtime.
- On Debian or Ubuntu, install R's development tools and zlib headers, for
  example `sudo apt-get install r-base-dev zlib1g-dev`. Linux builds use R's
  configured OpenMP support when it passes the compiler and runtime probes.

To force a serial installation, set `Sys.setenv(RRAD_OPENMP = "no")` before
installing. `RRAD_OPENMP=yes` requires a working OpenMP toolchain and fails
configuration if it is unavailable; it is intended for explicitly configured
compilers. On macOS, the compiler and OpenMP runtime must be compatible; see
the [R project OpenMP guidance](https://mac.r-project.org/openmp/). The default
serial installation does not require that setup. Unset the variable to return
to the platform default.

Check the installed build with `rad_core_info()$build`. A request for more than
one worker on a serial build produces a warning and runs with one worker;
results record both requested and effective thread counts. Windows is outside
the package's current supported scope (`OS_type: unix`).

## Start with a small read table

This example runs without external data or network access:

```r
library(rrad)

reads <- rad_pack_reads(
  seq_id = c("read-1", "read-2"),
  seq = c("ACGTN", "TGCAT"),
  qual = c("IIIII", "!!!!!")
)
rad_qmean(reads)
selected <- reads[reads$mean_q >= 20, ]
rad_materialize(selected)
rad_validate(selected, deep = TRUE)
```

Subsetting retains the shared native storage. Use `rad_compact()` after a large
filter to rebuild storage for just the retained reads, `rad_rbind_reads()` to
combine independently read chunks, and `rad_save()` / `rad_load()` to save and
restore tables across R sessions. Plain `saveRDS()` cannot preserve the native
backing pointers. See `?rad_pack_reads` for packed-column and join semantics.

## Native RAD workflow

For your own FASTQ file and a matching read layout:

```r
library(rrad)

run <- rad_demux(
  layout = "five_prime",
  fastq = "reads.fq.gz",
  out_dir = "run",
  output = "sample",
  threads = 1L
)

igblast_input <- rad_reformat(
  run,
  output_fastq = "run/sample-igblast.fasta",
  to_fasta = TRUE,
  header_format = "presto"
)
igblast_input$artifacts$fasta
```

Choose the layout and barcode kit for the actual library chemistry; a layout
may also be a custom CSV or seqspec YAML. `rad_scan_wl()` discovers a whitelist,
and `rad_demux(auto_whitelist = TRUE)` performs discovery before demultiplexing.
The scan's selected whitelist is available in `scan$artifacts$whitelist` for
use with `rad_demux(custom_whitelist = ...)`.

Start with the same 98,873 simulated long reads as the C++ RAD walkthrough.
The [scTagger vignette](vignettes/rrad-sctagger.Rmd) downloads the test data,
compares scan-based, catalog-only, and known-cell demultiplexing runs, then
exports per-cell FASTQ and pRESTO FASTA. After installing with vignettes, open
it with `vignette("rrad-sctagger", package = "rrad")`.

For a quick walkthrough without downloads, use
`vignette("rrad-workflow", package = "rrad")`.

## Development features in 1.3.0

The development package embeds RAD commit `6167540` and adds the following
interfaces. The published `v1.2.2` release above predates these additions.

| Task | Interface |
| --- | --- |
| Segment concatemer reads before barcode assignment | `rad_demux(concat_hmm = TRUE)` |
| Discover a layout, whitelist, or both | `rad_discover()` |
| Capture barcode bases from masked adapter positions | `rad_scan_wl(capture_mode = "masked")` |
| Apply spatial abundance and coordinate-aware scanning | `rad_scan_wl(spatial = TRUE)` and its `spatial_slide` options |
| Assign corrected barcodes using an explicit slide map | `rad_spatial_reformat()` |
| Send demultiplexed records to an open R connection | `rad_demux(output_connection = connection)` |

Barcode catalogs support sequences of up to 64 bases. Adapter calibration now
uses observed chance-hit distributions and may extend its initial read sample.
HMM segmentation remains opt-in: its cached calibration, abstention decisions,
and boundary diagnostics are reported with the run. In file-output runs,
parents with unresolved boundaries are saved separately, so these raw records
must not be counted as additional demultiplexed molecules.

The explicit spatial exporter requires a validated barcode-to-coordinate map
or two barcode-axis maps. It supports spot/bin or cell identities, tissue
filtering, and per-read audit rows. This is separate from the existing
`rad_reformat(coordinate = "vizHD-v1")` convenience transformation.
See `?rad_discover`, `?rad_spatial_reformat`, `?rad_scan_wl`, and `?rad_demux`
for input formats and returned artifacts.

## Offline operation and reproducibility

Small built-in layouts and whitelists are bundled. The large built-in 10x
whitelists are downloaded only when requested, checked against a pinned byte
count and SHA-256 digest, and cached for reuse. Prepare them before offline work:

```r
rad_download_whitelists(c("10x_3v3", "10x_3v4", "10x_5v3"))
options(rrad.offline = TRUE)
```

Use `options(rrad.cache_dir = "/path/to/cache")` or `RRAD_CACHE_DIR` to select
the cache location. `RRAD_OFFLINE=true` also disables downloads.
`rad_resource_path("10x_3v3", download = FALSE)` checks for an available cached
whitelist without downloading it. `rad_clear_resource_cache(confirm = TRUE)`
removes the package-managed resource cache. See `?rad_resource_path` for details.

Keep each run's returned `core`, `config`, and `artifacts` fields with your
analysis record. `rad_core_info()` reports the upstream RAD commit, patched
source digest, and resource digest. These distinguish the embedded code from
an independently installed RAD executable. Package installation, loading, and
routine package checks do not download runtime resources. Running the full
scTagger walkthrough requires the test FASTQ and the 10x 3' v3 catalog.

## Use RRAD with an AI agent

The package includes a portable [RRAD skill](inst/skills/rrad/SKILL.md) for
agents that can run R. It covers the native workflow, packed-read storage,
output handling, and installed help. It adds no R dependencies or services.

After installing this version of rrad, copy its skill to your agent's skill
directory. For Codex, run once in R:

```r
skill_source <- system.file("skills", "rrad", package = "rrad")
stopifnot(nzchar(skill_source))
skill_home <- Sys.getenv("CODEX_HOME")
if (!nzchar(skill_home)) skill_home <- path.expand("~/.codex")
skill_root <- file.path(skill_home, "skills")
dir.create(skill_root, recursive = TRUE, showWarnings = FALSE)
file.copy(skill_source, skill_root, recursive = TRUE)
```

Use `$rrad`, for example: "Use $rrad to filter these FASTQ files by mean quality,
keep the inputs, and save the retained reads." The agent uses the installed R
package and its help files. Replace an older skill copy when updating rrad.
Other agents can use the same `SKILL.md` in their own skill directory.

## Development and licensing

See [CONTRIBUTING.md](CONTRIBUTING.md) for package checks and the source layout.
Routine CI checks Linux release/devel, both macOS architectures, and native
memory safety. The manual extended run adds Linux ARM, old-release and serial
builds, macOS OpenMP, native suites on each release platform, and the PDF
manual. Review the extended results before release.

`rrad` is licensed under GPL-3 or later. Vendored components retain their own
licenses and attribution; see [third-party notices](inst/THIRD_PARTY_NOTICES.md)
and [RAD provenance](src/vendor/rad_core/README.md).
