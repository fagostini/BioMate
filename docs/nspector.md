# Nspector

This module inspects one or more FASTQ files for N-base content and shows how those bases are distributed across lanes, samples, flowcell tiles and sequencing cycles.
It helps diagnose quality issues tied to specific physical locations on the flowcell, to particular cycles, or to individual samples.

All inputs are combined into a single run-level result:

- **an interactive HTML report**: one self-contained file that works offline;
- **tidy Parquet tables** for your own analysis;
- **MultiQC custom content**, so the results can appear in a facility MultiQC report.

Static PNG charts are still available with `--png`.

## Usage

The minimal command is `biomate nspector --input <FASTQ_FILE_OR_DIR> [...]`.
Directories are searched recursively for `.fastq`, `.fq`, `.fastq.gz` and `.fq.gz` files, so a whole demultiplexing folder can be given at once:

```bash
biomate nspector --input Run1/Demultiplexing --output ./nspector_results
```

```bash
biomate nspector \
    --input Run1/SampleA_S1_L00{1,2}_R{1,2}_001.fastq.gz Run1/SampleB_S2_L00{1,2}_R{1,2}_001.fastq.gz \
    --output ./nspector_results
```

### Singularity

The Singularity image (`make singularity` builds `singularity.sif`) includes BioMate, the Rust engine and the `interop` extra, but no sequencing data.
Mount the run folder into the container with `--bind` when you run it.
Mount the whole run folder once: it gives the container both the FASTQ files and `InterOp/`.

```bash
mkdir -p /path/to/nspector_results
singularity run \
    --bind /path/to/RUN_FOLDER:/run:ro \
    --bind /path/to/nspector_results:/out \
    singularity.sif nspector --input /run/Demultiplexing --run-folder /run --output /out --threads 8
```

- Paths after `nspector` are paths inside the container (`/run`, `/out`), not on the host.
- `:ro` mounts the run folder read-only. The output folder must exist and be writable.
- Leave out `--run-folder /run` to skip the InterOp metrics, or when the run folder has no `InterOp/TileMetricsOut.bin`.
- If the FASTQ files are stored outside the run folder, bind that folder too (for example `--bind /path/to/fastqs:/data:ro`) and pass `--input /data`.
- Add `--contain` to keep the host home and working directory out of the container, so it sees only the folders you bind.
- The container prints the image build date and its arguments before nspector starts.

## Options

- `--input`: one or more FASTQ files (`.fastq`, `.fq`, optionally gzipped) and/or directories to search recursively. A file found twice is scanned once. Required.
- `--output`: output directory, created if missing (default: `./output`).
- `--engine`: `auto` (default), `python` or `rust`. `auto` uses the native `biomate_kernels` scanner when it is installed, otherwise Python. `rust` stops with an error when `biomate_kernels` is missing. Both engines produce identical results on valid FASTQ files (quality characters from `!` up); the Rust one is about 20× faster. `biomate_kernels` is not installed with BioMate: see [Rust engine](https://github.com/fagostini/BioMate#rust-engine-optional) to build it.
- `--threads`: Rust engine: files scanned in parallel (default `0` = one per available core). Python engine: extra decompression threads per file. The Rust engine also decompresses each gzip file on its own thread, ahead of parsing, and reads multi-member gzip (as written by BCL Convert).
- `--spatial-bin-size`: width of the spatial bins in read-name X/Y coordinate units (default: `2000`). Raise it if the report gets large.
- `--spatial-cycle-window`: spatial bins are counted per window of this many cycles (default: `10`), so the spatial map can follow the cycle window picked on the N per cycle chart.
- `--min-qual`: Phred score (0–93) below which a called (non-N) base counts as low quality (default: `20`). See [Low-quality companion](#low-quality-companion).
- `--warn-rate`, `--fail-rate`: thresholds for the [anomaly flags](#anomaly-flags) (defaults: `0.01` and `0.05`); they must satisfy `0 < --warn-rate <= --fail-rate <= 1`.
- `--run-folder`: an Illumina run folder, which must contain an `InterOp/` subfolder. Nspector reads per-tile cluster density, %PF, %≥Q30, % occupied and phasing rates from its `InterOp/` files and plots them against the N rate; it also plots the intensity, spot width (focus), PhiX error rate and no-call rate at each cycle under the N per cycle chart. Metrics the instrument did not write are left out. Needs the optional extra: `pip install 'biomate[interop]'`.
- `--fail-on WARN|FAIL`: exit with code 3, after every output is written, when the worst anomaly flag is at least this status. Without it the exit code is 0 whatever the flags, so a pipeline can gate on the run status. If no input file is usable, nothing is written and the exit code is 0 even with `--fail-on`.
- `--raw`: also write every N-containing read (lane, tile, X, Y, N cycles) as Parquet parts under `<stem>_n_sequences/`. This output grows with the number of reads and always uses the Python engine.
- `--png`: also write the static PNG charts for each input file that has at least one read with an N.
- `--no-html`: skip the HTML report.
- `--no-multiqc`: skip the MultiQC files.

## Counts and rates

Nspector reads the header of **every** read, not only those containing an N, so every N count is paired with the number of reads scanned on the same tile.
The report shows either:

- **N rate**: the fraction of reads with an N, for example at a given cycle or on a given tile. This is the default. Rates are comparable between tiles, lanes and samples with different cluster numbers.
- **N count**: the raw number of reads with an N.
- **low-Q rate**: the fraction of reads with a low-quality called base (see below).
- **reads scanned**: the number of reads, to spot low-yield tiles and samples.

Cycles are 1-based, so cycle 1 is the first base of the read.

### Low-quality companion

In the same pass, nspector counts called bases (every base other than an uppercase `N`) whose Phred score is below `--min-qual`.
`lowq` columns hold the number of reads with such a base: at that cycle in the cycle tables, anywhere in the read in the tile and sample tables.
The two metrics separate two failure modes:

- **High N, normal low-Q**: the basecaller gave up on those clusters.
- **High low-Q, few N**: the signal degraded, but bases were still called.

### N-run shape

For each read with an N, nspector records the longest run of consecutive Ns, whether the read is all N, and where the first N falls: the first 10 cycles, the middle, or the last 10 cycles (the start wins on reads of 20 cycles or fewer).
Random Ns give runs of 1. Bubbles and dark cycles give long runs or all-N reads.

### Poly-G tails and quality next to N

On 2-colour instruments (NextSeq, NovaSeq) a cluster that gives no signal is called G with a good quality, not N, so a read that lost its signal can end in a run of G without any N. Nspector counts the reads ending in at least 10 G (as fastp does) and the cycle where that run starts. The report shows the share per read in the header and where the tails start under **N within reads**.

For each N it also records the Phred score of the called base right before and after it. The **Quality next to N** table compares that with the mean of all called bases. Close values mean the Ns appear abruptly in otherwise good signal (a bubble, a dark cycle, an imaging dropout). A much lower score next to the Ns means the signal decayed before the base caller gave up.

### Index reads

Index FASTQ files (`_I1_001.fastq.gz`, `_I2_001.fastq.gz`, written by BCL Convert with `CreateFastqForIndexReads`) are scanned like any other read. Their flags name the read (`lane 1 I1`), and the Undetermined scatter plots them per read, so tiles losing index cycles show up as tiles with more undetermined reads.

## Anomaly flags

Flags are computed from the tables after the scan, so they cost no extra reading. All thresholds use one scale: the fraction of reads with an N at a cycle.

| Kind | Raised when |
| --- | --- |
| `dark_cycle` | At least half of a lane's tiles are at or above `--warn-rate` at that cycle. Above half, the typical tile is dark, so single cells no longer stand out; below it, the affected cells are reported as `tile_cycle`. Not raised when 80% of the read's cycles qualify: that is bad tiles or a bad lane, and the `tile` and `lane` flags report it. |
| `tile` | The tile's mean per-cycle N rate, leaving out dark cycles, is at or above `--warn-rate`. |
| `lane` | At least 80% of a lane's tiles (two or more) qualify for a `tile` flag. Reported once; tiles and cells on that lane are listed only when they are worse than the lane flag. |
| `tile_cycle` | One tile at one cycle is at or above `--warn-rate` and is a robust outlier among the lane's tiles at that cycle: `(rate - median) / max(1.4826 × MAD, warn rate / 5) ≥ 5`. The floor on the divisor means an outlier is at least one warn rate above the lane's median, however small the spread. Cells already explained by a dark cycle, or by a tile flag at least as severe, are not listed again. |
| `sample` | One sample's N per sequenced base is at or above `--warn-rate` and is a robust outlier among the lane's samples (same score, `≥ 5`). Undetermined reads are left out. This is the only kind that names a project and a sample; it does not affect the other samples on the lane. |

A flag is `FAIL` when its rate is at or above `--fail-rate`, otherwise `WARN`.
The defaults come from a NextSeq 2000 run, where healthy cycles had about 0.1–0.15% of reads with an N and the problem cycles had 3–6%. Adjust them for your instruments.

Flags appear:

- in `nspector_flags.parquet`;
- at the top of the report: a short written verdict, the share of all N bases that sit on a flagged lane, tile, cell or dark cycle (high: the Ns come from the flagged events; low: they are spread over the run), and a flag table where consecutive cycles are one row (`45–52`) and tiles hit at the same cycles share a row, with the largest rate and the number of flags merged (`events`). Clicking a row (or pressing Enter on it) sets the Lane and Read controls to the flag's and selects its tiles in the charts;
- as orange outlines on the tile map and the tile × cycle heatmap (tiles on a flagged lane are not outlined: the lane flag covers them);
- under the flag table, as **What removing them would cost**: the reads given up and the share of all N bases removed by excluding the flagged tiles at demultiplexing, and by trimming dark cycles that run to the end of a read. Dark cycles inside a read cannot be left out by the demultiplexer and stay in the reads as N;
- in a status column of the worst-tiles table (a tile on a flagged lane shows the lane's status);
- in `nspector_summary.json` (see [Summary JSON](#summary-json));
- in MultiQC, as an `N status` column (worst flag on the sample or its lanes) and a flags table.

### Project, sample, lane and read

- The **project** comes from the folder layout:
  - `Undetermined_*` files form the project `Undetermined`;
  - otherwise the folder holding the file (BCL Convert `<Sample_Project>/<file>`),
    or the folder above a `Sample_*` folder (bcl2fastq `<Project>/Sample_<id>/<file>`).

- The **lane** comes from the read header.
- **Sample** and **read** (R1/R2/I1/...) come from the Illumina file name `<sample>_S<n>[_L<lane>]_<read>_001.fastq.gz`.
- Files that do not follow this convention use the file stem as the sample name and `R1` as the read.

## Report layout

- The header shows reads scanned, the N rate per read and per sequenced base, the tile count and the flag counts, then a **Projects** table (samples, lanes, reads, N rates and worst flag status per project) and a **Flowcells and lanes** table (the same totals plus poly-G rate and mean Q per flowcell and lane, with an `all` row per flowcell that has more than one lane). The flowcell ID comes from the first read name of each input file.
- Charts are grouped in three sections: *Samples and cycles*, *N within reads* and *Flowcell*. A coloured band above the samples × lanes overview shows each sample's project; with more than 60 samples the names move to tooltips.
- White lines in the tile × cycle heatmap separate surfaces and swaths.
- The page opens in the browser's light or dark mode; the **Dark mode / Light mode** button switches it and the choice is remembered in that browser. The charts are redrawn on a switch, keeping the Project, Lane, Read, Metric and WARN settings (clicked samples, tiles and cycle ranges are cleared). **Print / save as PDF** prints the page (A3 landscape) without the controls.

## Progress

A progress bar shows the scan (by input bytes, advanced as each file finishes) and the output steps (tables, report, MultiQC, PNGs). It is hidden with `--quiet` and when the output is not a terminal.

## Interactive report

`nspector_report.html` embeds the Vega, Vega-Lite and vega-embed JavaScript, so it opens without a network connection (for example, copied from an HPC node).
The **Project**, **Lane**, **Read**, **Metric** and **Show WARN flags** controls stay pinned at the top of the page. Flag outlines show FAIL flags only until **Show WARN flags** is ticked. Heatmap and map colours are log-scaled, so one extreme tile or cycle does not flatten the rest; tooltips give exact values. When a selection has no N bases, the per-read charts and the spatial map say so instead of showing empty axes:

- **Project**: `All`, one project, or `Undetermined` to look only at the reads not assigned to a sample.
- **Lane**: `All` (default; lanes are summed, so tiles with the same number in different lanes are combined) or one lane.
- **Read**: `All` (default when there are several reads) or one read. With `All`, line and bar charts show each read side by side (R1 in the base colour, R2 in a lighter shade); heatmaps and maps sum the reads. Click a read in a chart legend to show only that read in every chart coloured by read (shift-click adds one, double-click shows all again); the N vs low-Q legend works the same for its four series.
- Clicking a sample narrows the per-sample views to it, so results can be read per sample, per project, per lane or globally.

| View | What it shows | Interaction |
| --- | --- | --- |
| Samples × lanes | N rate per sample and lane for the selected read. The selected lane is outlined. | Click a sample to select it. Shift-click adds more samples; double-click clears the selection. |
| N per cycle | One line per sample along the read. The selected samples are highlighted in red. | Drag across the strip under the chart to zoom in on a cycle window; the tile map and spatial map use the same window. Click the strip outside the window to zoom out. |
| Flowcell tiles | Tiles laid out by surface, swath and segment, coloured by N bases per read **within the selected cycle window**. When the map is too wide to share the row (e.g. NovaSeq X), the spatial map sits below it. | Click a tile to select it. |
| N bases per read | Histogram (symlog) of N bases per read for the selected samples, or for all samples. | Follows the sample selection. |
| Reads lost when filtering | The share of reads a "no more than k N bases" filter would discard, for each k. | Follows the lane, read and sample selection. |
| N vs low-Q per cycle | Fraction of reads with an N, and with a low-quality called base, along the read. | Follows the lane, read and sample selection. |
| Longest N run, first N | Histogram of the longest N run per read, and where the first N falls. | Follows the lane, read and sample selection. |
| Tiles by surface and swath | One point per tile at its tile-map value, one row per surface and swath, with the row median. The first and last segment of each swath are red. | Click a point to select that tile. |
| N per base per tile, R1 vs R2 (with both reads) | One point per tile. On the diagonal: a defect on the tile. Off the diagonal: a problem during one read. Both axes share one range, from 0 to the worst tile in any project or lane selection. | Follows the project and lane; click a point to select that tile. |
| Undetermined share vs N per base (with Undetermined reads) | One point per tile and read: the share of its reads not assigned to a sample against its N per base. Both axes share one range, from 0 to the largest value. | Click a point to select that tile. |
| Tile × cycle | Heatmap of every tile at every cycle. Cells with no N and no low-Q base are left empty. Flagged cells and dark cycles are outlined in orange. | Highlights the selected tile. |
| InterOp per cycle (with `--run-folder`) | P90 intensity, spot width (FWHM), PhiX error rate and no-call rate at each cycle, averaged over the lane's tiles, with the clicked tiles (tile map, flag row or scatter) drawn in orange. An N spike with an intensity drop points to fluidics or reagents; with a FWHM jump, to focus. | Follows the lane and read. |
| N per base vs InterOp (with `--run-folder`) | One point per tile: N per base against %PF, cluster density, %≥Q30, % occupied or a phasing rate, coloured by lane. | Click a point to select that tile everywhere. |
| Spatial N density | N bases binned over the X/Y coordinates of the selected tile (or of all tiles in the selection), with marginal histograms. The axes always span the whole tile, however few bins the selection holds. | Follows the tile selection, and the cycle window picked on N per cycle (by windows of `--spatial-cycle-window` cycles). |

The tile-level views (tile map, tile × cycle and spatial) sum the samples of the selected projects. Tile defects are physical, so they affect every sample on that lane; flags are always computed on the whole flowcell.

Above the charts, the page lists the flags, the tiles and the cycles with the highest N rate; the input files with their read counts are under the charts. Click a column header to sort a table (again to reverse it); the box above the input files filters them by file, project or sample name. The header prints the BioMate version and the thresholds used (`--warn-rate`, `--fail-rate`, `--min-qual`, spatial bin size and cycle window), and the N rate per read.

The embedded data depends on lanes, tiles and cycles, not on the number of reads. Two budgets keep it bounded:

- If the spatial data would exceed about 300,000 rows, only the tiles with the highest N rate keep a spatial map.
- If the tile × cycle data would exceed about 200,000 rows, cycles are merged into fixed windows in the report. The Parquet table keeps every cycle.

Both log a warning. With more than 200 samples, the cycle chart shows the median and interquartile range across samples, and draws only the samples you click. Charts render on a canvas, which stays fast with large heatmaps.

## Tables

Each table is written as `nspector_<table>.parquet`:

| Table | Grain | Columns |
| --- | --- | --- |
| `sample_lane` | project, sample, read, lane | `n`, `n_bases`, `lowq`, `total`, `bases`, `n_rate`, `n_base_rate`, `lowq_rate`, `polyg`, `qual_sum`, `flank_qual_sum`, `flank_bases`, `polyg_rate`, `mean_q`, `flank_q` |
| `sample_cycle` | project, sample, read, lane, cycle (dense) | `n`, `lowq`, `total`, `n_rate`, `lowq_rate` |
| `tile_summary` | project, sample, read, lane, tile | `surface`, `swath`, `segment`, `n`, `n_bases`, `lowq`, `total`, `bases`, `n_rate`, `n_base_rate`, `lowq_rate`, `mean_n_per_affected_read`, `polyg`, `qual_sum`, `flank_qual_sum`, `flank_bases`, `polyg_rate`, `mean_q`, `flank_q` |
| `tile_cycle` | project, read, lane, tile, cycle (summed over the project's samples; only cycles with an N or a low-Q base) | `n`, `lowq`, `total` (the project's reads on the tile), `n_rate`, `lowq_rate` |
| `n_per_read` | project, sample, read, lane, `n_count` (number of N bases in the read) | `n_reads` |
| `spatial` | project, read, lane, tile, `cycle` (first cycle of the window), `x_bin`, `y_bin` (summed over samples; bin = coordinate // `--spatial-bin-size`) | `n_bases` |
| `n_shape` | project, sample, read, lane, `longest_run`, `first_n`, `all_n` | `n_reads` |
| `polyg_start` | project, sample, read, lane, `cycle` (where the poly-G tail starts) | `n_reads` |
| `flags` | one row per flag | `status`, `kind`, `project`, `sample` (only for `sample` flags), `read`, `lane`, `tile`, `cycle`, `rate`, `z`, `detail` |
| `tile_interop` (with `--run-folder`) | read, lane, tile (summed over samples) | `n`, `total`, `n_bases`, `bases`, `n_rate`, `n_base_rate`, `density_k`, `pct_pf`, `pct_q30`, `pct_occupied`, `pct_phasing`, `pct_prephasing` |
| `cycle_interop` (with `--run-folder`) | read, lane, tile, cycle (within the read) | `intensity`, `fwhm`, `error_rate`, `pct_no_call` |

In these tables:

- `n` is the number of reads with at least one N.
- `n_bases` is the number of N base calls.
- `bases` is the number of bases sequenced (sum of read lengths), and `n_base_rate = n_bases / bases` is the N rate per nucleotide. In the cycle tables `n_rate` already is per nucleotide, since each read has one base per cycle.
- `lowq` is the number of reads with a called base below `--min-qual`.
- `total` is the number of reads scanned.

All tables are aggregated while the files are read, so memory use does not grow with the number of reads. Per-read data is only written with `--raw`:

```python
import polars as pl

raw = pl.read_parquet("nspector_results/SampleA_S1_L001_R1_001_n_sequences/*.parquet")
```

Example queries:

```python
import polars as pl

tiles = pl.read_parquet("nspector_results/nspector_tile_summary.parquet")
# worst tiles per lane, all samples combined
(tiles.group_by("lane", "tile")
      .agg(pl.col("n").sum(), pl.col("total").sum())
      .with_columns(rate=pl.col("n") / pl.col("total"))
      .sort("rate", descending=True)
      .head(10))
```

```sql
-- duckdb
SELECT read, lane, cycle, sum(n)::DOUBLE / sum(total) AS rate
FROM 'nspector_results/nspector_sample_cycle.parquet'
GROUP BY ALL ORDER BY rate DESC LIMIT 10;
```

## MultiQC

Nspector writes MultiQC custom content to `<output>/multiqc/`:

- `nspector_tile_rate_mqc.json`: a heatmap of % reads with N, with one row per sample, lane and read and one column per tile.
- `nspector_cycle_rate_mqc.json`: a line graph of % reads with N per cycle.
- `nspector_general_stats_mqc.tsv`: % reads with N, the N base count, % reads with a low-Q base, % reads with a poly-G tail and the worst flag status per sample, added to the General Statistics table.
- `nspector_flags_mqc.json`: a table of every flag (only written when there are flags).
- `nspector_read_loss_mqc.json`: a line graph of the reads lost when filtering on N bases per read, one line per read (only written when some read has an N).
- `nspector_verdict_mqc.html`: the written verdict and what removing the flagged tiles and cycles would cost.

```bash
multiqc nspector_results/multiqc
```

You can also point a larger MultiQC run at the output folder.

## Web interface

When nspector is run from `biomate web-interface`, the result panel shows an **Open interactive report** button.
The server only serves reports produced by runs it started itself; each report is addressed by a random token, never by a file path.

## Output layout

```text
nspector_results/
├── nspector_report.html
├── nspector_sample_lane.parquet
├── nspector_sample_cycle.parquet
├── nspector_tile_summary.parquet
├── nspector_tile_cycle.parquet
├── nspector_n_per_read.parquet
├── nspector_spatial.parquet
├── nspector_n_shape.parquet
├── nspector_polyg_start.parquet
├── nspector_flags.parquet
├── nspector_summary.json                 # status, verdict, counts, rates, removal costs
├── nspector_tile_interop.parquet         # only with --run-folder
├── nspector_cycle_interop.parquet        # only with --run-folder
├── SampleA_S1_L001_R1_001_n_sequences/   # only with --raw
├── ...
├── multiqc/
│   ├── nspector_tile_rate_mqc.json
│   ├── nspector_cycle_rate_mqc.json
│   ├── nspector_general_stats_mqc.tsv
│   ├── nspector_read_loss_mqc.json      # only when some read has an N
│   ├── nspector_verdict_mqc.html
│   └── nspector_flags_mqc.json           # only when there are flags
└── individual_tiles/                     # only with --png
    └── SampleA_S1_L001_R1_001_tile_1101.png
```

With `--png`, each input file with at least one N read also gets `<stem>_n_count_distribution.png` and `<stem>_n_distribution_per_cycle_and_tile.png`.

## Summary JSON

`nspector_summary.json` holds the run in one object, for pipelines and LIMS:

| Key | Content |
| --- | --- |
| `status` | worst flag: `FAIL`, `WARN`, or `PASS` when there are no flags |
| `verdict` | the written verdict shown at the top of the report |
| `flags` | `{"FAIL": n, "WARN": n}` |
| `flags_by_kind` | number of flags per kind |
| `flagged_n_share` | share of all N bases on a flagged lane, tile, cell or dark cycle |
| `reads`, `reads_with_n` | total reads and reads with at least one N |
| `n_rate`, `n_per_base` | share of reads with an N, and share of bases that are N |
| `polyg_rate` | share of reads ending in a poly-G tail |
| `by_read` | per read: `{"<read>": {"n_rate", "n_per_base", "polyg_rate", "mean_q", "flank_q"}}`, where `mean_q` is the mean quality of all called bases and `flank_q` the mean quality of the called bases next to an N |
| `removal_costs` | reads given up and N share removed by excluding flagged tiles or trimming dark cycles |
| `parameters` | the flagging options used: `--warn-rate`, `--fail-rate`, `--min-qual`, `--spatial-bin-size`, `--spatial-cycle-window` |

## Read header format

The module expects standard Illumina FASTQ read identifiers:

```text
@<instrument>:<run>:<flowcell>:<lane>:<tile>:<x>:<y> <read>:<filter>:<control>:<index>
```

Lane, tile, X and Y are taken from fields 3–6 (0-indexed) of the colon-separated identifier.

> _**Note:** A file is skipped with a warning when any read header deviates from this format, or when it has no reads. A file without any N bases is still included and contributes a rate of zero._
