# selectFiberseqLociWorkflow
Analyze selected Fiber-seq loci, plot m6A and per-read footprint tracks, and
optionally run Manhattan-distance consensus Leiden clustering and native R per-read
autocorrelation (ACF). Both analyses use the same sample sheet and selected loci,
with independent switches and settings. ACF profiles can also be clustered
separately without changing the Manhattan clusters.

## Install

Use an R version compatible with your Bioconductor release (R >= 4.4). Install
Bioconductor dependencies through BiocManager before installing from GitHub or
a source tarball:

```r
install.packages(c("BiocManager", "remotes"))
BiocManager::install(c("BiocGenerics", "GenomeInfoDb", "GenomicRanges",
    "IRanges", "S4Vectors", "SummarizedExperiment", "rtracklayer", "Rsamtools",
    "ComplexHeatmap"))
install.packages(c("Matrix", "data.table", "dplyr", "igraph", "withr", "ggplot2",
    "patchwork", "cowplot", "circlize", "scales"))
remotes::install_github("CrystalShann/plot_selected_Fiber-seq_loci")
```


For optional clustering of ACF profiles, also install:

```r
install.packages(c("uwot", "irlba"))
```

All analysis code is R; Python is not required.

## Step-by-step analysis

Follow steps 1–10 in order. 
Replace the example paths and coordinates with your own data. The workflow inputs processed after Fibertools/FiberHMM, for all species and genome build.

### 1. Load the package

```r
library(selectFiberseqLociWorkflow)
library(SummarizedExperiment)
```

### 2. Prepare input files, paths and sample IDs

Use processed tracks from fibertools and/or FiberHMM, all aligned to the same
reference assembly. This package does not run these upstream pipelines. Every
supplied track must be coordinate-sorted, bgzip-compressed and tabix-indexed,
with an adjacent `.tbi` file (for example, `m6a.bed.gz.tbi`). Ordinary gzip
compression alone is insufficient.

| Track | Explicit format | Record interpretation |
| --- | --- | --- |
| m6A (required) | `bed12_fibertools` | Fibertools blocks; terminal sentinel blocks removed |
| Nucleosome (optional) | `bed12_fibertools` or `bed13_fiberhmm` | Fibertools sentinels removed; FiberHMM blocks retained |
| TF footprint (optional) | `bed15_fiberhmm_tf` or `bed6_per_sample` | FiberHMM per-block score threshold; BED6 already filtered |
| FIRE (optional) | `bed11_fire` | Per-read FIRE intervals |

Formats must match the actual file contents; they are not inferred from file
names or species. FiberHMM-only modification output cannot replace the required
fibertools m6A BED12 track. Footprint read IDs must match the original read IDs
in the corresponding sample's m6A file. No allele-specific RDS or phasing input
is required.

Create one row per sample. Here, each sample directory contains whole-genome
tracks:

```r
input_dir <- "/path/to/processed_tracks"  # change this
sample_ids <- c("sample_1", "sample_2")

sample_table <- data.frame(
    sample_name = sample_ids,
    sample_label = c("Control", "Treatment"),
    m6a = file.path(input_dir, sample_ids, "m6a.bed.gz"),
    m6a_format = "bed12_fibertools",
    nucleosome = file.path(input_dir, sample_ids, "nucleosome.bed.gz"),
    nucleosome_format = "bed13_fiberhmm",
    tf = file.path(input_dir, sample_ids, "tf.bed.gz"),
    tf_format = "bed15_fiberhmm_tf"
)
sample_table
```

`sample_name` is a unique ID using letters, numbers, underscores, hyphens or
periods (use `sample_1`, not `sample 1`). `sample_label` is a display/group
label; several samples can share a label. Omit optional track and format
columns when unavailable, or leave that sample's optional path blank.
To include FIRE, add `fire` paths and `fire_format = "bed11_fire"`.

Supported path styles include:

| Example path | Meaning |
| --- | --- |
| `/data/sample_1/m6a.bed.gz` | **Give the full file location.** Each sample needs its own path. |
| `tracks/sample_1/m6a.bed.gz` | **Give the location relative to your sample sheet.** If `samples.tsv` is in `/data/experiment/`, this means `/data/experiment/tracks/sample_1/m6a.bed.gz`. |
| `/data/{sample_name}/m6a.bed.gz` | **Automatically choose the sample’s folder.** `{sample_name}` is replaced by the sample ID in your sheet. For `sample_1`, this becomes `/data/sample_1/m6a.bed.gz`. |
| `/data/{sample_name}/m6a.{chr}.bed.gz` | **Automatically choose the sample’s folder and chromosome file.** Use this when each chromosome has a separate file. For `sample_1` and a region on `Chr5`, this becomes `/data/sample_1/m6a.Chr5.bed.gz`. |

Only `{sample_name}` and `{chr}` placeholders are supported. For example,
`/data/{sample_name}/m6a.{chr}.bed.gz` becomes
`/data/sample_1/m6a.Chr5.bed.gz` for sample `sample_1` and contig `Chr5`.
To use chromosome-split files, change the path columns before step 3:

```r
# Alternative paths; uncomment if your files follow this layout:
# sample_table$m6a <- file.path(input_dir, "{sample_name}", "m6a.{chr}.bed.gz")
# sample_table$nucleosome <- file.path(input_dir, "{sample_name}", "nucleosome.{chr}.bed.gz")
# sample_table$tf <- file.path(input_dir, "{sample_name}", "tf.{chr}.bed.gz")
```

**Test-data alternative:** instead of defining your own paths above, run:

```r
example <- example_data()  # copies bundled files into a writable directory
sample_table <- as.data.frame(example$samples)
sample_table[, c("sample_name", "sample_label")]
```

These are small subsets of the AL6/AL8 LCL tracks around ALAS1 and PRDX1,
not genome-wide data. Use the test coordinates in step 4 with these files.

### 3. Make the sample sheet

```r
samples <- make_sample_sheet(sample_table, output = "samples.tsv")
samples

# In a later R session, reload the saved sheet:
# samples <- make_sample_sheet("samples.tsv")
```

The returned object is an `S4Vectors::DataFrame`. The TSV is written in the
current working directory (`getwd()`). For relative paths in an in-memory
sample table, supply `base_dir = "/path/to/base"`; the default is `getwd()`.
File and contig checks are performed in step 5. Leiden clustering and
autocorrelation share this sample sheet; no separate ACF input sheet is needed.

### 4. Prepare custom regions

Coordinate strings are **one-based, inclusive**. For example:

```r
regions <- prepare_regions(c("Chr5:1001-3000", "scaffold_42:4001-6000"))
names(regions) <- c("locus_1", "locus_2")
regions
```

You can supply customized genomic coordinates for any loci of interest.
Use the same reference assembly and chromosome names as your input files.

You can also supply a **BED file**. For example, `regions.bed` can contain the
following tab-separated rows, with no header:

```text
Chr5	1000	3000	locus_1
scaffold_42	4000	6000	locus_2
```

BED uses **zero-based, half-open** coordinates: the first row above represents
one-based `Chr5:1001-3000`. Column 4 optionally supplies unique locus names.
Unlike input tracks, the region BED does not need bgzip compression or an index.

```r
# Alternative to coordinate strings:
# regions <- prepare_regions("regions.bed")
```

Coordinate tables require an explicit convention:

```r
# Equivalent table alternative:
# regions <- prepare_regions(
#     data.frame(region_id = "locus_1", chr = "Chr5",
#                start = 1001, end = 3000),
#     coordinate_system = "one_based"
# )
# For a table containing BED coordinates, use coordinate_system = "bed".
```

To select promoters from a GTF/GFF3 annotation instead:

```r
# regions <- prepare_regions(
#     annotation = "/path/to/plant.gff3",
#     genes = c("YOUR_GENE_ID"), flank_bp = 1000
# )
```

Annotations must contain transcript/mRNA rows with gene relationships.
Canonical tags are not required. Distinct TSSs are retained; shared TSSs retain
all associated transcript IDs. The default promoter is one-based
`[TSS - 1000, TSS + 999]`; promoters extending before position 1 are rejected.
`extract_canonical_tss()` is available for explicitly selecting canonical
transcripts with a chosen annotation attribute/value.

**Test-data alternative:** use a custom window inside the bundled ALAS1 locus:

```r
regions <- prepare_regions("chr3:52197660-52198659")
names(regions) <- "ALAS1_custom"
# Or use both original example loci: regions <- example$regions
```

Choose one region-input option before continuing.

### 5. Validate the inputs

```r
validate_inputs(samples, regions)
```

This checks supplied paths, adjacent `.tbi` indexes, declared column counts and
m6A contig availability. Successful validation returns `TRUE` invisibly.
Missing optional files are errors if their paths were supplied; optional
tracks may legitimately have no calls on a selected contig.

### 6. Specify analysis parameters

Define settings once so both runs use the same footprint filters and profile
smoothing. This example enables both Manhattan Leiden and ACF in step 8. Set
either switch to `FALSE` to omit that analysis; `clustering` must be chosen
explicitly, while `autocorrelation` defaults to `FALSE` in the API. The other
values below are the package defaults:

```r
clustering <- TRUE
autocorrelation <- TRUE
autocorrelation_options <- list(
    max_lag = NULL,       # all lags, from 0 to locus width minus one
    clustering = FALSE,  # optional clustering of ACF profiles only
    n_pcs = 50, n_neighbors = 10, resolution = 0.4, seed = 0
)
window_size <- 0
k_neighbors <- 10
resolution <- 1
seed <- 1
consensus <- TRUE
n_partitions <- 100
tau <- 0.5
max_rounds <- 10
nuc_min <- 130
nuc_max <- 160
min_tf_score <- 50
tf_length_ranges <- list(c(10, 29), c(40, 59), c(60, 79))
smoothing_bp <- 10
```

| Parameter | Meaning |
| --- | --- |
| `clustering` | Required `FALSE` or `TRUE` for Manhattan-distance Leiden on m6A patterns. Independent of ACF and footprint tracks. |
| `autocorrelation` | `TRUE` to compute ACF on the same full-span reads; `FALSE` to omit it. Works with either value of `clustering`. |
| `autocorrelation_options` | Named list of ACF settings below; affects only ACF analysis. |
| `autocorrelation_options$max_lag` | Largest lag in bp. `NULL` uses each locus's full lag range; an explicit integer must be smaller than every analyzed locus width. ACF requires at least two bases. |
| `autocorrelation_options$clustering` | Whether to cluster ACF profiles independently; default `FALSE`. Requires `uwot`, `irlba`, and at least three lag features. |
| `autocorrelation_options$n_pcs`, `$n_neighbors` | Requested PCA components and correlation-distance neighbors for ACF clustering, both integers >= 2; defaults 50 and 10. |
| `autocorrelation_options$resolution`, `$seed` | Positive ACF Leiden resolution and nonnegative integer seed; defaults 0.4 and 0. Independent of the top-level Manhattan settings. |
| `window_size` | Clustering bin width in bp. `0` uses individual observed m6A sites; a positive integer, such as `50`, averages each read's calls over observed sites in each occupied bin. Bins start at the locus's first base. |
| `k_neighbors` | Positive integer number of Manhattan nearest neighbors per read; capped at retained reads minus one. |
| `resolution` | Nonnegative Leiden resolution; larger values generally favor finer partitions. |
| `consensus` | `TRUE` (default) combines repeated Leiden partitions; `FALSE` uses one run. |
| `n_partitions` | Positive integer runs per consensus round; default 100. |
| `tau` | Co-clustering edge threshold in [0, 1]; default 0.5. |
| `max_rounds` | Positive integer consensus round limit; default 10. |
| `seed` | Nonnegative integer random seed for reproducible Leiden clustering. |
| `nuc_min`, `nuc_max` | Inclusive nucleosome length limits in bp. Adjust these to your footprint definitions; defaults retain 130–160 bp. |
| `min_tf_score` | Minimum FiberHMM BED15 TF block score, inclusive. Custom BED6 TF inputs are assumed to be prefiltered and do not use this threshold. |
| `tf_length_ranges` | Nonempty list of nonoverlapping inclusive length ranges in bp, e.g. `list(c(30, 39), c(80, 120))`. Use `list(c(35, 35))` for exactly 35 bp or `NULL` for all positive lengths. Applies to both TF formats; defaults preserve 10–29, 40–59 and 60–79 bp. |
| `smoothing_bp` | Positive integer smoothing width in bp for accessibility profiles; independent of clustering bins. |

Binning changes clustering features; the stored m6A assay remains single-base.
The clustering settings do not change the pooled m6A profile. For an illustrative
binned run, set `window_size <- 50`, `k_neighbors <- 5`, and
`resolution <- 0.5` before running step 8. These values are not optimized for a
particular species or experiment.

ACF uses every consecutive genomic base, independently of Manhattan binning
and profile smoothing. Constant reads retain undefined (`NA`) ACFs and are
excluded from ACF means; SD and SEM require at least two valid reads. Positive
local repeat peaks at 140–250 bp are reported only when `max_lag >= 251`.
To enable independent ACF clustering, set
`autocorrelation_options$clustering <- TRUE` before step 8.

### 7. Get baseline m6A and footprint results

```r
unclustered_results <- analyze_loci(
    samples, regions,
    clustering = FALSE, autocorrelation = FALSE,
    nuc_min = nuc_min, nuc_max = nuc_max,
    min_tf_score = min_tf_score, smoothing_bp = smoothing_bp,
    tf_length_ranges = tf_length_ranges
)

locus_id <- names(regions)[1]  # choose a locus to inspect
x <- unclustered_results[[locus_id]]
x

m6a_matrix <- assay(x, "m6a")       # genomic positions x reads
read_metadata <- colData(x)
footprints <- colData(x)$footprints # per-read GRangesList
aggregate_m6a <- locus_profile(x)   # pooled profile across retained reads
head(aggregate_m6a)
S4Vectors::metadata(x)$qc
```

Each selected region is analyzed independently. Only the longest overlapping
alignment per read is considered, and it must span the entire locus. Zero-call
reads are retained and included in the pooled denominator. Sparse zeros mean
no observed m6A call, not a measured unmethylated adenine at every base.

The objects above supply the m6A heatmap, aggregate m6A profile and footprint
panels plotted in step 9. `frac` in the profile is the observed-call fraction;
`smooth_frac` is its smoothed value.

### 8. Run optional Leiden clustering and autocorrelation

```r
analysis_results <- analyze_loci(
    samples, regions,
    clustering = clustering, autocorrelation = autocorrelation,
    autocorrelation_options = autocorrelation_options,
    window_size = window_size, k_neighbors = k_neighbors,
    resolution = resolution, seed = seed,
    consensus = consensus, n_partitions = n_partitions, tau = tau,
    max_rounds = max_rounds,
    nuc_min = nuc_min, nuc_max = nuc_max,
    min_tf_score = min_tf_score, smoothing_bp = smoothing_bp,
    tf_length_ranges = tf_length_ranges
)

xc <- analysis_results[[locus_id]]
clustering_status <- S4Vectors::metadata(xc)$clustering_status
clustering_status

if (identical(clustering_status, "complete")) {
    assignments <- colData(xc)[, c("RID", "sample_name", "cluster")]
    print(assignments)
    print(table(sample = colData(xc)$sample_label,
                cluster = colData(xc)$cluster))
    cluster_m6a <- locus_profile(xc, by_cluster = TRUE)
}

acf_status <- S4Vectors::metadata(xc)$autocorrelation_status
acf_status
if (identical(acf_status, "complete")) {
    a <- S4Vectors::metadata(xc)$autocorrelation
    acf_matrix <- assay(a, "acf")  # lags x reads, separate from the m6a assay
    acf_summary <- autocorrelation_profile(a, group_by = "sample")
    head(acf_summary)
}
```

Clustering now defaults to **consensus Leiden**: run weighted Leiden on the
Manhattan nearest-neighbor graph with 100 consecutive seeds, build a read-pair
co-clustering matrix, remove weights below `tau = 0.5`, and reconnect isolated
reads to their strongest positive co-clustering partners. Repeat Leiden on
this consensus graph until every run agrees (ignoring label names), or until
`max_rounds = 10`. `seed = 1` starts seeds 1–100. Clusters are numbered by size.
Set `consensus = FALSE` for a single Leiden run. `clustering = FALSE` skips both.
The caller's random-number state is preserved.

`metadata(x)$clustering$params` records `consensus`, `n_partitions`, `tau`,
`max_rounds`, `n_rounds` and `converged`. Nonconvergence emits a warning and
retains the first seed's final partition with `converged = FALSE`; a completed
fit does not by itself imply convergence. Both the distance and consensus
matrices use memory quadratic in the number of reads. These settings do not
change the m6A assay, pooled denominators or independent ACF analysis.

Clustering adds assignments without changing the assay or its column order.
Settings and clustering provenance are saved in `S4Vectors::metadata(xc)`.
ACF results are stored separately in `S4Vectors::metadata(xc)$autocorrelation`.
Optional ACF clustering uses centered PCA, correlation-distance neighbors, a
`uwot` fuzzy graph and igraph Leiden; UMAP is for display. Its `acf_cluster`
labels, statuses, UMAP coordinates and graph are independent of the original
Manhattan `cluster` labels. ACF preserves the caller's random-number state.
An ACF failure records a warning/status and keeps the locus and Manhattan fit.

The four switch combinations enable neither analysis, Manhattan only, ACF only,
or both. `analysis_results` contains whichever analyses you enabled.
For an existing locus, `a <- locus_autocorrelation(xc)` computes
ACF without rereading inputs. To change a fit, rerun the analysis; plot options
do not refit it. Saved metadata describe the original run, so recompute ACF on
a subset with `locus_autocorrelation(x_subset)` instead of using its old metadata.

### 9. Plot all figures

For the selected locus, draw all three unclustered views:

```r
ComplexHeatmap::draw(plot_locus(x, "heatmap", clustered = FALSE))
print(plot_locus(x, "profile", clustered = FALSE))
print(plot_locus(x, "footprints", clustered = FALSE))
```

Then draw the corresponding clustered views when clustering completed:

```r
if (identical(clustering_status, "complete")) {
    ComplexHeatmap::draw(plot_locus(xc, "heatmap", clustered = TRUE))
    print(plot_locus(xc, "profile", clustered = TRUE))
    print(plot_locus(xc, "footprints", clustered = TRUE))
}
```

Draw ACF curves and heatmaps when autocorrelation completed:

```r
if (identical(acf_status, "complete")) {
    print(plot_autocorrelation(a, group_by = "sample"))
    ComplexHeatmap::draw(plot_autocorrelation(a, "heatmap", group_by = "sample"))
    if ("cluster" %in% names(colData(a)))
        print(plot_autocorrelation(a, group_by = "cluster"))
    if ("acf_cluster" %in% names(colData(a)))
        print(plot_autocorrelation(a, group_by = "acf_cluster"))
}
```

For ACF, `group_by = "cluster"` uses the original Manhattan labels and
`"acf_cluster"` uses the independent ACF labels. Unassigned ACF reads remain
in all/sample views and exports, but are excluded from ACF-cluster views.
Plots omit lag zero by default; use `lag_range = c(0, 500)` to include it when
those lags are available. ACF heatmaps display lag in bp on the horizontal axis.

Plots follow the updated Leiden Manhattan representation. Clustered heatmaps
show unsmoothed per-base m6A profiles above the binary read matrix, with a
fixed 0–1 scale and missing/unobserved positions omitted from those profiles.
Cluster annotations are farthest left, followed by sample annotations.
Clustered reads are ordered by cluster, alignment start and read ID;
unclustered reads retain sample-sheet order, then start and read ID.
The separate profile plot still uses the selected `smoothing_bp`.

Promoters with a known strand use TSS-relative coordinates with upstream to
the left; minus-strand columns and footprint intervals are reversed together.
Other loci use offsets from the window center. Use
`plot_locus(x, "heatmap", coordinates = "genomic")` (also supported for profiles
and footprints) for absolute increasing genomic coordinates. Stored assays,
profiles and ranges retain one-based genomic coordinates.

The footprint figure keeps its 2:6:6 profile/m6A/footprint stack and uses the
shared rectangle renderer, consistent read order, proportional cluster panels
and annotation strips. m6A is purple, nucleosomes grey, FIRE orange, and TF
classes use shades of orange. Binary heatmap calls remain black on white.
`cluster_colors()` supplies consistent colors across cluster annotations,
heatmap profiles and standalone profiles.

**TF footprint lengths are configurable.** The default ranges retain 10–29,
40–59 and 60–79 bp for compatibility with earlier analyses. To use other lengths,
change the setting in step 6 and rerun steps 7–10:

```r
# Choose one option:
tf_length_ranges <- list(c(30, 39), c(80, 120)) # inclusive custom ranges
# tf_length_ranges <- list(c(35, 35))          # exactly 35 bp
# tf_length_ranges <- NULL                    # all positive footprint lengths
```

Bounds must be positive whole numbers, with minimum <= maximum. Ranges cannot
overlap; `list(c(10, 30), c(30, 50))` is invalid because both include 30 bp.
Custom ranges get plot labels and colors automatically; `NULL` displays all TF
lengths as one class. FiberHMM score filtering still applies independently.
Length filtering uses each original footprint's width, before plotting clips
it to the selected locus. These settings do not change m6A clustering.

For custom TF BED6 files, columns must be chromosome, zero-based start, end,
original read ID, score and strand. Supply one prefiltered file per sample and
set `tf_format = "bed6_per_sample"`. Nucleosome lengths are separately
configurable with `nuc_min` and `nuc_max`.

If a supplied nucleosome or TF track has no retained calls, the warning
`no footprints called in the selected region` is expected; analysis still
completes. Check the selected region, matching read IDs and length/score filters.
Omitting optional tracks does not trigger this warning.

To inspect another locus, select its object from each results list. Step 10
exports the figures for **all** analyzed loci automatically.

### 10. Save results

Choose new or empty output directories:

```r
output_dir <- "fiberseq_results"

write_locus_results(
    unclustered_results, file.path(output_dir, "baseline")
)
write_locus_results(
    analysis_results, file.path(output_dir, "selected_analyses")
)
```

Each locus gets its own directory with complete RDS objects, TSV summaries and
PDF figures. Enabled analyses are exported together: successful Manhattan
clustering adds clustered views, assignments and graph edges; successful ACF
adds an `autocorrelation/` subdirectory with its experiment, summaries and plots.
ACF clustering, when requested, adds separate labels and graph edges there.
To export an ACF experiment alone, use
`write_autocorrelation_results(a, "acf_only")` with a new or empty directory.
`locus.rds` preserves the assay, read metadata, per-read footprints and analysis
provenance. See the output layout below.

```r
list.files(output_dir, recursive = TRUE)

# Reload a locus with the selected analyses. Use its exported directory name
# (unsafe filename characters in locus names are replaced by underscores).
exported_locus <- list.files(
    file.path(output_dir, "selected_analyses"),
    pattern = "^locus[.]rds$", recursive = TRUE, full.names = TRUE
)[1]
restored <- readRDS(exported_locus)
```

## Output names

```text
results/ALAS1/
  locus.rds                    # complete RangedSummarizedExperiment
  m6a_matrix.rds               # sparse positions x reads assay
  reads.tsv                    # read metadata; range columns stay in locus.rds
  qc.tsv
  region.tsv                   # BED coordinates and one-based TSS
  unclustered/
    m6a_heatmap.pdf
    aggregate_m6a_profile.pdf
    footprint_tracks.pdf       # when optional tracks were supplied
    accessibility_profile.tsv
    read_order.tsv
    manifest.tsv
  clustered/                   # only after successful clustering
    m6a_heatmap.pdf
    aggregate_m6a_profile.pdf   # profiles separated by cluster
    footprint_tracks.pdf
    accessibility_profile.tsv
    read_order.tsv
    manifest.tsv
    assignments.tsv
    clustering_parameters.tsv  # method, settings and convergence
    edges.tsv
  autocorrelation/             # only after successful ACF computation
    autocorrelation.rds        # lags x reads experiment and ACF provenance
    reads.tsv                  # validity, peaks and optional ACF cluster labels
    lags.tsv
    acf_profile_all.tsv         # means, SD, SEM and valid/invalid counts
    acf_profile_sample.tsv
    acf_profile_all.pdf
    acf_heatmap_all.pdf
    acf_profile_sample.pdf
    acf_heatmap_sample.pdf
    acf_edges.tsv              # when ACF clustering was requested
    # Additional *_cluster.* and *_acf_cluster.* views when labels exist
```

## Further tutorials

Two executable vignettes cover the locus workflow:

- [Function reference and tutorials](vignettes/function-reference.Rmd):
  a package overview, functions grouped by task, and runnable locus examples.
- [ALAS1 with and without clustering](vignettes/ALAS1-clustered-and-unclustered.Rmd):
  all three plot types in both modes, adjustable clustering and result export.

The additional [LCL fiber-seq data example](https://crystalshann.github.io/plot_selected_Fiber-seq_loci/LCL-fiber-seq-data-example.html)
uses all 31 LCL samples at the ALAS1 promoter region, with unclustered and
optional clustered panels. [R Markdown source](https://crystalshann.github.io/plot_selected_Fiber-seq_loci/LCL-fiber-seq-data-example.Rmd)


The [Leiden and autocorrelation tutorial](https://crystalshann.github.io/plot_selected_Fiber-seq_loci/autocorrelation-tutorial.html)
walks through both independent analyses, ACF clustering, plots and exports with
a [downloadable actual LCL subset with regional VCFs](https://crystalshann.github.io/plot_selected_Fiber-seq_loci/lcl-autocorrelation-example.zip)
and an optional full-cohort rs12470189 LCL analysis.
[Download its R Markdown source](https://crystalshann.github.io/plot_selected_Fiber-seq_loci/autocorrelation-tutorial.Rmd).
The real example preserves the project's phased-read selection; the general
package workflow above does not require LCL-specific phasing or allele reports.

After installing a built release, open the two bundled vignettes with:

```r
vignette("function-reference", package = "selectFiberseqLociWorkflow")
vignette("ALAS1-clustered-and-unclustered", package = "selectFiberseqLociWorkflow")
```

To include vignettes when installing from GitHub, set `build_vignettes = TRUE`
in `remotes::install_github()`, with `knitr`, `rmarkdown` and Pandoc available.
To knit local HTML previews from the package root after installing the package:

```r
rmarkdown::render("vignettes/function-reference.Rmd")
rmarkdown::render("vignettes/ALAS1-clustered-and-unclustered.Rmd")
```
