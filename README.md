
# easylift

<!-- badges: start -->

[![GitHub
issues](https://img.shields.io/github/issues/nahid18/easylift)](https://github.com/nahid18/easylift/issues)
[![GitHub
pulls](https://img.shields.io/github/issues-pr/nahid18/easylift)](https://github.com/nahid18/easylift/pulls)
<!-- badges: end -->

The goal of `easylift` is to perform genomic liftover given `GRanges`
and `chain` file. `easylift` was developed as part of the 
[tidyomics project](https://www.biorxiv.org/content/10.1101/2023.09.10.557072v2)'s
[open challenges](https://github.com/orgs/tidyomics/projects/1).

## Installation

``` r
if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install("easylift")
```

## Documentation

To view documentation:

``` r
browseVignettes("easylift")
```

## Import

Import the libraries

``` r
library("easylift")
```

Call `easylift` with `GRanges` object, target genome and the chain file.

``` r
gr <- GRanges(
  seqname = Rle(
    c("chr1", "chr2"), 
    c(100000, 100000)
  ),
  ranges = IRanges(
    start = 1, 
    end = 200000
  )
)
# "hg19" is the source genome
genome(gr) <- "hg19"
# chain file path
chain <- "hg19ToHg38.over.chain.gz"

# Here, "hg38" is the target genome
easylift(gr, "hg38", chain)
```

### BiocFileCache

To use `BiocFileCache` for the chain file, add it to the cache:

``` r
chain_file <- "/path/to/your/hg19ToHg38.over.chain.gz"
bfc <- BiocFileCache()

# Add chain file to cache if already not available
if (nrow(bfcquery(bfc, basename(chain_file))) == 0)
    bfcadd(bfc, chain_file)
```

Then, use it in `easylift`:

``` r
easylift(gr, "hg38") 
# or
gr |> easylift("hg38") 
```

### Liftover QC and Tracking

All original `mcols(gr)` columns are preserved, and `easylift()` adds
three metadata columns to the returned `GRanges`:

- `orig_idx`: index mapping each output row back to the input `gr`
  (split ranges share the same `orig_idx`).
- `old_gr`: a `GRanges` column storing the original source coordinates
  and genome.
- `badLiftOver`: `NA` for clean 1-to-1 liftOvers, or semicolon-separated
  flags from `"failed"`, `"chr_change"`, `"width_expansion"`,
  `"low_match"`, and `"split"`.

By default, failed ranges are kept in place as zero-width placeholders
(`keep_failed = TRUE`), spans exceeding 4x the input width are flagged
(`max_width_ratio = 4`), and lifted ranges with fewer than 95% of bases
mapped are retained and flagged `"low_match"` (`min_match = 0.95`,
tunable in `[0, 1]`, e.g., `0.5` for CNVs or `0` to disable):

``` r
res <- easylift(gr, "hg38", chain, keep_failed = TRUE, max_width_ratio = 4, min_match = 0.95)

# Keep only clean 1-to-1 liftOvers
clean <- res[is.na(res$badLiftOver)]
```

## Citation

To get the up-to-date citation and BibTeX entry for your installed
version of `easylift`, run:

``` r
citation("easylift")
```

Please note that the `easylift` was only made possible thanks to many
other R and bioinformatics software authors, which are cited either in
the vignettes and/or the paper(s) describing this package.

## Code of Conduct

Please note that the `easylift` project is released with a [Contributor
Code of Conduct](http://bioconductor.org/about/code-of-conduct/). By
contributing to this project, you agree to abide by its terms.
