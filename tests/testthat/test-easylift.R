library(GenomicRanges)
library(BiocFileCache)
library(IRanges)

test_that("easylift function tests with valid chain files", {
  chain_path <- system.file("extdata", "hg19ToHg38.over.chain", package = "easylift")
  chain_gz <- system.file("extdata", "hg19ToHg38.over.chain.gz", package = "easylift")

  gr1 <- GenomicRanges::GRanges(
    seqnames = "chr1",
    ranges = IRanges::IRanges(start = 10001, end = 11000),
    strand = "+"
  )
  genome(gr1) <- "hg19"

  res_plain <- easylift(x = gr1, to = "hg38", chain = chain_path)
  res_gz <- easylift(x = gr1, to = "hg38", chain = chain_gz)
  # Consecutive .gz calls must not collide on temporary unzipped chain files
  res_gz2 <- easylift(x = gr1, to = "hg38", chain = chain_gz)

  expect_s4_class(res_plain, "GRanges")
  expect_identical(res_plain, res_gz)
  expect_identical(res_gz, res_gz2)
  expect_true(validObject(res_plain))
  expect_equal(unique(genome(res_plain)), "hg38")
  expect_equal(length(res_plain), 1L)
  expect_equal(as.character(seqnames(res_plain)), "chr1")
  expect_equal(start(res_plain), 10001L)
  expect_equal(end(res_plain), 11000L)
  expect_equal(mcols(res_plain)$orig_idx, 1L)
  expect_true(is.na(mcols(res_plain)$badLiftOver))
  expect_s4_class(mcols(res_plain)$old_gr, "GRanges")
  expect_equal(start(mcols(res_plain)$old_gr), 10001L)
  expect_equal(end(mcols(res_plain)$old_gr), 11000L)
  expect_equal(unique(genome(mcols(res_plain)$old_gr)), "hg19")
})

test_that("easylift tracks clean, failed, chr_change, split, and width_expansion on real hg19ToHg38 chain", {
  chain_path <- system.file("extdata", "hg19ToHg38.over.chain", package = "easylift")

  # Real hg19 coordinates exercising every liftover outcome against UCSC hg19ToHg38.over.chain:
  # 1. Clean 1-to-1 liftover (chr1:10001-11000 -> chr1:10001-11000)
  # 2. Failed liftover near start of chr1 (unmapped telomeric region)
  # 3. Failed liftover past hg38 chr1 length (249,245,000 > 248,956,422) -> tests OOB seqinfo safety
  # 4. Pure 1-to-1 chromosome change (chr1:223725700-223726199 -> chr9:136033417-136033916)
  # 5. Pure split on same chromosome without width expansion (chr1:1566060-1566080 -> 2 pieces, span 22bp)
  # 6. Split with dramatic width expansion (chr1:148314231-148314251, 21bp -> 2 pieces spanning 478,571bp)
  # 7. Split with chromosome change, no width expansion (chr1:143149350-143150349 -> 4 pieces on chr21)
  # 8. Split across TWO chromosomes (chr1:177327-227467 -> 2 pieces on chr1 + 1 piece on chr19)
  gr <- GenomicRanges::GRanges(
    seqnames = "chr1",
    ranges = IRanges::IRanges(
      start = c(10001, 100, 249245000, 223725700, 1566060, 148314231, 143149350, 177327),
      end   = c(11000, 199, 249246000, 223726199, 1566080, 148314251, 143150349, 227467)
    ),
    strand = c("+", "+", "-", "+", "+", "+", "+", "+"),
    gene_id = paste0("G", seq_len(8)),
    score = seq_len(8) * 10
  )
  names(gr) <- paste0("reg", seq_len(8))
  genome(gr) <- "hg19"

  res <- easylift(gr, "hg38", chain_path)
  expect_true(validObject(res))
  expect_equal(unique(genome(res)), "hg38")

  # All original metadata columns + new QC columns present in expected order
  expect_identical(
    colnames(mcols(res)),
    c("gene_id", "score", "orig_idx", "old_gr", "badLiftOver")
  )
  # old_gr stores bare GRanges (no duplicated user metadata columns) with source genome
  expect_s4_class(mcols(res)$old_gr, "GRanges")
  expect_equal(ncol(mcols(mcols(res)$old_gr)), 0L)
  expect_equal(unique(genome(mcols(res)$old_gr)), "hg19")

  # Every input index 1..8 is represented in non-decreasing input order
  expect_equal(unique(mcols(res)$orig_idx), seq_len(8))
  expect_false(is.unsorted(mcols(res)$orig_idx))
  expect_equal(names(res), names(gr)[mcols(res)$orig_idx])
  expect_equal(mcols(res)$gene_id, mcols(gr)$gene_id[mcols(res)$orig_idx])
  expect_equal(mcols(res)$score, mcols(gr)$score[mcols(res)$orig_idx])
  expect_equal(start(mcols(res)$old_gr), start(gr)[mcols(res)$orig_idx])
  expect_equal(end(mcols(res)$old_gr), end(gr)[mcols(res)$orig_idx])

  # 1. Clean 1-to-1
  r1 <- res[mcols(res)$orig_idx == 1L]
  expect_equal(length(r1), 1L)
  expect_true(is.na(mcols(r1)$badLiftOver))
  expect_equal(as.character(seqnames(r1)), "chr1")
  expect_equal(start(r1), 10001L)
  expect_equal(end(r1), 11000L)

  # 2 & 3. Failed ranges (including OOB > hg38 chr1 length)
  r2 <- res[mcols(res)$orig_idx == 2L]
  r3 <- res[mcols(res)$orig_idx == 3L]
  expect_equal(length(r2), 1L)
  expect_equal(length(r3), 1L)
  expect_equal(mcols(r2)$badLiftOver, "failed")
  expect_equal(mcols(r3)$badLiftOver, "failed")
  expect_equal(width(r2), 0L)
  expect_equal(width(r3), 0L)
  expect_equal(as.character(strand(r3)), "*")
  # Untouched hg19 coordinate preserved in old_gr even though > hg38 chr1 length
  expect_equal(start(mcols(r3)$old_gr), 249245000L)
  expect_equal(end(mcols(r3)$old_gr), 249246000L)
  expect_equal(as.character(strand(mcols(r3)$old_gr)), "-")

  # 4. Pure chr_change (1-to-1)
  r4 <- res[mcols(res)$orig_idx == 4L]
  expect_equal(length(r4), 1L)
  expect_equal(as.character(seqnames(r4)), "chr9")
  expect_equal(mcols(r4)$badLiftOver, "chr_change")

  # 5. Pure split (same chr, span ~1.05x <= 4)
  r5 <- res[mcols(res)$orig_idx == 5L]
  expect_equal(length(r5), 2L)
  expect_equal(as.character(seqnames(r5)), c("chr1", "chr1"))
  expect_equal(mcols(r5)$badLiftOver, c("split", "split"))

  # 6. width_expansion;split (21bp -> 478,571bp span on chr1)
  r6 <- res[mcols(res)$orig_idx == 6L]
  expect_equal(length(r6), 2L)
  expect_equal(mcols(r6)$badLiftOver, c("width_expansion;split", "width_expansion;split"))

  # 7. chr_change;low_match;split (4 pieces on chr21 totaling 397/1000 bp = 39.7% mapped)
  r7 <- res[mcols(res)$orig_idx == 7L]
  expect_equal(length(r7), 4L)
  expect_true(all(as.character(seqnames(r7)) == "chr21"))
  expect_true(all(mcols(r7)$badLiftOver == "chr_change;low_match;split"))

  # 8. Cross-chromosome split (2 pieces on chr1 totaling 100/50141 bp, 1 piece on chr19 of 41 bp)
  r8 <- res[mcols(res)$orig_idx == 8L]
  expect_equal(length(r8), 3L)
  expect_equal(as.character(seqnames(r8)), c("chr1", "chr1", "chr19"))
  expect_equal(
    mcols(r8)$badLiftOver,
    c("low_match;split", "low_match;split", "chr_change;low_match;split")
  )

  # keep_failed = FALSE drops failed rows while keeping all lifted rows identical
  res_drop <- easylift(gr, "hg38", chain_path, keep_failed = FALSE)
  expect_false(any(mcols(res_drop)$badLiftOver == "failed", na.rm = TRUE))
  expect_equal(unique(mcols(res_drop)$orig_idx), c(1L, 4L, 5L, 6L, 7L, 8L))
  expect_identical(res_drop, res[is.na(mcols(res)$badLiftOver) | mcols(res)$badLiftOver != "failed"])
})

test_that("max_width_ratio parameter controls width_expansion flagging", {
  chain_path <- system.file("extdata", "hg19ToHg38.over.chain", package = "easylift")

  # Row 1: 21bp -> 478,571bp span on chr1 (ratio ~22,789x)
  # Row 2: 50,141bp -> 80,390bp span on chr1 (ratio ~1.60x) + 41bp on chr19 (ratio < 1)
  gr <- GenomicRanges::GRanges(
    seqnames = "chr1",
    ranges = IRanges::IRanges(
      start = c(148314231, 177327),
      end   = c(148314251, 227467)
    )
  )
  genome(gr) <- "hg19"

  # Disabling width_expansion with Inf
  res_inf <- easylift(gr, "hg38", chain_path, max_width_ratio = Inf)
  expect_false(any(grepl("width_expansion", mcols(res_inf)$badLiftOver)))
  expect_equal(mcols(res_inf[mcols(res_inf)$orig_idx == 1L])$badLiftOver, c("split", "split"))

  # Tightening threshold to 1.5 flags the 1.60x chr1 pieces but NOT the 41bp chr19 piece
  res_tight <- easylift(gr, "hg38", chain_path, max_width_ratio = 1.5, min_match = 0)
  r2_tight <- res_tight[mcols(res_tight)$orig_idx == 2L]
  expect_equal(
    mcols(r2_tight)$badLiftOver,
    c("width_expansion;split", "width_expansion;split", "chr_change;split")
  )
})

test_that("min_match parameter flags low_match while retaining lifted coordinates", {
  chain_path <- system.file("extdata", "hg19ToHg38.over.chain", package = "easylift")

  # 1. chr1:9501-10500 (width 1000): 500bp unmapped (9501-10000) + 500bp mapped (10001-10500) -> exact 50.0% match
  # 2. chr1:10001-11000 (width 1000): 1000/1000 = 100% match
  # 3. chr1:1566060-1566080 (width 21): 2 pieces totaling 20/21 = 95.24% match
  # 4. chr1:143149350-143150349 (width 1000): 4 pieces on chr21 totaling 397/1000 = 39.7% match
  gr <- GenomicRanges::GRanges(
    seqnames = "chr1",
    ranges = IRanges::IRanges(
      start = c(9501, 10001, 1566060, 143149350),
      end   = c(10500, 11000, 1566080, 143150349)
    ),
    id = c("half", "full", "split95", "cnv40")
  )
  genome(gr) <- "hg19"

  # Default min_match = 0.95 keeps the 50% range's coordinates and flags pure "low_match"
  res_def <- easylift(gr, "hg38", chain_path)
  r_half <- res_def[mcols(res_def)$orig_idx == 1L]
  expect_equal(length(r_half), 1L)
  expect_equal(start(r_half), 10001L)
  expect_equal(end(r_half), 10500L)
  expect_equal(mcols(r_half)$badLiftOver, "low_match")
  expect_true(is.na(mcols(res_def[mcols(res_def)$orig_idx == 2L])$badLiftOver))
  expect_equal(mcols(res_def[mcols(res_def)$orig_idx == 3L])$badLiftOver, c("split", "split"))
  expect_true(all(mcols(res_def[mcols(res_def)$orig_idx == 4L])$badLiftOver == "chr_change;low_match;split"))

  # Exact boundary: min_match = 0.5 passes the 50% range; min_match = 0.51 flags it
  res_50 <- easylift(gr, "hg38", chain_path, min_match = 0.5)
  expect_true(is.na(mcols(res_50[mcols(res_50)$orig_idx == 1L])$badLiftOver))
  expect_true(all(mcols(res_50[mcols(res_50)$orig_idx == 4L])$badLiftOver == "chr_change;low_match;split"))

  res_51 <- easylift(gr, "hg38", chain_path, min_match = 0.51)
  expect_equal(mcols(res_51[mcols(res_51)$orig_idx == 1L])$badLiftOver, "low_match")

  # Lowering to 0.35 clears low_match on the 39.7% mapped CNV-like range
  res_35 <- easylift(gr, "hg38", chain_path, min_match = 0.35)
  expect_true(all(mcols(res_35[mcols(res_35)$orig_idx == 4L])$badLiftOver == "chr_change;split"))

  # min_match = 0 disables low_match flagging completely
  res_0 <- easylift(gr, "hg38", chain_path, min_match = 0)
  expect_false(any(grepl("low_match", mcols(res_0)$badLiftOver)))

  # min_match = 1 requires 100% mapping: flags 95.24% split while keeping 100% range clean
  res_1 <- easylift(gr, "hg38", chain_path, min_match = 1)
  expect_true(is.na(mcols(res_1[mcols(res_1)$orig_idx == 2L])$badLiftOver))
  expect_equal(mcols(res_1[mcols(res_1)$orig_idx == 3L])$badLiftOver, c("low_match;split", "low_match;split"))
})

test_that("easylift handles edge cases: all-failed, 0-mcols, NCBI style, and re-lifting", {
  chain_path <- system.file("extdata", "hg19ToHg38.over.chain", package = "easylift")

  # 1. All-failed input (both keep_failed = TRUE and keep_failed = FALSE)
  gr_fail <- GenomicRanges::GRanges(
    seqnames = c("chr1", "chr1"),
    ranges = IRanges::IRanges(start = c(100, 249245000), end = c(200, 249246000)),
    label = c("a", "b")
  )
  genome(gr_fail) <- "hg19"

  res_keep <- easylift(gr_fail, "hg38", chain_path, keep_failed = TRUE)
  expect_true(validObject(res_keep))
  expect_equal(length(res_keep), 2L)
  expect_equal(width(res_keep), c(0L, 0L))
  expect_equal(mcols(res_keep)$label, c("a", "b"))
  expect_equal(mcols(res_keep)$orig_idx, c(1L, 2L))
  expect_equal(mcols(res_keep)$badLiftOver, c("failed", "failed"))
  expect_equal(unique(genome(res_keep)), "hg38")

  res_empty <- easylift(gr_fail, "hg38", chain_path, keep_failed = FALSE)
  expect_true(validObject(res_empty))
  expect_equal(length(res_empty), 0L)
  expect_identical(colnames(mcols(res_empty)), c("label", "orig_idx", "old_gr", "badLiftOver"))
  expect_equal(unique(genome(res_empty)), "hg38")

  # 2. Input with 0 metadata columns
  gr_nomcols <- GenomicRanges::GRanges("chr1", IRanges::IRanges(10001, 11000))
  genome(gr_nomcols) <- "hg19"
  res_nomcols <- easylift(gr_nomcols, "hg38", chain_path)
  expect_identical(colnames(mcols(res_nomcols)), c("orig_idx", "old_gr", "badLiftOver"))

  # 3. NCBI seqlevelsStyle ("1" instead of "chr1") does NOT trigger false chr_change
  gr_ncbi <- GenomicRanges::GRanges("1", IRanges::IRanges(10001, 11000))
  genome(gr_ncbi) <- "hg19"
  res_ncbi <- easylift(gr_ncbi, "hg38", chain_path)
  expect_equal(as.character(seqnames(res_ncbi)), "chr1")
  expect_true(is.na(mcols(res_ncbi)$badLiftOver))

  # 4. Input already carrying orig_idx / old_gr / badLiftOver does not duplicate columns
  gr_relift <- res_nomcols
  genome(gr_relift) <- "hg19"
  res_relift <- easylift(gr_relift, "hg38", chain_path)
  expect_identical(colnames(mcols(res_relift)), c("orig_idx", "old_gr", "badLiftOver"))

  # 5. Failed range on a seqlevel absent from assembled hg38 (e.g. hg19 chrUn_gl000220)
  gr_unplaced <- GenomicRanges::GRanges("chrUn_gl000220", IRanges::IRanges(100, 200))
  genome(gr_unplaced) <- "hg19"
  res_unplaced <- suppressWarnings(easylift(gr_unplaced, "hg38", chain_path))
  expect_true(validObject(res_unplaced))
  expect_equal(mcols(res_unplaced)$badLiftOver, "failed")
  expect_equal(width(res_unplaced), 0L)
  expect_equal(as.character(seqnames(mcols(res_unplaced)$old_gr)), "chrUn_gl000220")

  # 6. Zero-width input range does not produce NaN/error in width ratio check
  gr_zero <- GenomicRanges::GRanges("chr1", IRanges::IRanges(start = 10050, width = 0))
  genome(gr_zero) <- "hg19"
  res_zero <- easylift(gr_zero, "hg38", chain_path)
  expect_true(validObject(res_zero))
  expect_equal(length(res_zero), 1L)
  expect_false(any(grepl("width_expansion", mcols(res_zero)$badLiftOver)))
})

test_that("easylift function tests with error cases", {
  chain_path <- system.file("extdata", "hg19ToHg38.over.chain", package = "easylift")

  # Test with an empty GRanges object
  gr3 <- GenomicRanges::GRanges()
  expect_error(easylift(x = gr3, to = "hg38", chain = chain_path))

  # Test with missing genome information
  gr4 <- GenomicRanges::GRanges(
    seqnames = "chr4",
    ranges = IRanges::IRanges(start = 400, end = 500),
    strand = "+"
  )
  expect_error(easylift(x = gr4, to = "hg38", chain = chain_path))

  # Test with missing target genome
  gr5 <- GenomicRanges::GRanges(
    seqnames = "chr4",
    ranges = IRanges::IRanges(start = 400, end = 500),
    strand = "+"
  )
  genome(gr5) <- "hg19"
  expect_error(easylift(x = gr5, to = NULL, chain = chain_path))
  expect_error(easylift(x = gr5, to = NULL))

  # Invalid keep_failed, max_width_ratio, and min_match arguments
  expect_error(easylift(gr5, "hg38", chain_path, keep_failed = NA))
  expect_error(easylift(gr5, "hg38", chain_path, keep_failed = "TRUE"))
  expect_error(easylift(gr5, "hg38", chain_path, keep_failed = c(TRUE, FALSE)))
  expect_error(easylift(gr5, "hg38", chain_path, max_width_ratio = 0))
  expect_error(easylift(gr5, "hg38", chain_path, max_width_ratio = -2))
  expect_error(easylift(gr5, "hg38", chain_path, max_width_ratio = NA_real_))
  expect_error(easylift(gr5, "hg38", chain_path, max_width_ratio = "4"))
  expect_error(easylift(gr5, "hg38", chain_path, min_match = -0.01))
  expect_error(easylift(gr5, "hg38", chain_path, min_match = 1.01))
  expect_error(easylift(gr5, "hg38", chain_path, min_match = NA_real_))
  expect_error(easylift(gr5, "hg38", chain_path, min_match = "0.95"))
  expect_error(easylift(gr5, "hg38", chain_path, min_match = c(0.5, 0.95)))
})

test_that("easylift succeeds with BiocFileCache and scales to 200k ranges", {
  path <- tempfile()
  bfc <- BiocFileCache(path, ask = FALSE)

  chain_file <- system.file("extdata", "hg19ToHg38.over.chain", package = "easylift")
  bfcadd(bfc, chain_file)
  q <- bfcquery(bfc, chain_file)
  expect_true(nrow(q) > 0, "Chain file should exist in cache.")

  gr <- GenomicRanges::GRanges(
    seqname = Rle(c("chr1", "chr2"), c(100000, 100000)),
    ranges = IRanges::IRanges(start = 1, end = 200000)
  )
  genome(gr) <- "hg19"

  res_bfc <- easylift(gr, "hg38", NULL, bfc)
  expect_s4_class(res_bfc, "GRanges")
  expect_true(validObject(res_bfc))
  expect_equal(unique(mcols(res_bfc)$orig_idx), seq_along(gr))
  expect_no_error(gr |> easylift("hg38", NULL, bfc))
  expect_no_error(easylift(x = gr, to = "hg38", bfc = bfc))

  # Test error when provided bfc is not a BiocFileCache instance
  expect_error(easylift(gr, "hg38", bfc))
  expect_error(gr |> easylift("hg38", bfc))

  # Should error because the chain file was added to tempfile() but not in the
  # default cache location
  expect_error(easylift(gr, "hg38"))
  expect_error(gr |> easylift("hg38"))

  # Test error when provided bfc is not a BiocFileCache instance
  expect_error(easylift(x = gr, to = "hg38", bfc = "bfc"))

  # Test error when chain file not found
  expect_error(easylift(x = gr, to = "hg100"))

  # Test error when invalid chain file provided
  expect_error(easylift(x = gr, to = "hg100", chain = "/random/path/not-found.chain"))
})
