#' Lift genomic coordinates from one genome assembly to another.
#'
#' This function takes a GRanges object with genomic coordinates in one genome
#' assembly and lifts them to target genome assembly using a chain file.
#'
#' @param x A GRanges object with genomic coordinates in the original assembly.
#' @param to The target genome assembly (e.g., "hg38").
#' @param chain The path to the chain file containing the liftover mapping.
#' Can be provided in gzipped or non-gzipped format. If omitted, the function
#' will look in the default BiocFileCache for a properly named chain file.
#' @param bfc A BiocFileCache object (optional), if not provided (most typically)
#' the default location will be used.
#' @param keep_failed Logical scalar (default \code{TRUE}). If \code{TRUE},
#' input ranges that fail to lift over are retained in their original position
#' as zero-width placeholder ranges (\code{width == 0}) on a valid target
#' seqlevel, with \code{badLiftOver = "failed"} and the untouched source range
#' stored in \code{mcols(res)$old_gr}. If \code{FALSE}, failed ranges are
#' dropped from the output.
#' @param max_width_ratio Positive numeric scalar (default \code{4}). Lifted
#' ranges whose target span exceeds \code{max_width_ratio} times the original
#' width are flagged with \code{"width_expansion"} in \code{badLiftOver}. Set
#' to \code{Inf} to disable width-expansion flagging.
#' @param min_match Numeric scalar in \code{[0, 1]} (default \code{0.95}).
#' Minimum fraction of original bases that must map onto a target chromosome;
#' lifted ranges below this threshold are retained in the output and flagged
#' with \code{"low_match"} in \code{badLiftOver}. Set to \code{0} to disable,
#' \code{0.5} (or lower) for repetitive/CNV regions, or \code{1} to require
#' 100\% base mapping.
#'
#' @return A GRanges object with lifted genomic coordinates in the target
#' assembly. All original metadata columns from \code{x} are preserved, along
#' with three additional metadata columns:
#' \describe{
#'   \item{\code{orig_idx}}{Integer index mapping each output row back to its
#'     input range in \code{x}. Split ranges produce multiple rows sharing the
#'     same \code{orig_idx}.}
#'   \item{\code{old_gr}}{A \code{GRanges} column storing the original source
#'     coordinates (with source \code{seqinfo}/\code{genome}).}
#'   \item{\code{badLiftOver}}{Character vector flagging potential liftover
#'     issues: \code{NA} for clean 1-to-1 liftOvers, or semicolon-separated
#'     combinations of \code{"failed"}, \code{"chr_change"},
#'     \code{"width_expansion"}, \code{"low_match"}, and \code{"split"}.}
#' }
#'
#' @examples
#' # Lift over the coordinates of the first 10 genes in the hg19 assembly
#' # to the hg38 assembly
#' library(easylift)
#' gr <- GRanges(
#'   seqname = Rle(c("chr1", "chr2"), c(100000, 100000)),
#'   ranges = IRanges(start = 1, end = 200000)
#' )
#' # Here, "hg19" is the source genome
#' genome(gr) <- "hg19"
#'
#' # Here, we use the `system.file()` function because the chain file is in the
#' # package (however if you need to point to any other file on your machine,
#' # just do 'chain <- "path/to/your/hg19ToHg38.over.chain.gz"'):
#' chain <- system.file("extdata", "hg19ToHg38.over.chain.gz", package = "easylift")
#'
#' # Here, "hg38" is the target genome
#' easylift(gr, "hg38", chain)
#'
#' \donttest{
#' # To use `BiocFileCache` for the chain file, add it to the cache as follows:
#' chain_file <- "/path/to/your/hg19ToHg38.over.chain.gz"
#' bfc <- BiocFileCache()
#'
#' # Add chain file to cache if already not available
#' if (nrow(bfcquery(bfc, basename(chain_file))) == 0)
#'    bfcadd(bfc, chain_file)
#'
#' # Then, use it in `easylift` like this:
#'
#' easylift(gr, "hg38")
#' # or
#' gr |> easylift("hg38")
#' }
#' @import GenomicRanges
#' @import GenomeInfoDb
#' @import rtracklayer
#' @import R.utils
#' @import tools
#' @import BiocFileCache
#' @import methods
#' @importFrom IRanges IRanges
#' @importFrom S4Vectors mcols mcols<-
#' @seealso
#' \code{\link[rtracklayer]{liftOver}} function from the \code{rtracklayer} package,
#' which is the basis for \code{easylift}.
#' @export
easylift <- function(x, to, chain, bfc,
                     keep_failed = TRUE,
                     max_width_ratio = 4,
                     min_match = 0.95) {
  args <- .perform_sanity_check(
    x, to, chain, bfc,
    keep_failed = keep_failed,
    max_width_ratio = max_width_ratio,
    min_match = min_match
  )
  x <- args$x
  to <- args$to
  chain <- args$chain
  bfc <- args$bfc
  unique_genomes <- args$unique_genomes

  # Convert the input GRanges to the "UCSC" seqlevels style if not already
  lvls <- GenomeInfoDb::seqlevels(x)
  styles <- tryCatch(
    GenomeInfoDb::seqlevelsStyle(lvls),
    error = function(e) NULL
  )
  if (!is.null(styles) && !("UCSC" %in% styles)) {
    GenomeInfoDb::seqlevelsStyle(lvls) <- "UCSC"
    GenomeInfoDb::seqlevels(x) <- lvls
  }

  if (.is_faulty(chain)) {
    chain <- .get_chain_from_BiocFileCache(unique_genomes, to, bfc)
  }

  # Check if the chain file is gzipped and unzip if needed
  if (tools::file_ext(chain) == "gz") {
    unzipped_chain <- tempfile(fileext = ".chain")
    on.exit(unlink(unzipped_chain), add = TRUE)
    R.utils::gunzip(chain,
                    destname = unzipped_chain,
                    overwrite = TRUE,
                    remove = FALSE)
    chain <- unzipped_chain
  }

  # Load the chain file
  ch <- rtracklayer::import.chain(chain)

  # Check if the 'to' genome is valid and available
  to_seqinfo <-
    GenomeInfoDb::getChromInfoFromUCSC(to,
                                       assembled.molecules.only = TRUE,
                                       as.Seqinfo = TRUE)
  if (is.null(to_seqinfo)) {
    stop("The genome", to, "is not available or recognized.")
  }

  # LiftOver the genomic coordinates
  lifted_list <- rtracklayer::liftOver(x, ch)

  cur <- .annotate_liftover(
    x = x,
    lifted_list = lifted_list,
    to_seqinfo = to_seqinfo,
    to = to,
    keep_failed = keep_failed,
    max_width_ratio = max_width_ratio,
    min_match = min_match
  )

  return(cur)
}

.annotate_liftover <- function(x, lifted_list, to_seqinfo, to,
                               keep_failed = TRUE,
                               max_width_ratio = 4,
                               min_match = 0.95) {
  n_lifted <- unname(lengths(lifted_list))
  n_x <- length(x)

  lifted <- unlist(lifted_list, use.names = FALSE)
  orig_idx <- rep(seq_len(n_x), n_lifted)
  is_split <- n_lifted[orig_idx] > 1L

  old_gr_all <- GenomicRanges::granges(x)
  old_lifted <- old_gr_all[orig_idx]

  # Compute target bounding span and mapped bases per (orig_idx, seqname) to
  # detect width expansion and low_match for both 1-to-1 and split liftOvers
  lifted_w <- GenomicRanges::width(lifted)
  piece_span <- lifted_w
  piece_mapped <- lifted_w
  split_x_idx <- which(n_lifted > 1L)
  if (length(split_x_idx) > 0L) {
    span_grl <- range(lifted_list[split_x_idx], ignore.strand = TRUE)
    span_gr <- unlist(span_grl, use.names = FALSE)
    span_orig_idx <- rep(split_x_idx, lengths(span_grl))
    split_rows <- which(is_split)
    lifted_key <- paste0(
      orig_idx[split_rows], "\r",
      as.character(GenomicRanges::seqnames(lifted)[split_rows])
    )
    span_key <- paste0(
      span_orig_idx, "\r",
      as.character(GenomicRanges::seqnames(span_gr))
    )
    grp_id <- match(lifted_key, span_key)
    piece_span[split_rows] <- GenomicRanges::width(span_gr)[grp_id]
    grp_mapped <- as.numeric(rowsum(lifted_w[split_rows], grp_id, reorder = TRUE))
    piece_mapped[split_rows] <- grp_mapped[grp_id]
  }

  chr_change <- as.character(GenomicRanges::seqnames(lifted)) !=
    as.character(GenomicRanges::seqnames(old_lifted))
  old_w <- GenomicRanges::width(old_lifted)
  width_exp <- old_w > 0L & (piece_span / old_w) > max_width_ratio
  low_match <- min_match > 0 & old_w > 0L & (piece_mapped / old_w) < min_match

  flags <- rep("", length(lifted))
  flags[chr_change] <- "chr_change"
  flags[width_exp] <- ifelse(
    nzchar(flags[width_exp]),
    paste0(flags[width_exp], ";width_expansion"),
    "width_expansion"
  )
  flags[low_match] <- ifelse(
    nzchar(flags[low_match]),
    paste0(flags[low_match], ";low_match"),
    "low_match"
  )
  flags[is_split] <- ifelse(
    nzchar(flags[is_split]),
    paste0(flags[is_split], ";split"),
    "split"
  )
  flags[!nzchar(flags)] <- NA_character_

  lifted_mcols <- S4Vectors::mcols(x)[orig_idx, , drop = FALSE]
  lifted_mcols$orig_idx <- orig_idx
  lifted_mcols$old_gr <- old_lifted
  lifted_mcols$badLiftOver <- flags
  S4Vectors::mcols(lifted) <- lifted_mcols

  failed_idx <- which(n_lifted == 0L)
  if (keep_failed && length(failed_idx) > 0L) {
    target_lvls <- GenomeInfoDb::seqlevels(to_seqinfo)
    orig_chr <- as.character(GenomicRanges::seqnames(old_gr_all[failed_idx]))
    placeholder_chr <- ifelse(orig_chr %in% target_lvls, orig_chr, target_lvls[1L])
    failed_gr <- GenomicRanges::GRanges(
      seqnames = placeholder_chr,
      ranges = IRanges::IRanges(start = 1L, width = 0L),
      strand = "*"
    )
    failed_mcols <- S4Vectors::mcols(x)[failed_idx, , drop = FALSE]
    failed_mcols$orig_idx <- failed_idx
    failed_mcols$old_gr <- old_gr_all[failed_idx]
    failed_mcols$badLiftOver <- rep("failed", length(failed_idx))
    S4Vectors::mcols(failed_gr) <- failed_mcols

    union_lvls <- union(
      GenomeInfoDb::seqlevels(lifted),
      GenomeInfoDb::seqlevels(failed_gr)
    )
    GenomeInfoDb::seqlevels(lifted) <- union_lvls
    GenomeInfoDb::seqlevels(failed_gr) <- union_lvls

    cur <- c(lifted, failed_gr)
    cur <- cur[order(S4Vectors::mcols(cur)$orig_idx)]
  } else {
    cur <- lifted
  }

  if (!is.null(names(x))) {
    names(cur) <- names(x)[S4Vectors::mcols(cur)$orig_idx]
  }

  used_lvls <- GenomeInfoDb::seqlevelsInUse(cur)
  if (any(!(used_lvls %in% GenomeInfoDb::seqlevels(to_seqinfo)))) {
    full_seqinfo <- GenomeInfoDb::getChromInfoFromUCSC(to, as.Seqinfo = TRUE)
    keep_lvls <- intersect(
      GenomeInfoDb::seqlevels(full_seqinfo),
      union(GenomeInfoDb::seqlevels(to_seqinfo), used_lvls)
    )
    to_seqinfo <- full_seqinfo[keep_lvls]
  }

  GenomeInfoDb::seqlevels(cur) <- GenomeInfoDb::seqlevels(to_seqinfo)
  GenomeInfoDb::seqinfo(cur) <- to_seqinfo

  return(cur)
}

### 'from' and 'to' are single strings of UCSC genome names, and 'bfc' is a BiocFileCache object
.get_chain_from_BiocFileCache <- function(from, to, bfc) {
  is_bfc_faulty <- .is_faulty(bfc)
  if (is_bfc_faulty) {
    bfc <- BiocFileCache()
  }
  capTo <-
    paste0(toupper(substr(to, 1, 1)), substr(to, 2, nchar(to)))
  trychainfile <- paste0(from, "To", capTo, ".over.chain")
  q <- bfcquery(bfc, trychainfile)
  if (nrow(q) == 0) {
    bfc_str <- if (is_bfc_faulty)
      "default"
    else
      "provided"
    stop(
      "Chain file not specified and filename with ",
      trychainfile,
      " pattern not found in BiocFileCache ",
      bfc_str,
      " location."
    )
  }
  chain <- bfc[[q$rid[1]]]
  return(chain)
}

# chain is expected to be string path of a chain file
.is_faulty <- function(y) {
  return(missing(y) || is.null(y))
}

.is_available <- function(y) {
  return(!missing(y) && !is.null(y))
}

.perform_sanity_check <- function(x, to, chain, bfc,
                                  keep_failed = TRUE,
                                  max_width_ratio = 4,
                                  min_match = 0.95) {
  if (missing(chain)) {
    chain <- NULL
  }
  if (missing(bfc)) {
    bfc <- NULL
  }
  if (.is_faulty(x)) {
    stop("Please provide a 'GRanges' object 'x' with genomic coordinates.")
  }
  if (!is(x, "GRanges")) {
    stop("Please provide a valid 'GRanges' object 'x'.")
  }
  if (length(x) == 0L) {
    stop("The 'GRanges' object 'x' is empty.")
  }
  if (.is_faulty(to)) {
    stop("Please provide the target genome assembly 'to'.")
  }
  if (!is.character(to)) {
    stop("Please provide the target genome assembly 'to' as a string.")
  }
  if (.is_available(chain)) {
    if (!is.character(chain)) {
      stop("Please provide the chain file path 'chain' as a string.")
    }
  }
  if (.is_available(bfc)) {
    if (!is(bfc, "BiocFileCache")) {
      stop("Please provide a 'BiocFileCache' object 'bfc'.")
    }
  }
  if (!is.logical(keep_failed) || length(keep_failed) != 1L || is.na(keep_failed)) {
    stop("'keep_failed' must be a single logical value (TRUE or FALSE).")
  }
  if (!is.numeric(max_width_ratio) || length(max_width_ratio) != 1L ||
      is.na(max_width_ratio) || max_width_ratio <= 0) {
    stop("'max_width_ratio' must be a single positive numeric value.")
  }
  if (!is.numeric(min_match) || length(min_match) != 1L ||
      is.na(min_match) || min_match < 0 || min_match > 1) {
    stop("'min_match' must be a single numeric value between 0 and 1.")
  }
  if (anyNA(GenomeInfoDb::genome(x))) {
    stop("The genome information is missing. Please set genome(x) before using easylift.")
  }
  unique_genomes <- unique(GenomeInfoDb::genome(x))
  if (length(unique_genomes) > 1) {
    stop(
      "The 'GRanges' object 'x' contains genomic coordinates from multiple genomes. ",
      "Please provide 'x' with coordinates from a single genome assembly."
    )
  }
  return(list(
    x = x,
    to = to,
    chain = chain,
    bfc = bfc,
    unique_genomes = unique_genomes
  ))
}
