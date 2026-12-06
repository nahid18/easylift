# easylift 2.0.0

* Added `orig_idx`, `old_gr` (`GRanges` metadata column), and `badLiftOver` QC
  flags (`"failed"`, `"chr_change"`, `"width_expansion"`, `"split"`) while
  preserving all original metadata columns.
* Added `keep_failed` (default `TRUE`, retaining failed ranges as safe
  zero-width placeholders) and `max_width_ratio` (default `4`) parameters.
* Fixed UCSC `seqlevelsStyle` normalization for non-UCSC seqnames (e.g., NCBI
  `"1"`) and unplaced contigs.


# easylift 1.0.0

* Bioconductor release 3.18


# easylift 0.99.9

* Bug fixes and further improvements to the code.


# easylift 0.99.1

* Updated the code and documentation to reflect the changes suggested by the Bioconductor team.


# easylift 0.99.0

* Submitted to Bioconductor
