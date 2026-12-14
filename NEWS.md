# Rsearch 1.2.2

## New features

* `plot_base_quality()`, `plot_ee_rate_dist()`, `plot_read_quality()`,
  `plot_size_dist()`, `vs_merging_lengths()`, `vs_optimize_truncee_rate()`,
  and `vs_optimize_truncqual()` gain the arguments `title_size` and
  `axis_title_size` for setting the font size of the plot title and axis
  titles. The defaults keep the current appearance of the plots.

## Bug fixes

* `plot_base_quality()` now includes the reverse reads when setting the lower
  y-axis limit. Previously, low quality scores in the reverse reads could fall
  outside the plot.

* The plot titles of `vs_optimize_truncee_rate()` and
  `vs_optimize_truncqual()` now state `size >= min_size`, matching the
  filtering used in the calculation.

## Dependencies

* `ape` has moved from `Imports` to `Suggests` and is now an optional
  dependency.

## Documentation

* The documentation now uses "mean" instead of "average" throughout.

* The description of the expected error (EE) rate has been corrected: it is
  the expected number of errors divided by read length, i.e. the mean error
  probability per base, not the sum.

* The Details sections of the plotting and optimization functions have been
  rewritten for clarity.

# Rsearch 1.2.1

## Changes

* Moved `phyloseq` from `Imports` to `Suggests`, making it an optional dependency.

## Documentation

* Updated the documentation to reflect the changes surrounding `phyloseq`.
* Expanded the package description.

# Rsearch 1.2.0

## Changes

* Changed the default value of the `minlen` parameter to ensure compatibility 
with newer versions of VSEARCH.

## Documentation

* Updated the package citation to reference the correct associated paper.


# Rsearch 1.1.0

## New features

* Added `taxonomy_distance()` for calculating pairwise taxonomic
  distances between OTUs from a taxonomy table.

* Added support for filtering taxonomy assignments by confidence scores
  through a new `confidence` argument in `taxonomy_tree()` and
  `taxonomy_distance()`.

* Extended `vs_cluster_unoise()` and `vs_cluster_size()` with new arguments for 
controlling output from clustering output: `clusters` and `uc`. The `uc` 
argument was also added to `vs_usearch_global()`.

* Added a verbose argument to functions that print progress messages or other 
information to the console.

* Updated `vs_optimize_truncee_rate()` and `vs_optimize_truncqual()` with an 
option to randomly sample 10,000 sequences when the input contains more than 
10,000 sequences, thereby reducing computation time.

## Documentation

* Updated function documentation and package website to describe the new 
taxonomy-distance functionality, clustering output options, and other newly 
introduced arguments.

## Tutorial

* Updated the tutorial to display the correct figure
