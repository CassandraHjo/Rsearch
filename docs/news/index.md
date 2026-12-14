# Changelog

## Rsearch 1.2.2

### Changes

- Moved `ape` from `Imports` to `Suggests`, making it an optional
  dependency.
- Updated average to mean.
- Adding option for changing the size of axis titles and plot titles.

## Rsearch 1.2.1

CRAN release: 2026-11-04

### Changes

- Moved `phyloseq` from `Imports` to `Suggests`, making it an optional
  dependency.

### Documentation

- Updated the documentation to reflect the changes surrounding
  `phyloseq`.
- Expanded the package description.

## Rsearch 1.2.0

CRAN release: 2026-09-18

### Changes

- Changed the default value of the `minlen` parameter to ensure
  compatibility with newer versions of VSEARCH.

### Documentation

- Updated the package citation to reference the correct associated
  paper.

## Rsearch 1.1.0

CRAN release: 2026-07-20

### New features

- Added
  [`taxonomy_distance()`](https://cassandrahjo.github.io/Rsearch/reference/taxonomy_distance.md)
  for calculating pairwise taxonomic distances between OTUs from a
  taxonomy table.

- Added support for filtering taxonomy assignments by confidence scores
  through a new `confidence` argument in
  [`taxonomy_tree()`](https://cassandrahjo.github.io/Rsearch/reference/taxonomy_tree.md)
  and
  [`taxonomy_distance()`](https://cassandrahjo.github.io/Rsearch/reference/taxonomy_distance.md).

- Extended
  [`vs_cluster_unoise()`](https://cassandrahjo.github.io/Rsearch/reference/vs_cluster_unoise.md)
  and
  [`vs_cluster_size()`](https://cassandrahjo.github.io/Rsearch/reference/vs_cluster_size.md)
  with new arguments for controlling output from clustering output:
  `clusters` and `uc`. The `uc` argument was also added to
  [`vs_usearch_global()`](https://cassandrahjo.github.io/Rsearch/reference/vs_usearch_global.md).

- Added a verbose argument to functions that print progress messages or
  other information to the console.

- Updated
  [`vs_optimize_truncee_rate()`](https://cassandrahjo.github.io/Rsearch/reference/vs_optimize_truncee_rate.md)
  and
  [`vs_optimize_truncqual()`](https://cassandrahjo.github.io/Rsearch/reference/vs_optimize_truncqual.md)
  with an option to randomly sample 10,000 sequences when the input
  contains more than 10,000 sequences, thereby reducing computation
  time.

### Documentation

- Updated function documentation and package website to describe the new
  taxonomy-distance functionality, clustering output options, and other
  newly introduced arguments.

### Tutorial

- Updated the tutorial to display the correct figure
