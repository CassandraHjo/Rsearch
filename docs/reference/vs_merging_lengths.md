# Length statistics after merging

`vs_merging_lengths` computes length statistics for forward reads,
reverse reads, merged reads, and their overlaps before and after
merging.

## Usage

``` r
vs_merging_lengths(
  fastq_input,
  reverse = NULL,
  minovlen = 10,
  minlen = 1,
  threads = 1,
  plot_title = TRUE,
  title_size = 14,
  axis_title_size = 14,
  tmpdir = NULL
)
```

## Arguments

- fastq_input:

  (Required). A FASTQ file path, a FASTQ tibble (forward reads), or a
  paired-end tibble of class `"pe_df"`. See *Details*.

- reverse:

  (Optional). A FASTQ file path or FASTQ tibble containing reverse
  reads. Optional if `fastq_input` is a `"pe_df"` object.

- minovlen:

  (Optional). Minimum overlap between the merged reads. Must be at
  least 5. Defaults to `10`.

- minlen:

  (Optional). Minimum number of bases a sequence must have to be
  retained. Defaults to `1`.

- threads:

  (Optional). Number of computational threads to be used by `VSEARCH`.
  Defaults to `1`.

- plot_title:

  (Optional). If `TRUE` (default), a summary title will be displayed in
  the plot. Set to `FALSE` for no title.

- title_size:

  (Optional). Font size (in pt) of the summary title above the plot.
  Defaults to `14`.

- axis_title_size:

  (Optional). Font size (in pt) of the common axis titles
  (`"Length (bases)"` and `"Number of reads"`). Defaults to `14`.

- tmpdir:

  (Optional). Path to the directory where temporary files should be
  written when tables are used as input or output. Defaults to `NULL`,
  which resolves to the session-specific temporary directory
  ([`tempdir()`](https://rdrr.io/r/base/tempfile.html)).

## Value

A tibble with the following columns:

- `length_1`: The length of the forward reads.

- `length_2`: The length of the reverse reads.

- `length_merged`: The length of the merged reads.

- `length_overlap`: The length of the overlap between the forward and
  reverse reads.

In case of missing values for the latter two columns, it means that the
corresponding reads were not merged.

The tibble includes additional attributes:

- `plot`:

  A
  [`ggplot2`](https://ggplot2.tidyverse.org/reference/ggplot2-package.html)
  object visualizing the returned data frame.

- `statistics`:

  Additional statistics returned from
  [`vs_fastq_mergepairs`](https://cassandrahjo.github.io/Rsearch/reference/vs_fastq_mergepairs.md).

## Details

The read pairs are merged with
[`vs_fastq_mergepairs`](https://cassandrahjo.github.io/Rsearch/reference/vs_fastq_mergepairs.md),
where the arguments `minovlen`, `minlen`, and `threads` are described in
more detail. The lengths of the forward, reverse, and merged reads are
then matched by read ID, i.e. the first word of the `Header`, with any
`/1` or `/2` suffix removed. The overlap length is calculated as
`length_1 + length_2 - length_merged`.

These length statistics are typically used to tune the trimming and
filtering of reads before merging, so that the merged reads are of high
quality.

The returned plot has four panels showing the length distributions of
the forward reads, reverse reads, merged reads, and overlaps. If all
forward or all reverse reads have the same length, that panel is shown
as a single bar. With `plot_title = TRUE`, a title above the panels
states how many read pairs were merged. The font sizes of this title and
of the common axis titles can be adjusted with `title_size` and
`axis_title_size`. The panel titles keep their default size.

`fastq_input` and `reverse` can be either file paths to FASTQ files or
FASTQ objects. FASTQ objects are tibbles containing the columns
`Header`, `Sequence`, and `Quality`, see
[`readFastq`](https://rdrr.io/pkg/microseq/man/readFastq.html). If
`fastq_input` is an object of class `"pe_df"`, the reverse reads are
taken from its `"reverse"` attribute, unless `reverse` is given
explicitly. Such objects are created by
[`fastx_synchronize`](https://cassandrahjo.github.io/Rsearch/reference/fastx_synchronize.md)
and
[`vs_fastx_trim_filt`](https://cassandrahjo.github.io/Rsearch/reference/vs_fastx_trim_filt.md).

## References

<https://github.com/torognes/vsearch>

## See also

[`vs_fastq_mergepairs`](https://cassandrahjo.github.io/Rsearch/reference/vs_fastq_mergepairs.md)

## Examples

``` r
if (FALSE) { # \dontrun{
# Define arguments
R1.file <- file.path(file.path(path.package("Rsearch"), "extdata"),
                     "small_R1.fq")
R2.file <- file.path(file.path(path.package("Rsearch"), "extdata"),
                     "small_R2.fq")

# Run function
merging.tbl <- vs_merging_lengths(fastq_input = R1.file,
                                  reverse = R2.file)

# Display plot
merging_stats_plot <- attr(merging.tbl, "plot")
print(merging_stats_plot)

# Run function with larger title and smaller axis titles
merging.tbl <- vs_merging_lengths(fastq_input = R1.file,
                                  reverse = R2.file,
                                  title_size = 20,
                                  axis_title_size = 11)
print(attr(merging.tbl, "plot"))

} # }
```
