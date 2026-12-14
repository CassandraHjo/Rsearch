# Optimize read truncation with truncee_rate

`vs_optimize_truncee_rate` optimizes the truncation parameter
`truncee_rate` to achieve the best possible merging results. The
function iterates through a specified range of `truncee_rate` values to
identify the optimal value that maximizes the proportion of high-quality
merged read pairs.

## Usage

``` r
vs_optimize_truncee_rate(
  fastq_input,
  reverse = NULL,
  sample_size = 10000,
  minovlen = 10,
  truncee_rate_range = c(seq(0.002, 0.04, by = 0.002)),
  minlen = 1,
  min_size = 2,
  maxee_rate = 0.01,
  threads = 1,
  plot_title = TRUE,
  title_size = 12,
  axis_title_size = 11,
  tmpdir = NULL,
  verbose = TRUE
)
```

## Arguments

- fastq_input:

  (Required). A FASTQ file path, FASTQ tibble (forward reads), or a
  paired-end tibble of class `"pe_df"`. See *Details*.

- reverse:

  (Optional). A FASTQ file path or FASTQ tibble (reverse reads).
  Optional if `fastq_input` is a `"pe_df"` object.

- sample_size:

  (Optional). Number of read pairs to randomly sample for the
  optimization process. Sampling speeds up the process on large
  datasets. Set to `NULL` to use all reads. Defaults to `10000`.

- minovlen:

  (Optional). Minimum overlap between the merged reads. Must be at
  least 5. Defaults to `10`.

- truncee_rate_range:

  (Optional). A numeric vector of `truncee_rate` values to test.
  Sequences are truncated so that their mean expected error per base is
  lower than the specified value. Defaults to
  `(0.002, 0.004, 0.006, 0.008, 0.010, 0.012, 0.014, 0.016, 0.018, 0.020, 0.022, 0.024, 0.026, 0.028, 0.030, 0.032, 0.034, 0.036, 0.038, 0.040)`.

- minlen:

  (Optional). Minimum number of bases a sequence must have to be
  retained. Defaults to `1`.

- min_size:

  (Optional). Minimum copy number (size) for a merged read to be
  included in the results. Defaults to `2`.

- maxee_rate:

  (Optional). Threshold for mean expected error. Must range from `0.0`
  to `1.0`. Defaults to `0.01`. See *Details*.

- threads:

  (Optional). Number of computational threads to be used by `VSEARCH`.
  Defaults to `1`.

- plot_title:

  (Optional). If `TRUE` (default), a summary title will be displayed in
  the plot. Set to `FALSE` for no title.

- title_size:

  (Optional). Font size (in pt) of the summary title above the plot.
  Defaults to `12`.

- axis_title_size:

  (Optional). Font size (in pt) of the axis titles. Defaults to `11`.

- tmpdir:

  (Optional). Path to the directory where temporary files should be
  written when tables are used as input or output. Defaults to `NULL`,
  which resolves to the session-specific temporary directory
  ([`tempdir()`](https://rdrr.io/r/base/tempfile.html)).

- verbose:

  (Optional). Logical. Controls verbosity of the function. If `TRUE`, a
  progress bar is displayed. Defaults to `TRUE`.

## Value

A data frame with the following columns:

- `truncee_rate_value`: Tested `truncee_rate` value.

- `merged_read_pairs`: Count of merged read-pairs with a copy number of
  at least `min_size` after dereplication.

- `R1_length`: Mean length of R1-reads after trimming.

- `R2_length`: Mean length of R2-reads after trimming.

The returned data frame has an attribute named `"plot"` containing a
[`ggplot2`](https://ggplot2.tidyverse.org/reference/ggplot2-package.html)
object based on the returned data frame. The plot visualizes
`truncee_rate` values against `merged_read_pairs`, `R1_length`, and
`R2_length`, with the optimal `truncee_rate` value marked by a red
dashed line.

Additionally, the returned data frame has an attribute named
`"optimal_truncee_rate"` containing the optimal `truncee_rate` value.

## Details

For each value in `truncee_rate_range`, the function runs the following
steps:

1.  The forward and reverse reads are trimmed and filtered together with
    [`vs_fastx_trim_filt`](https://cassandrahjo.github.io/Rsearch/reference/vs_fastx_trim_filt.md).
    Each read is truncated at the first position where its mean expected
    error per base would exceed the `truncee_rate` value. Reads with a
    mean expected error per base above `maxee_rate`, or shorter than
    `minlen`, are then discarded.

2.  The remaining read pairs are merged with
    [`vs_fastq_mergepairs`](https://cassandrahjo.github.io/Rsearch/reference/vs_fastq_mergepairs.md).

3.  The merged reads are dereplicated with
    [`vs_fastx_uniques`](https://cassandrahjo.github.io/Rsearch/reference/vs_fastx_uniques.md),
    and the copy numbers (sizes) of all unique merged sequences with a
    size of at least `min_size` are summed.

The arguments passed on to these functions are described in more detail
in their documentation. If merging fails for a value, the number of
merged read pairs is set to 0 for that value.

The optimal `truncee_rate` is the value that gives the highest number of
merged read pairs. If several values give the same number, the first of
them in `truncee_rate_range` is chosen.

The choice of `min_size` affects the result. A low `min_size` also
counts merged sequences that occur only a few times, while a high
`min_size` counts only frequent merged sequences. Since sequencing
errors tend to produce rare sequences, a higher `min_size` favors
`truncee_rate` values that give error-free merged reads.

The returned plot has two panels: the number of merged read pairs (top)
and the mean lengths of the trimmed R1 and R2 reads (bottom), both
against the tested `truncee_rate` values. The optimal value is marked by
a red dashed line. With `plot_title = TRUE`, a title above the panels
summarizes the result. The font sizes of this title and of the axis
titles can be adjusted with `title_size` and `axis_title_size`. The
panel titles keep their default size.

`fastq_input` and `reverse` can be either file paths to FASTQ files or
FASTQ objects. FASTQ objects are tibbles containing the columns
`Header`, `Sequence`, and `Quality`, see
[`readFastq`](https://rdrr.io/pkg/microseq/man/readFastq.html). If
`fastq_input` is an object of class `"pe_df"`, the reverse reads are
taken from its `"reverse"` attribute, unless `reverse` is given
explicitly.

If the input contains more than `sample_size` read pairs, a random
sample of `sample_size` pairs is used to reduce computation time. The
same reads are sampled from both files so that read pairs are kept
together. Set `sample_size = NULL` to use all reads.

## References

<https://github.com/torognes/vsearch>

## See also

[`vs_fastq_mergepairs`](https://cassandrahjo.github.io/Rsearch/reference/vs_fastq_mergepairs.md),
[`vs_fastx_trim_filt`](https://cassandrahjo.github.io/Rsearch/reference/vs_fastx_trim_filt.md),
[`vs_fastx_uniques`](https://cassandrahjo.github.io/Rsearch/reference/vs_fastx_uniques.md)

## Examples

``` r
if (FALSE) { # \dontrun{
# Define arguments
R1.file <- file.path(file.path(path.package("Rsearch"), "extdata"),
                     "small_R1.fq")
R2.file <- file.path(file.path(path.package("Rsearch"), "extdata"),
                     "small_R2.fq")

# Run optimizing function
optimize.tbl <- vs_optimize_truncee_rate(fastq_input = R1.file,
                                         reverse = R2.file)

# Display plot
print(attr(optimize.tbl, "plot"))

# Run optimizing function with larger title and axis titles
optimize.tbl <- vs_optimize_truncee_rate(fastq_input = R1.file,
                                         reverse = R2.file,
                                         title_size = 18,
                                         axis_title_size = 14)
print(attr(optimize.tbl, "plot"))

} # }
```
