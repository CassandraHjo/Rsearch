# Plot quality scores per position for FASTQ reads

Generates a plot displaying the quality scores for each position in
FASTQ reads.

## Usage

``` r
plot_base_quality(
  fastq_input,
  reverse = NULL,
  quantile_lower = 0.25,
  quantile_upper = 0.75,
  plot_title = "Per-position quality scores: median and mean",
  title_size = 14,
  axis_title_size = 11,
  show_median = TRUE,
  show_mean = TRUE,
  show_overlap_box = FALSE,
  tmpdir = NULL
)
```

## Arguments

- fastq_input:

  (Required). A FASTQ file path or FASTQ object containing (forward)
  reads. See *Details*.

- reverse:

  (Optional). An optional FASTQ file path or FASTQ tibble containing
  reverse reads. Defaults to `NULL`. See *Details*.

- quantile_lower:

  (Optional). The lower quantile threshold for the error bars in the
  plot. Defaults to `0.25`.

- quantile_upper:

  (Optional). The upper quantile threshold for the error bars in the
  plot. Defaults to `0.75`.

- plot_title:

  (Optional). The title of the plot. Defaults to
  `"Per-position quality scores: median and mean"`. Set to `""` for no
  title.

- title_size:

  (Optional). Font size (in pt) of the main plot title. Defaults to
  `14`.

- axis_title_size:

  (Optional). Font size (in pt) of the axis titles (`"Base position"`
  and `"Quality score"`). Defaults to `11`.

- show_median:

  (Optional). If `TRUE` (default), a line representing the median
  quality scores is added to the plot.

- show_mean:

  (Optional). If `TRUE` (default), a line representing the mean quality
  scores is added to the plot.

- show_overlap_box:

  (Optional). If `TRUE`, a shaded box is drawn to indicate the mean
  overlap length that would result from merging all reads in their
  current state. This visualization is only applicable when `reverse` is
  specified. Defaults to `FALSE`.

- tmpdir:

  (Optional). Path to the directory where temporary files should be
  written when tables are used as input or output. Defaults to `NULL`,
  which resolves to the session-specific temporary directory
  ([`tempdir()`](https://rdrr.io/r/base/tempfile.html)).

## Value

A `ggplot2` object.

## Details

For each base position, the mean and median quality scores across all
reads are plotted as lines. The vertical bars show the spread of quality
scores at each position, by default the interquartile range (25% to
75%). Other quantile ranges can be set with `quantile_lower` and
`quantile_upper`.

If `reverse` is provided, the reverse reads are plotted in a separate
panel next to the forward reads. Note that the x-axis in this panel is
reversed. With `show_overlap_box = TRUE`, a shaded box marks the mean
overlap length expected if the read pairs were merged in their current
state.

The median and mean lines can be hidden with `show_median = FALSE` or
`show_mean = FALSE`. The font sizes of the plot title and axis titles
can be adjusted with `title_size` and `axis_title_size`. When `reverse`
is provided, `title_size` applies to the common title above both panels,
while the panel titles (`"R1 reads"` and `"R2 reads"`) keep their
default size.

`fastq_input` and `reverse` can be either file paths to FASTQ files or
FASTQ objects. FASTQ objects are tibbles containing the columns
`Header`, `Sequence`, and `Quality`, see
[`readFastq`](https://rdrr.io/pkg/microseq/man/readFastq.html).

If `fastq_input` contains more than 10 000 reads, a random sample of 10
000 reads is used for the calculations to reduce computation time on
large datasets. When `reverse` is provided, the same reads are sampled
from both files so that read pairs are kept together.

## Examples

``` r
# Define inputs
fastq_input <- system.file("extdata/small_R1.fq", package = "Rsearch")
reverse <- system.file("extdata/small_R2.fq", package = "Rsearch")

# Generate and display quality plot with both median and mean lines
qual_plots <- plot_base_quality(fastq_input = fastq_input,
                                reverse = reverse)
print(qual_plots)


# Generate and display quality plot without the plot title
qual_plots_wo_title <- plot_base_quality(fastq_input = fastq_input,
                                         reverse = reverse,
                                         plot_title = "")
print(qual_plots_wo_title)


# Generate a plot showing only the median quality line
qual_plots_median_only <- plot_base_quality(fastq_input = fastq_input,
                                            reverse = reverse,
                                            show_mean = FALSE)
print(qual_plots_median_only)


# Generate a plot showing only the mean quality line
qual_plots_mean_only <- plot_base_quality(fastq_input = fastq_input,
                                          reverse = reverse,
                                          show_median = FALSE)
print(qual_plots_mean_only)


# Generate a plot with larger title and axis titles
qual_plots_large_text <- plot_base_quality(fastq_input = fastq_input,
                                           reverse = reverse,
                                           title_size = 20,
                                           axis_title_size = 16)
print(qual_plots_large_text)

```
