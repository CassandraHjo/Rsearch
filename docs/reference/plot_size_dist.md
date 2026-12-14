# Plot distribution of size values

Generates a plot representing the distribution of size values from a
FASTA or FASTQ file/object.

## Usage

``` r
plot_size_dist(
  fastx_input,
  input_format = NULL,
  cutoff = NULL,
  y_breaks = NULL,
  plot_title = "Size distribution",
  title_size = 14,
  axis_title_size = 11,
  log_scale_y = TRUE,
  n_bins = 30
)
```

## Arguments

- fastx_input:

  (Required). A FASTA/FASTQ file path or FASTA/FASTQ object containing
  reads with size values embedded in the `Header` column. See *Details*.

- input_format:

  (Optional). The format of the input file. Must be `"fasta"` or
  `"fastq"` if `fastx_input` is a file path. Defaults to `NULL`.

- cutoff:

  (Optional). A numeric value specifying a size threshold. Reads with
  size greater than this value will be grouped into a single category
  labeled `"> cutoff"` in the plot. Defaults to `NULL` (no cutoff
  applied).

- y_breaks:

  (Optional). A numeric vector specifying the breakpoints for the y-axis
  if log10 scaling is applied (`log_scale_y = TRUE`). Defaults to
  `NULL`.

- plot_title:

  (Optional). The title of the plot. Defaults to `"Size distribution"`.
  Set to `""` for no title.

- title_size:

  (Optional). Font size (in pt) of the plot title. Defaults to `14`.

- axis_title_size:

  (Optional). Font size (in pt) of the axis titles (`"Size"` and
  `"Number of reads"`). Defaults to `11`.

- log_scale_y:

  (Optional). If `TRUE` (default), applies a log10 scale to the y-axis.
  If `FALSE`, the y-axis remains linear.

- n_bins:

  (Optional). Number of bins used in the histogram if `cutoff` is
  unspecified. Defaults to `30`, which is the default value in
  [`ggplot2::geom_histogram()`](https://ggplot2.tidyverse.org/reference/geom_histogram.html).

## Value

A ggplot2 object displaying a plot of size distribution.

## Details

The size value of a read is the number of identical reads it represents,
typically after dereplication. Size values are read from the `Header`
column, which must contain size annotations formatted as `;size=<int>`.

Without a `cutoff`, the size values are shown as a histogram, and the
number of bins can be adjusted with `n_bins`. With a `cutoff`, the plot
is a bar chart with one bar per size value up to the cutoff, and all
reads with a larger size are grouped into a single bar labeled
`"> cutoff"`. In this case, `n_bins` is ignored.

By default, the y-axis is log10-transformed, since the number of reads
often varies by several orders of magnitude across size values. Set
`log_scale_y = FALSE` for a linear y-axis. On a log10 scale, custom
breakpoints can be set with `y_breaks`; if `y_breaks` is `NULL`,
`ggplot2` chooses suitable breaks automatically. The font sizes of the
plot title and axis titles can be adjusted with `title_size` and
`axis_title_size`.

`fastx_input` can be either a file path to a FASTA/FASTQ file or a
FASTA/FASTQ object. FASTA objects are tibbles containing the columns
`Header` and `Sequence`, see
[`readFasta`](https://rdrr.io/pkg/microseq/man/readFasta.html). FASTQ
objects are tibbles containing the columns `Header`, `Sequence`, and
`Quality`, see
[`readFastq`](https://rdrr.io/pkg/microseq/man/readFastq.html). When
`fastx_input` is a file path, `input_format` must be set to `"fasta"` or
`"fastq"`.

## Examples

``` r
# Define input file
fastx_input <- system.file("extdata/small_derep_R1.fa", package = "Rsearch")

# Generate and display plot without cutoff
size_plot <- plot_size_dist(fastx_input = fastx_input,
                            input_format = "fasta")
print(size_plot)
#> Warning: log-10 transformation introduced infinite values.


# Generate and display plot with a cutoff at size 100
size_plot <- plot_size_dist(fastx_input = fastx_input,
                            input_format = "fasta",
                            cutoff = 100)
print(size_plot)


# Generate and display plot with custom y-axis breaks
size_plot <- plot_size_dist(fastx_input = fastx_input,
                            input_format = "fasta",
                            y_breaks = c(1, 50, 500, 5000))
print(size_plot)
#> Warning: log-10 transformation introduced infinite values.


# Generate and display plot with linear y-axis
size_plot <- plot_size_dist(fastx_input = fastx_input,
                            input_format = "fasta",
                            log_scale_y = FALSE)
print(size_plot)


# Generate and display plot with larger title and axis titles
size_plot <- plot_size_dist(fastx_input = fastx_input,
                            input_format = "fasta",
                            title_size = 20,
                            axis_title_size = 16)
print(size_plot)
#> Warning: log-10 transformation introduced infinite values.

```
