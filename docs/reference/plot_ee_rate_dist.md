# Plot distribution of expected error (EE) rate of reads

Generates a histogram visualizing the distribution of the expected error
(EE) rate for reads. The EE rate is the mean expected number of errors
per base in a read, calculated from Phred quality scores.

## Usage

``` r
plot_ee_rate_dist(
  fastq_input,
  n_bins = 30,
  plot_title = "Distribution of the expected error (EE) rate of reads",
  title_size = 14,
  axis_title_size = 11
)
```

## Arguments

- fastq_input:

  (Required). A FASTQ file path or FASTQ object containing reads. See
  *Details*.

- n_bins:

  (Optional). Number of bins used in the histogram. Defaults to `30`,
  which is the default value in
  [`ggplot2::geom_histogram()`](https://ggplot2.tidyverse.org/reference/geom_histogram.html).

- plot_title:

  (Optional). The title of the plot. Defaults to
  `"Distribution of the expected error (EE) rate of reads"`. Set to `""`
  for no title.

- title_size:

  (Optional). Font size (in pt) of the plot title. Defaults to `14`.

- axis_title_size:

  (Optional). Font size (in pt) of the axis titles (`"EE-rate"` and
  `"Number of reads"`). Defaults to `11`.

## Value

A `ggplot2` object displaying the histogram of EE rate distribution.

## Details

The expected error (EE) of a read is the sum of the error probabilities
of its bases. The error probability of each base is calculated from its
Phred quality score \\Q\\ as \\10^{-Q/10}\\. The EE rate is the EE
divided by the read length, i.e. the mean error probability per base.
This is the same quantity used by the `--fastq_maxee_rate` option in
`VSEARCH`. For example, an EE rate of 0.01 corresponds to one expected
error per 100 bases. A low EE rate indicates high read quality, while a
high EE rate indicates lower confidence in the base calls.

The distribution of EE rates across reads is shown as a histogram made
with `ggplot2`. The number of bins can be adjusted with `n_bins`, and
the font sizes of the plot title and axis titles with `title_size` and
`axis_title_size`.

`fastq_input` can be either a file path to a FASTQ file or a FASTQ
object. FASTQ objects are tibbles containing the columns `Header`,
`Sequence`, and `Quality`, see
[`readFastq`](https://rdrr.io/pkg/microseq/man/readFastq.html).

If `fastq_input` contains more than 10 000 reads, a random sample of 10
000 reads is used for the calculations to reduce computation time on
large datasets.

## Examples

``` r
# Define input file path
fastq_input <- system.file("extdata/small_R1.fq", package = "Rsearch")

# Generate and display histogram
ee_plot <- plot_ee_rate_dist(fastq_input = fastq_input)
print(ee_plot)


# Generate a histogram with larger title and axis titles
ee_plot_large_text <- plot_ee_rate_dist(fastq_input = fastq_input,
                                        title_size = 20,
                                        axis_title_size = 16)
print(ee_plot_large_text)

```
