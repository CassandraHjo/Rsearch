# Plot read length vs. read quality

Generates a scatter plot visualizing the relationship between read
length and read quality. The y-axis can display either the mean quality
score per read or the expected error (EE) rate. Marginal histograms are
included to show the distribution of read lengths and quality metrics.

## Usage

``` r
plot_read_quality(
  fastq_input,
  use_ee_rate = FALSE,
  plot_title = TRUE,
  title_size = 14,
  axis_title_size = 11,
  alpha = 0.5
)
```

## Arguments

- fastq_input:

  (Required). A FASTQ file path or FASTQ object containing reads. See
  *Details*.

- use_ee_rate:

  (Optional). If `TRUE`, the plot will display the expected error rate
  (EE) on the y-axis instead of the mean quality score. Defaults to
  `FALSE`.

- plot_title:

  (Optional). If `TRUE` (default), a title will be displayed in the
  plot. The title will either be "Read length vs Expected error rate
  (EE) of read" or "Read length vs Mean quality score of read",
  depending on `use_ee_rate`. Set to `FALSE` for no title.

- title_size:

  (Optional). Font size (in pt) of the plot title. Defaults to `14`.

- axis_title_size:

  (Optional). Font size (in pt) of the axis titles. Defaults to `11`.

- alpha:

  (Optional). The transparency level of the points in the scatter plot.
  Defaults to `0.5`.

## Value

A ggplot2 object displaying the scatter plot with marginal histograms.

## Details

Each point in the scatter plot represents one read, with read length on
the x-axis and read quality on the y-axis. Read quality is shown either
as the mean Phred quality score of the read (default) or, with
`use_ee_rate = TRUE`, as the expected error (EE) rate. Marginal
histograms show the distribution of read lengths (top) and of the
quality metric (right).

The expected error (EE) of a read is the sum of the error probabilities
of its bases. The error probability of each base is calculated from its
Phred quality score \\Q\\ as \\10^{-Q/10}\\. The EE rate is the EE
divided by the read length, i.e. the mean error probability per base.
This is the same quantity used by the `--fastq_maxee_rate` option in
VSEARCH. A low EE rate indicates high read quality, while a high EE rate
indicates lower confidence in the base calls.

The transparency of the points can be adjusted with `alpha`. The font
sizes of the plot title and axis titles can be adjusted with
`title_size` and `axis_title_size`.

`fastq_input` can be either a file path to a FASTQ file or a FASTQ
object. FASTQ objects are tibbles containing the columns `Header`,
`Sequence`, and `Quality`, see
[`readFastq`](https://rdrr.io/pkg/microseq/man/readFastq.html).

If `fastq_input` contains more than 10 000 reads, a random sample of 10
000 reads is used for the calculations to reduce computation time on
large datasets.

## Examples

``` r
# Define arguments
fastq_input <- system.file("extdata/small_R1.fq", package = "Rsearch")

# Generate and display scatter plot with mean quality score on y-axis
p1 <- plot_read_quality(fastq_input = fastq_input)
print(p1)


# (To separate figures in documentation file)
grid::grid.newpage()

# Generate and display scatter plot with EE-rate on y-axis
p2 <- plot_read_quality(fastq_input = fastq_input,
                        use_ee_rate = TRUE)
print(p2)


# (To separate figures in documentation file)
grid::grid.newpage()

# Generate a plot with larger title and axis titles
p3 <- plot_read_quality(fastq_input = fastq_input,
                        title_size = 20,
                        axis_title_size = 16)
print(p3)

```
