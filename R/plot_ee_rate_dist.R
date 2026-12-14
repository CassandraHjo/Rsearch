#' Plot distribution of expected error (EE) rate of reads
#'
#' @description
#' Generates a histogram visualizing the distribution of the expected error (EE)
#' rate for reads. The EE rate is the mean expected number of errors per base in
#' a read, calculated from Phred quality scores.
#'
#' @param fastq_input (Required). A FASTQ file path or FASTQ object containing
#' reads. See \emph{Details}.
#' @param n_bins (Optional). Number of bins used in the histogram. Defaults to
#' \code{30}, which is the default value in \code{ggplot2::geom_histogram()}.
#' @param plot_title (Optional). The title of the plot. Defaults to
#' \code{"Distribution of the expected error (EE) rate of reads"}. Set to
#' \code{""} for no title.
#' @param title_size (Optional). Font size (in pt) of the plot title.
#' Defaults to \code{14}.
#' @param axis_title_size (Optional). Font size (in pt) of the axis titles
#' (\code{"EE-rate"} and \code{"Number of reads"}). Defaults to \code{11}.
#'
#' @details
#' The expected error (EE) of a read is the sum of the error probabilities of
#' its bases. The error probability of each base is calculated from its Phred
#' quality score \eqn{Q} as \eqn{10^{-Q/10}}. The EE rate is the EE divided by
#' the read length, i.e. the mean error probability per base. This is the same
#' quantity used by the \code{--fastq_maxee_rate} option in \code{VSEARCH}. For
#' example, an EE rate of 0.01 corresponds to one expected error per 100 bases.
#' A low EE rate indicates high read quality, while a high EE rate indicates
#' lower confidence in the base calls.
#'
#' The distribution of EE rates across reads is shown as a histogram made with
#' \code{ggplot2}. The number of bins can be adjusted with \code{n_bins}, and
#' the font sizes of the plot title and axis titles with \code{title_size} and
#' \code{axis_title_size}.
#'
#' \code{fastq_input} can be either a file path to a FASTQ file or a FASTQ
#' object. FASTQ objects are tibbles containing the columns \code{Header},
#' \code{Sequence}, and \code{Quality}, see \code{\link[microseq]{readFastq}}.
#'
#' If \code{fastq_input} contains more than 10 000 reads, a random sample of
#' 10 000 reads is used for the calculations to reduce computation time on
#' large datasets.
#'
#' @return A \code{ggplot2} object displaying the histogram of EE rate
#' distribution.
#'
#' @examples
#' # Define input file path
#' fastq_input <- system.file("extdata/small_R1.fq", package = "Rsearch")
#'
#' # Generate and display histogram
#' ee_plot <- plot_ee_rate_dist(fastq_input = fastq_input)
#' print(ee_plot)
#'
#' # Generate a histogram with larger title and axis titles
#' ee_plot_large_text <- plot_ee_rate_dist(fastq_input = fastq_input,
#'                                         title_size = 20,
#'                                         axis_title_size = 16)
#' print(ee_plot_large_text)
#'
#' @export
#'
plot_ee_rate_dist <- function(fastq_input,
                              n_bins = 30,
                              plot_title = "Distribution of the expected error (EE) rate of reads",
                              title_size = 14,
                              axis_title_size = 11) {

  # Validate font sizes
  if (!is.numeric(title_size) || length(title_size) != 1 ||
      is.na(title_size) || title_size <= 0) {
    stop("'title_size' must be a single positive number.")
  }
  if (!is.numeric(axis_title_size) || length(axis_title_size) != 1 ||
      is.na(axis_title_size) || axis_title_size <= 0) {
    stop("'axis_title_size' must be a single positive number.")
  }

  # Handle input: file or tibble
  if (!is.character(fastq_input)){
    # Ensure required columns exist
    required_cols <- c("Header", "Sequence", "Quality")
    if (!all(required_cols %in% colnames(fastq_input))) {
      stop("FASTQ object must contain columns: Header, Sequence, Quality")
    }
    fastq.tbl <- fastq_input
  } else {
    fastq.tbl <- microseq::readFastq(fastq_input)
  }

  # If it is more than 10 000 reads, take a random sample of 10 000 reads
  if (nrow(fastq.tbl) > 10000) {
    sample_indices <- sample(seq_len(nrow(fastq.tbl)), 10000)
    fastq.tbl <- fastq.tbl[sample_indices, ]
  }

  # Convert quality symbols to numeric scores
  fastq.tbl$Q_scores <- lapply(fastq.tbl$Quality,
                               function(Q.seq) {Q.seq |>
                                   charToRaw() |>
                                   strtoi(16L) - 33
                               })

  # Calculate expected error (EE) rate for each read
  fastq.tbl$EE_rate <- sapply(fastq.tbl$Q_scores,
                              function(Q) {
                                mean(10^(-Q/10))})

  # Define color palette
  pal <- RColorBrewer::brewer.pal(4, "YlGnBu")

  # Create histogram
  ee_plot <- ggplot2::ggplot(fastq.tbl,
                             ggplot2::aes(x = EE_rate)) +
    ggplot2::geom_histogram(bins = n_bins,
                            fill = pal[3],
                            color = pal[4],
                            boundary = 0) +
    ggplot2::labs(title = plot_title,
                  x = "EE-rate",
                  y = "Number of reads") +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      text = ggplot2::element_text(face = "bold"),
      plot.title = ggplot2::element_text(size = title_size),
      axis.title = ggplot2::element_text(size = axis_title_size)
    )

  return(ee_plot)
}
