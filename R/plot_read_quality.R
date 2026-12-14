#' Plot read length vs. read quality
#'
#' @description
#' Generates a scatter plot visualizing the relationship between read length and
#' read quality. The y-axis can display either the mean quality score per read
#' or the expected error (EE) rate. Marginal histograms are included to show the
#' distribution of read lengths and quality metrics.
#'
#' @param fastq_input (Required). A FASTQ file path or FASTQ object containing
#' reads. See \emph{Details}.
#' @param use_ee_rate (Optional). If \code{TRUE}, the plot will display the
#' expected error rate (EE) on the y-axis instead of the mean quality score.
#' Defaults to \code{FALSE}.
#' @param plot_title (Optional). If \code{TRUE} (default), a title will be
#' displayed in the plot. The title will either be "Read length vs Expected
#' error rate (EE) of read" or "Read length vs Mean quality score of read",
#' depending on \code{use_ee_rate}. Set to \code{FALSE} for no title.
#' @param title_size (Optional). Font size (in pt) of the plot title.
#' Defaults to \code{14}.
#' @param axis_title_size (Optional). Font size (in pt) of the axis titles.
#' Defaults to \code{11}.
#' @param alpha (Optional). The transparency level of the points in the scatter
#' plot. Defaults to \code{0.5}.
#'
#' @details
#' Each point in the scatter plot represents one read, with read length on the
#' x-axis and read quality on the y-axis. Read quality is shown either as the
#' mean Phred quality score of the read (default) or, with
#' \code{use_ee_rate = TRUE}, as the expected error (EE) rate. Marginal
#' histograms show the distribution of read lengths (top) and of the quality
#' metric (right).
#'
#' The expected error (EE) of a read is the sum of the error probabilities of
#' its bases. The error probability of each base is calculated from its Phred
#' quality score \eqn{Q} as \eqn{10^{-Q/10}}. The EE rate is the EE divided by
#' the read length, i.e. the mean error probability per base. This is the same
#' quantity used by the \code{--fastq_maxee_rate} option in VSEARCH. A low EE
#' rate indicates high read quality, while a high EE rate indicates lower
#' confidence in the base calls.
#'
#' The transparency of the points can be adjusted with \code{alpha}. The font
#' sizes of the plot title and axis titles can be adjusted with
#' \code{title_size} and \code{axis_title_size}.
#'
#' \code{fastq_input} can be either a file path to a FASTQ file or a FASTQ
#' object. FASTQ objects are tibbles containing the columns \code{Header},
#' \code{Sequence}, and \code{Quality}, see \code{\link[microseq]{readFastq}}.
#'
#' If \code{fastq_input} contains more than 10 000 reads, a random sample of
#' 10 000 reads is used for the calculations to reduce computation time on
#' large datasets.
#'
#' @return A ggplot2 object displaying the scatter plot with marginal histograms.
#'
#' @examples
#' # Define arguments
#' fastq_input <- system.file("extdata/small_R1.fq", package = "Rsearch")
#'
#' # Generate and display scatter plot with mean quality score on y-axis
#' p1 <- plot_read_quality(fastq_input = fastq_input)
#' print(p1)
#'
#' # (To separate figures in documentation file)
#' grid::grid.newpage()
#'
#' # Generate and display scatter plot with EE-rate on y-axis
#' p2 <- plot_read_quality(fastq_input = fastq_input,
#'                         use_ee_rate = TRUE)
#' print(p2)
#'
#' # (To separate figures in documentation file)
#' grid::grid.newpage()
#'
#' # Generate a plot with larger title and axis titles
#' p3 <- plot_read_quality(fastq_input = fastq_input,
#'                         title_size = 20,
#'                         axis_title_size = 16)
#' print(p3)
#'
#' @export
#'
plot_read_quality <- function(fastq_input,
                              use_ee_rate = FALSE,
                              plot_title = TRUE,
                              title_size = 14,
                              axis_title_size = 11,
                              alpha = 0.5) {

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

  # Calculate mean quality score for each read
  fastq.tbl$Mean_Q_score <- sapply(fastq.tbl$Q_scores, mean)

  # Calculate expected error (EE) rate for each read
  fastq.tbl$EE_rate <- sapply(fastq.tbl$Q_scores,
                              function(Q) {
                                mean(10^(-Q/10))})

  # Add read length column
  fastq.tbl <- fastq.tbl |>
    dplyr::mutate(Length = nchar(Sequence))

  # Define color palette
  pal <- RColorBrewer::brewer.pal(5, "YlGnBu")

  # Choose y-axis variable based on user selection
  y_var <- ifelse(use_ee_rate, "EE_rate", "Mean_Q_score")
  y_label <- ifelse(use_ee_rate,
                    "Expected error rate (EE) of read",
                    "Mean quality score of read")

  # Define plot title
  if (plot_title) {
    title <- paste("Read length vs", y_label)
  } else {
    title <- ""
  }

  # Plot scatter plot
  p1 <- ggplot2::ggplot(fastq.tbl,
                        ggplot2::aes(x = Length, y = .data[[y_var]])) +
    ggplot2::geom_point(alpha = alpha, color = pal[2]) +
    ggplot2::labs(title = title,
                  x = "Read length (bases)",
                  y = y_label) +
    ggplot2::theme_minimal() +
    ggplot2::theme(text = ggplot2::element_text(face = "bold",
                                                size = title_size),
                   axis.title = ggplot2::element_text(size = axis_title_size))

  # Add marginal histograms
  plot_with_marginal_plots <- ggExtra::ggMarginal(p1,
                                                  type = "histogram",
                                                  fill = pal[3],
                                                  col = pal[4])

  return(plot_with_marginal_plots)
}
