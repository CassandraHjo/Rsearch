#' Plot quality scores per position for FASTQ reads
#'
#' @description
#' Generates a plot displaying the quality scores for each position in FASTQ
#' reads.
#'
#' @param fastq_input (Required). A FASTQ file path or FASTQ object containing
#' (forward) reads. See \emph{Details}.
#' @param reverse (Optional). An optional FASTQ file path or FASTQ tibble
#' containing reverse reads. Defaults to \code{NULL}. See \emph{Details}.
#' @param quantile_lower (Optional). The lower quantile threshold for the error
#' bars in the plot. Defaults to \code{0.25}.
#' @param quantile_upper (Optional). The upper quantile threshold for the error
#' bars in the plot. Defaults to \code{0.75}.
#' @param plot_title (Optional). The title of the plot. Defaults to
#' \code{"Per-position quality scores: median and mean"}. Set to \code{""} for
#' no title.
#' @param title_size (Optional). Font size (in pt) of the main plot title.
#' Defaults to \code{14}.
#' @param axis_title_size (Optional). Font size (in pt) of the axis titles
#' (\code{"Base position"} and \code{"Quality score"}). Defaults to \code{11}.
#' @param show_median (Optional). If \code{TRUE} (default), a line representing
#' the median quality scores is added to the plot.
#' @param show_mean (Optional). If \code{TRUE} (default), a line representing
#' the mean quality scores is added to the plot.
#' @param show_overlap_box (Optional). If \code{TRUE}, a shaded box is drawn to
#' indicate the mean overlap length that would result from merging all reads in
#' their current state. This visualization is only applicable when
#' \code{reverse} is specified. Defaults to \code{FALSE}.
#' @param tmpdir (Optional). Path to the directory where temporary files should
#' be written when tables are used as input or output. Defaults to
#' \code{NULL}, which resolves to the session-specific temporary directory
#' (\code{tempdir()}).
#'
#' @details
#' For each base position, the mean and median quality scores across all reads
#' are plotted as lines. The vertical bars show the spread of quality scores at
#' each position, by default the interquartile range (25\% to 75\%). Other
#' quantile ranges can be set with \code{quantile_lower} and
#' \code{quantile_upper}.
#'
#' If \code{reverse} is provided, the reverse reads are plotted in a separate
#' panel next to the forward reads. Note that the x-axis in this panel is
#' reversed. With \code{show_overlap_box = TRUE}, a shaded box marks the mean
#' overlap length expected if the read pairs were merged in their current
#' state.
#'
#' The median and mean lines can be hidden with \code{show_median = FALSE} or
#' \code{show_mean = FALSE}. The font sizes of the plot title and axis titles
#' can be adjusted with \code{title_size} and \code{axis_title_size}. When
#' \code{reverse} is provided, \code{title_size} applies to the common title
#' above both panels, while the panel titles (\code{"R1 reads"} and
#' \code{"R2 reads"}) keep their default size.
#'
#' \code{fastq_input} and \code{reverse} can be either file paths to FASTQ
#' files or FASTQ objects. FASTQ objects are tibbles containing the columns
#' \code{Header}, \code{Sequence}, and \code{Quality}, see
#' \code{\link[microseq]{readFastq}}.
#'
#' If \code{fastq_input} contains more than 10 000 reads, a random sample of
#' 10 000 reads is used for the calculations to reduce computation time on
#' large datasets. When \code{reverse} is provided, the same reads are sampled
#' from both files so that read pairs are kept together.
#' @return A \code{ggplot2} object.
#'
#' @examples
#' # Define inputs
#' fastq_input <- system.file("extdata/small_R1.fq", package = "Rsearch")
#' reverse <- system.file("extdata/small_R2.fq", package = "Rsearch")
#'
#' # Generate and display quality plot with both median and mean lines
#' qual_plots <- plot_base_quality(fastq_input = fastq_input,
#'                                 reverse = reverse)
#' print(qual_plots)
#'
#' # Generate and display quality plot without the plot title
#' qual_plots_wo_title <- plot_base_quality(fastq_input = fastq_input,
#'                                          reverse = reverse,
#'                                          plot_title = "")
#' print(qual_plots_wo_title)
#'
#' # Generate a plot showing only the median quality line
#' qual_plots_median_only <- plot_base_quality(fastq_input = fastq_input,
#'                                             reverse = reverse,
#'                                             show_mean = FALSE)
#' print(qual_plots_median_only)
#'
#' # Generate a plot showing only the mean quality line
#' qual_plots_mean_only <- plot_base_quality(fastq_input = fastq_input,
#'                                           reverse = reverse,
#'                                           show_median = FALSE)
#' print(qual_plots_mean_only)
#'
#' # Generate a plot with larger title and axis titles
#' qual_plots_large_text <- plot_base_quality(fastq_input = fastq_input,
#'                                            reverse = reverse,
#'                                            title_size = 20,
#'                                            axis_title_size = 16)
#' print(qual_plots_large_text)
#'
#' @export
#'
#' @importFrom stats quantile median
#'
plot_base_quality <- function(fastq_input,
                              reverse = NULL,
                              quantile_lower = 0.25,
                              quantile_upper = 0.75,
                              plot_title = "Per-position quality scores: median and mean",
                              title_size = 14,
                              axis_title_size = 11,
                              show_median = TRUE,
                              show_mean = TRUE,
                              show_overlap_box = FALSE,
                              tmpdir = NULL) {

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

  # Handle reverse: file or tibble
  if (!is.null(reverse)){
    if (!is.character(reverse)){
      # Ensure required columns exist
      required_cols_rev <- c("Header", "Sequence", "Quality")
      if (!all(required_cols_rev %in% colnames(reverse))) {
        stop("Reverse FASTQ object must contain columns: Header, Sequence, Quality")
      }
      reverse.tbl <- reverse
    } else {
      reverse.tbl <- microseq::readFastq(reverse)
    }
  }

  # If it is more than 10 000 reads, take a random sample of 10 000 reads
  if (nrow(fastq.tbl) > 10000) {
    sample_indices <- sample(seq_len(nrow(fastq.tbl)), 10000)
    fastq.tbl <- fastq.tbl[sample_indices, ]
    if (!is.null(reverse)) {
      reverse.tbl <- reverse.tbl[sample_indices, ]
    }
  }

  # Validate quantile range
  if (quantile_lower < 0 | quantile_lower > 1 |
      quantile_upper < 0 | quantile_upper > 1) {
    stop("Invalid values for quantile range. Choose values between 0 and 1.")
  }

  if (quantile_lower >= quantile_upper) {
    stop("Invalid quantile range: 'quantile_lower' must be smaller than 'quantile_upper'.")
  }

  # Set temporary directory if not provided
  if (is.null(tmpdir)) tmpdir <- tempdir()

  # Calculate overlap box
  if (show_overlap_box && !is.null(reverse)) {
    merging_length.tbl <- vs_merging_lengths(fastq.tbl,
                                             reverse.tbl,
                                             tmpdir = tmpdir)

    mean_overlap_length <- round(mean(merging_length.tbl$length_overlap,
                                      na.rm = TRUE)
    )
  }

  # Quality scores

  # Convert quality symbols to numeric scores
  fastq.tbl$Q_scores <- lapply(fastq.tbl$Quality,
                               function(Q.seq) {Q.seq |>
                                   charToRaw() |>
                                   strtoi(16L) - 33
                               })
  max.quality <- max(sapply(fastq.tbl$Q_scores, max))
  min.quality <- min(sapply(fastq.tbl$Q_scores, min))

  if (!is.null(reverse)){

    # Convert quality symbols to numeric scores
    reverse.tbl$Q_scores <- lapply(reverse.tbl$Quality,
                                   function(Q.seq) {Q.seq |>
                                       charToRaw() |>
                                       strtoi(16L) - 33
                                   })
    max.quality <- max(max.quality, max(sapply(reverse.tbl$Q_scores, max)))
    min.quality <- min(min.quality, min(sapply(reverse.tbl$Q_scores, min)))
  }

  # y-axis limits
  y_limits <- c(min.quality, max.quality)
  y_limits <- c(floor(y_limits[1]) - 1, ceiling(y_limits[2]) + 1)

  # Common text theme (font sizes for title and axis titles)
  text_theme <- ggplot2::theme(
    text = ggplot2::element_text(face = "bold"),
    plot.title = ggplot2::element_text(size = title_size),
    axis.title = ggplot2::element_text(size = axis_title_size)
  )

  # Make fastq.tbl plot

  # Find max length among all reads
  max_length <- max(sapply(fastq.tbl$Q_scores, length))

  # Pad shorter reads with NAs
  fastq.tbl$Q_scores <- lapply(fastq.tbl$Q_scores,
                               function(q) {
                                 c(q, rep(NA, max_length - length(q)))
                               })
  # Make quality score matrix
  fastq_qual_matrix <- do.call(rbind, fastq.tbl$Q_scores)

  # Calculate statistics
  median_quality_R1 <- apply(fastq_qual_matrix, 2, median, na.rm = TRUE)
  mean_quality_R1 <- apply(fastq_qual_matrix, 2, mean, na.rm = TRUE)
  quantiles_quality_R1 <- apply(fastq_qual_matrix,
                                2,
                                quantile,
                                probs = c(quantile_lower, quantile_upper),
                                na.rm = TRUE)

  # Make plotting data frame
  df_R1 <- data.frame(
    Position = 1:ncol(fastq_qual_matrix),
    MedianQuality = median_quality_R1,
    MeanQuality = mean_quality_R1,
    Lower = quantiles_quality_R1[1, ],
    Upper = quantiles_quality_R1[2, ])

  # Define color palette
  pal <- RColorBrewer::brewer.pal(4, "YlGnBu")

  # Plot error bars and labels
  R1.plot <- ggplot2::ggplot(df_R1, ggplot2::aes(x = Position))
  if (show_overlap_box && !is.null(reverse)) {
    # Calculate the mean read length
    mean_read_length <- mean(nchar(fastq.tbl$Sequence), na.rm = TRUE)
    # Build plot
    R1.plot <- R1.plot +
      ggplot2::annotate("rect",
                        xmin = mean_read_length - mean_overlap_length,
                        xmax = mean_read_length,
                        ymin = -Inf,
                        ymax = Inf,
                        alpha = 0.15,
                        fill = "blue",
                        na.rm = TRUE)
  }
  R1.plot <- R1.plot +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = Lower, ymax = Upper),
                           width = 0.2, color = pal[2]) +
    ggplot2::labs(title = plot_title,
                  x = "Base position",
                  y = "Quality score",
                  color = "Statistic") +
    ggplot2::theme_minimal() +
    text_theme

  # Create empty vector for storing color mapping
  color_mapping <- c()

  # Plot median line if specified
  if (show_median) {
    R1.plot <- R1.plot + ggplot2::geom_line(ggplot2::aes(y = MedianQuality, color = "Median"))
    color_mapping["Median"] <- pal[4]
  }

  # Plot mean line if specified
  if (show_mean) {
    R1.plot <- R1.plot + ggplot2::geom_line(ggplot2::aes(y = MeanQuality, color = "Mean"))
    color_mapping["Mean"] <- pal[3]
  }

  # Add correct colors
  if (length(color_mapping) > 0) {
    R1.plot <- R1.plot + ggplot2::scale_color_manual(values = color_mapping)
  }

  # Add limits to y-axis
  R1.plot <- R1.plot + ggplot2::ylim(y_limits)

  # Make reverse.tbl plot
  if (!is.null(reverse)){

    # Find max length among all reads
    max_length <- max(sapply(reverse.tbl$Q_scores, length))

    # Pad shorter reads with NAs
    reverse.tbl$Q_scores <- lapply(reverse.tbl$Q_scores,
                                   function(q) {
                                     c(q, rep(NA, max_length - length(q)))
                                   })

    # Make quality score matrix
    reverse_qual_matrix <- do.call(rbind, reverse.tbl$Q_scores)

    # Calculate statistics
    median_quality_R2 <- apply(reverse_qual_matrix, 2, median, na.rm = TRUE)
    mean_quality_R2 <- apply(reverse_qual_matrix, 2, mean, na.rm = TRUE)
    quantiles_quality_R2 <- apply(reverse_qual_matrix,
                                  2,
                                  quantile,
                                  probs = c(quantile_lower, quantile_upper),
                                  na.rm = TRUE)

    # Make plotting data frame
    df_R2 <- data.frame(
      Position = 1:ncol(reverse_qual_matrix),
      MedianQuality = median_quality_R2,
      MeanQuality = mean_quality_R2,
      Lower = quantiles_quality_R2[1, ],
      Upper = quantiles_quality_R2[2, ])

    # Plot error bars and labels
    R2.plot <- ggplot2::ggplot(df_R2, ggplot2::aes(x = Position))
    if (show_overlap_box) {
      # Calculate the mean read length
      mean_read_length <- mean(nchar(reverse.tbl$Sequence), na.rm = TRUE)
      # Build plot
      R2.plot <- R2.plot +
        ggplot2::annotate("rect",
                          xmin = mean_read_length - mean_overlap_length,
                          xmax = mean_read_length,
                          ymin = -Inf,
                          ymax = Inf,
                          alpha = 0.15,
                          fill = "blue",
                          na.rm = TRUE)
    }
    R2.plot <- R2.plot +
      ggplot2::geom_errorbar(ggplot2::aes(ymin = Lower, ymax = Upper),
                             width = 0.2, color = pal[2]) +
      ggplot2::scale_x_reverse() +
      ggplot2::labs(title = "R2 reads",
                    x = "Base position",
                    y = "Quality score",
                    color = "Statistic") +
      ggplot2::theme_minimal() +
      text_theme

    # Create empty vector for storing color mapping
    color_mapping <- c()

    # Plot median line if specified
    if (show_median) {
      R2.plot <- R2.plot + ggplot2::geom_line(ggplot2::aes(y = MedianQuality, color = "Median"))
      color_mapping["Median"] <- pal[4]
    }

    # Plot mean line if specified
    if (show_mean) {
      R2.plot <- R2.plot + ggplot2::geom_line(ggplot2::aes(y = MeanQuality, color = "Mean"))
      color_mapping["Mean"] <- pal[3]
    }

    # Add correct colors
    if (length(color_mapping) > 0) {
      R2.plot <- R2.plot + ggplot2::scale_color_manual(values = color_mapping)
    }

    # Add limits to y-axis
    R2.plot <- R2.plot + ggplot2::ylim(y_limits)

    # Add new title to R1 plot
    R1.plot <- R1.plot +
      ggplot2::ggtitle("R1 reads")

    # Panel titles ("R1 reads"/"R2 reads") keep the default ggplot2 size;
    # title_size is used for the common title instead
    panel_title_theme <- ggplot2::theme(
      plot.title = ggplot2::element_text(size = ggplot2::rel(1.2))
    )
    R1.plot <- R1.plot + panel_title_theme
    R2.plot <- R2.plot + panel_title_theme

    # Extract legend from R1 plot for grid plotting
    legend <- cowplot::get_legend(R1.plot)

    # Remove legends from R1 and R2 plot
    R1.plot <- R1.plot + ggplot2::theme(legend.position = "none")
    R2.plot <- R2.plot + ggplot2::theme(legend.position = "none",
                                        axis.title.y = ggplot2::element_blank())

    # Create common title
    common_title <- cowplot::ggdraw() +
      cowplot::draw_label(plot_title,
                          size = title_size,
                          x = 0.01,
                          hjust = 0,
                          fontface = "bold")

    # Combine the two plots
    combined_plot <- cowplot::plot_grid(R1.plot, R2.plot, ncol = 2)

    # Combine plots and title
    plot_with_title <- cowplot::plot_grid(common_title,
                                          combined_plot,
                                          ncol = 1,
                                          rel_heights = c(0.1, 1))

    # Combine plot with legend
    final_plot <- cowplot::plot_grid(plot_with_title,
                                     legend,
                                     rel_widths = c(1, 0.15))

    return(final_plot)
  }
  return(R1.plot)
}
