#' Plot distribution of size values
#'
#' @description
#' Generates a plot representing the distribution of size values from a FASTA or
#' FASTQ file/object.
#'
#' @param fastx_input (Required). A FASTA/FASTQ file path or FASTA/FASTQ object
#' containing reads with size values embedded in the \code{Header} column. See
#' \emph{Details}.
#' @param input_format (Optional). The format of the input file. Must be
#' \code{"fasta"} or \code{"fastq"} if \code{fastx_input} is a file path.
#' Defaults to \code{NULL}.
#' @param cutoff (Optional). A numeric value specifying a size threshold. Reads
#' with size greater than this value will be grouped into a single category
#' labeled \code{"> cutoff"} in the plot. Defaults to \code{NULL} (no cutoff
#' applied).
#' @param y_breaks (Optional). A numeric vector specifying the breakpoints for
#' the y-axis if log10 scaling is applied (\code{log_scale_y = TRUE}). Defaults
#' to \code{NULL}.
#' @param plot_title (Optional). The title of the plot. Defaults to
#' \code{"Size distribution"}. Set to \code{""} for no title.
#' @param title_size (Optional). Font size (in pt) of the plot title.
#' Defaults to \code{14}.
#' @param axis_title_size (Optional). Font size (in pt) of the axis titles
#' (\code{"Size"} and \code{"Number of reads"}). Defaults to \code{11}.
#' @param log_scale_y (Optional). If \code{TRUE} (default), applies a log10
#' scale to the y-axis. If \code{FALSE}, the y-axis remains linear.
#' @param n_bins (Optional). Number of bins used in the histogram if
#' \code{cutoff} is unspecified. Defaults to \code{30}, which is the default
#' value in \code{ggplot2::geom_histogram()}.
#'
#' @details
#' The size value of a read is the number of identical reads it represents,
#' typically after dereplication. Size values are read from the \code{Header}
#' column, which must contain size annotations formatted as
#' \code{;size=<int>}.
#'
#' Without a \code{cutoff}, the size values are shown as a histogram, and the
#' number of bins can be adjusted with \code{n_bins}. With a \code{cutoff}, the
#' plot is a bar chart with one bar per size value up to the cutoff, and all
#' reads with a larger size are grouped into a single bar labeled
#' \code{"> cutoff"}. In this case, \code{n_bins} is ignored.
#'
#' By default, the y-axis is log10-transformed, since the number of reads often
#' varies by several orders of magnitude across size values. Set
#' \code{log_scale_y = FALSE} for a linear y-axis. On a log10 scale, custom
#' breakpoints can be set with \code{y_breaks}; if \code{y_breaks} is
#' \code{NULL}, \code{ggplot2} chooses suitable breaks automatically. The font
#' sizes of the plot title and axis titles can be adjusted with
#' \code{title_size} and \code{axis_title_size}.
#'
#' \code{fastx_input} can be either a file path to a FASTA/FASTQ file or a
#' FASTA/FASTQ object. FASTA objects are tibbles containing the columns
#' \code{Header} and \code{Sequence}, see \code{\link[microseq]{readFasta}}.
#' FASTQ objects are tibbles containing the columns \code{Header},
#' \code{Sequence}, and \code{Quality}, see \code{\link[microseq]{readFastq}}.
#' When \code{fastx_input} is a file path, \code{input_format} must be set to
#' \code{"fasta"} or \code{"fastq"}.
#'
#' @return A ggplot2 object displaying a plot of size distribution.
#'
#' @examples
#' # Define input file
#' fastx_input <- system.file("extdata/small_derep_R1.fa", package = "Rsearch")
#'
#' # Generate and display plot without cutoff
#' size_plot <- plot_size_dist(fastx_input = fastx_input,
#'                             input_format = "fasta")
#' print(size_plot)
#'
#' # Generate and display plot with a cutoff at size 100
#' size_plot <- plot_size_dist(fastx_input = fastx_input,
#'                             input_format = "fasta",
#'                             cutoff = 100)
#' print(size_plot)
#'
#' # Generate and display plot with custom y-axis breaks
#' size_plot <- plot_size_dist(fastx_input = fastx_input,
#'                             input_format = "fasta",
#'                             y_breaks = c(1, 50, 500, 5000))
#' print(size_plot)
#'
#' # Generate and display plot with linear y-axis
#' size_plot <- plot_size_dist(fastx_input = fastx_input,
#'                             input_format = "fasta",
#'                             log_scale_y = FALSE)
#' print(size_plot)
#'
#' # Generate and display plot with larger title and axis titles
#' size_plot <- plot_size_dist(fastx_input = fastx_input,
#'                             input_format = "fasta",
#'                             title_size = 20,
#'                             axis_title_size = 16)
#' print(size_plot)
#'
#' @export
#'
plot_size_dist <- function(fastx_input,
                           input_format = NULL,
                           cutoff = NULL,
                           y_breaks = NULL,
                           plot_title = "Size distribution",
                           title_size = 14,
                           axis_title_size = 11,
                           log_scale_y = TRUE,
                           n_bins = 30) {

  # Validate font sizes
  if (!is.numeric(title_size) || length(title_size) != 1 ||
      is.na(title_size) || title_size <= 0) {
    stop("'title_size' must be a single positive number.")
  }
  if (!is.numeric(axis_title_size) || length(axis_title_size) != 1 ||
      is.na(axis_title_size) || axis_title_size <= 0) {
    stop("'axis_title_size' must be a single positive number.")
  }

  # Handle input if tibble is provided
  if (!is.character(fastx_input)){ # If tibble
    required_cols <- c("Header", "Sequence")
    if (!all(required_cols %in% colnames(fastx_input))) {
      stop("FASTX object must contain columns: Header and Sequence")
    }
    fastx.tbl <- fastx_input
  } else {
    # Handle input if file path is provided
    if (!file.exists(fastx_input)) {
      stop("Cannot find input file: ", fastx_input)
    }

    if (is.null(input_format) || !(input_format %in% c("fasta", "fastq"))) {
      stop("Input format must be specified as 'fasta' or 'fastq' if input is a file path.")
    }

    fastx.tbl <- if (input_format == "fasta") {
      microseq::readFasta(fastx_input)
    } else {
      microseq::readFastq(fastx_input) |>
        dplyr::select(-Quality)
    }
  }

  # Extract size value from Header and clean Header
  fastx.tbl <- fastx.tbl |>
    dplyr::mutate(size = stringr::str_extract(Header, "(?<=;size=)\\d+")) |>
    dplyr::mutate(size = as.integer(size)) |>
    dplyr::mutate(Header = stringr::str_remove(Header, ";size=\\d+"))

  # Define color palette
  pal <- RColorBrewer::brewer.pal(4, "YlGnBu")

  # Common text theme (font sizes for title and axis titles)
  text_theme <- ggplot2::theme(
    text = ggplot2::element_text(face = "bold"),
    plot.title = ggplot2::element_text(size = title_size),
    axis.title = ggplot2::element_text(size = axis_title_size)
  )

  # Make plot based on cutoff value
  if (is.null(cutoff)) {

    # Create histogram
    size_plot <- ggplot2::ggplot(fastx.tbl,
                                 ggplot2::aes(x = size)) +
      ggplot2::geom_histogram(bins = n_bins,
                              fill = pal[3],
                              color = pal[4],
                              boundary = 0) +
      ggplot2::labs(title = plot_title,
                    x = "Size",
                    y = "Number of reads") +
      ggplot2::theme_minimal() +
      text_theme

    # Apply log scale only if enabled
    if (log_scale_y) {
      if (is.null(y_breaks)) {
        size_plot <- size_plot + ggplot2::scale_y_log10()
      } else {
        size_plot <- size_plot + ggplot2::scale_y_log10(breaks = y_breaks)
      }
    }

  } else {

    # Apply cutoff: values above cutoff become "> cutoff"
    fastx.tbl <- fastx.tbl |>
      dplyr::mutate(size = ifelse(size > cutoff,
                                  paste0("> ", cutoff),
                                  as.character(size)))

    # Group by size and count reads
    size_dist.tbl <- fastx.tbl |>
      dplyr::group_by(size) |>
      dplyr::summarize(num_reads = dplyr::n()) |>
      dplyr::ungroup()

    # Convert size to a factor for correct ordering in the plot
    size_dist.tbl <- size_dist.tbl |>
      dplyr::mutate(size = factor(size,
                                  levels = c(sort(as.numeric(unique(size_dist.tbl$size[size_dist.tbl$size != paste0("> ", cutoff)]))),
                                             paste0("> ",
                                                    cutoff
                                             )
                                  )
      )
      )

    # Create bar plot
    size_plot <- ggplot2::ggplot(size_dist.tbl,
                                 ggplot2::aes(x = size, y = num_reads)) +
      ggplot2::geom_bar(stat = "identity", fill = pal[3], color = pal[4]) +
      ggplot2::labs(title = plot_title,
                    x = "Size",
                    y = "Number of reads") +
      ggplot2::theme_minimal() +
      text_theme

    # Apply log scale only if enabled
    if (log_scale_y) {
      if (is.null(y_breaks)) {
        size_plot <- size_plot + ggplot2::scale_y_log10()
      } else {
        size_plot <- size_plot + ggplot2::scale_y_log10(breaks = y_breaks)
      }
    }
  }

  return(size_plot)
}
