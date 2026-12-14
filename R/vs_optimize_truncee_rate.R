#' Optimize read truncation with truncee_rate
#'
#' @description \code{vs_optimize_truncee_rate} optimizes the truncation
#' parameter \code{truncee_rate} to achieve the best possible merging results.
#' The function iterates through a specified range of \code{truncee_rate} values
#' to identify the optimal value that maximizes the proportion of high-quality
#' merged read pairs.
#'
#' @param fastq_input (Required). A FASTQ file path, FASTQ tibble (forward
#' reads), or a paired-end tibble of class \code{"pe_df"}. See \emph{Details}.
#' @param reverse (Optional). A FASTQ file path or FASTQ tibble (reverse reads).
#' Optional if \code{fastq_input} is a \code{"pe_df"} object.
#' @param sample_size (Optional). Number of read pairs to randomly sample for
#' the optimization process. Sampling speeds up the process on large datasets.
#' Set to \code{NULL} to use all reads. Defaults to \code{10000}.
#' @param minovlen (Optional). Minimum overlap between the merged reads. Must be
#' at least 5. Defaults to \code{10}.
#' @param truncee_rate_range (Optional). A numeric vector of \code{truncee_rate}
#' values to test. Sequences are truncated so that their mean expected error per
#' base is lower than the specified value. Defaults to \code{(0.002, 0.004,
#' 0.006, 0.008, 0.010, 0.012, 0.014, 0.016, 0.018, 0.020, 0.022, 0.024, 0.026,
#' 0.028, 0.030, 0.032, 0.034, 0.036, 0.038, 0.040)}.
#' @param minlen (Optional). Minimum number of bases a sequence must have to be
#' retained. Defaults to \code{1}.
#' @param min_size (Optional). Minimum copy number (size) for a merged read to
#' be included in the results. Defaults to \code{2}.
#' @param maxee_rate (Optional). Threshold for mean expected error. Must range
#' from \code{0.0} to \code{1.0}. Defaults to \code{0.01}. See \emph{Details}.
#' @param threads (Optional). Number of computational threads to be used by
#' \code{VSEARCH}. Defaults to \code{1}.
#' @param plot_title (Optional). If \code{TRUE} (default), a summary title will
#' be displayed in the plot. Set to \code{FALSE} for no title.
#' @param title_size (Optional). Font size (in pt) of the summary title above
#' the plot. Defaults to \code{12}.
#' @param axis_title_size (Optional). Font size (in pt) of the axis titles.
#' Defaults to \code{11}.
#' @param tmpdir (Optional). Path to the directory where temporary files should
#' be written when tables are used as input or output. Defaults to
#' \code{NULL}, which resolves to the session-specific temporary directory
#' (\code{tempdir()}).
#' @param verbose (Optional). Logical. Controls verbosity of the function. If
#' \code{TRUE}, a progress bar is displayed. Defaults to \code{TRUE}.
#'
#' @details
#' For each value in \code{truncee_rate_range}, the function runs the
#' following steps:
#' \enumerate{
#'   \item The forward and reverse reads are trimmed and filtered together with
#'   \code{\link{vs_fastx_trim_filt}}. Each read is truncated at the first
#'   position where its mean expected error per base would exceed the
#'   \code{truncee_rate} value. Reads with a mean expected error per base
#'   above \code{maxee_rate}, or shorter than \code{minlen}, are then
#'   discarded.
#'   \item The remaining read pairs are merged with
#'   \code{\link{vs_fastq_mergepairs}}.
#'   \item The merged reads are dereplicated with
#'   \code{\link{vs_fastx_uniques}}, and the copy numbers (sizes) of all unique
#'   merged sequences with a size of at least \code{min_size} are summed.
#' }
#' The arguments passed on to these functions are described in more detail in
#' their documentation. If merging fails for a value, the number of merged
#' read pairs is set to 0 for that value.
#'
#' The optimal \code{truncee_rate} is the value that gives the highest number
#' of merged read pairs. If several values give the same number, the first of
#' them in \code{truncee_rate_range} is chosen.
#'
#' The choice of \code{min_size} affects the result. A low \code{min_size}
#' also counts merged sequences that occur only a few times, while a high
#' \code{min_size} counts only frequent merged sequences. Since sequencing
#' errors tend to produce rare sequences, a higher \code{min_size} favors
#' \code{truncee_rate} values that give error-free merged reads.
#'
#' The returned plot has two panels: the number of merged read pairs (top) and
#' the mean lengths of the trimmed R1 and R2 reads (bottom), both against the
#' tested \code{truncee_rate} values. The optimal value is marked by a red
#' dashed line. With \code{plot_title = TRUE}, a title above the panels
#' summarizes the result. The font sizes of this title and of the axis titles
#' can be adjusted with \code{title_size} and \code{axis_title_size}. The panel
#' titles keep their default size.
#'
#' \code{fastq_input} and \code{reverse} can be either file paths to FASTQ
#' files or FASTQ objects. FASTQ objects are tibbles containing the columns
#' \code{Header}, \code{Sequence}, and \code{Quality}, see
#' \code{\link[microseq]{readFastq}}. If \code{fastq_input} is an object of
#' class \code{"pe_df"}, the reverse reads are taken from its \code{"reverse"}
#' attribute, unless \code{reverse} is given explicitly.
#'
#' If the input contains more than \code{sample_size} read pairs, a random
#' sample of \code{sample_size} pairs is used to reduce computation time. The
#' same reads are sampled from both files so that read pairs are kept
#' together. Set \code{sample_size = NULL} to use all reads.
#'
#' @return A data frame with the following columns:
#' \itemize{
#'   \item \code{truncee_rate_value}: Tested \code{truncee_rate} value.
#'   \item \code{merged_read_pairs}: Count of merged read-pairs with a copy
#'   number of at least \code{min_size} after dereplication.
#'   \item \code{R1_length}: Mean length of R1-reads after trimming.
#'   \item \code{R2_length}: Mean length of R2-reads after trimming.
#' }
#'
#' The returned data frame has an attribute named \code{"plot"} containing a
#' \code{\link[ggplot2]{ggplot2}} object based on the returned data frame. The
#' plot visualizes \code{truncee_rate} values against \code{merged_read_pairs},
#' \code{R1_length}, and \code{R2_length}, with the optimal \code{truncee_rate}
#' value marked by a red dashed line.
#'
#' Additionally, the returned data frame has an attribute named
#' \code{"optimal_truncee_rate"} containing the optimal \code{truncee_rate}
#' value.
#'
#' @seealso \code{\link{vs_fastq_mergepairs}}, \code{\link{vs_fastx_trim_filt}},
#' \code{\link{vs_fastx_uniques}}
#'
#' @examples
#' \dontrun{
#' # Define arguments
#' R1.file <- file.path(file.path(path.package("Rsearch"), "extdata"),
#'                      "small_R1.fq")
#' R2.file <- file.path(file.path(path.package("Rsearch"), "extdata"),
#'                      "small_R2.fq")
#'
#' # Run optimizing function
#' optimize.tbl <- vs_optimize_truncee_rate(fastq_input = R1.file,
#'                                          reverse = R2.file)
#'
#' # Display plot
#' print(attr(optimize.tbl, "plot"))
#'
#' # Run optimizing function with larger title and axis titles
#' optimize.tbl <- vs_optimize_truncee_rate(fastq_input = R1.file,
#'                                          reverse = R2.file,
#'                                          title_size = 18,
#'                                          axis_title_size = 14)
#' print(attr(optimize.tbl, "plot"))
#'
#' }
#'
#' @references \url{https://github.com/torognes/vsearch}
#'
#' @aliases vs_optimize_truncee_rate optimize_truncee_rate
#'
#' @export
#'
vs_optimize_truncee_rate <- function(fastq_input,
                                     reverse = NULL,
                                     sample_size = 10000,
                                     minovlen = 10,
                                     truncee_rate_range = c(
                                       seq(0.002, 0.04,
                                           by = 0.002)),
                                     minlen = 1,
                                     min_size = 2,
                                     maxee_rate = 0.01,
                                     threads = 1,
                                     plot_title = TRUE,
                                     title_size = 12,
                                     axis_title_size = 11,
                                     tmpdir = NULL,
                                     verbose = TRUE) {

  # Validate font sizes
  if (!is.numeric(title_size) || length(title_size) != 1 ||
      is.na(title_size) || title_size <= 0) {
    stop("'title_size' must be a single positive number.")
  }
  if (!is.numeric(axis_title_size) || length(axis_title_size) != 1 ||
      is.na(axis_title_size) || axis_title_size <= 0) {
    stop("'axis_title_size' must be a single positive number.")
  }

  # Check if vsearch is available
  vsearch_executable <- options("Rsearch.vsearch_executable")[[1]]
  vsearch_available(vsearch_executable)

  # Set temporary directory if not provided
  if (is.null(tmpdir)) tmpdir <- tempdir()

  # Handle pe_df class
  if (is_pe_df(fastq_input) && is.null(reverse)) {
    reverse <- attr(fastq_input, "reverse")
    if (is.null(reverse)) {
      stop("fastq_input has class 'pe_df' but no 'reverse' attribute found.")
    }
  }

  # Sampling reads for faster optimization (if input is large)
  if (is.character(fastq_input)) {
    fastq_input <- microseq::readFastq(fastq_input)
  }
  if (is.character(reverse)) {
    reverse <- microseq::readFastq(reverse)
  }

  num_total_reads <- nrow(fastq_input)
  is_sampled <- FALSE

  if (!is.null(sample_size) && num_total_reads > sample_size) {
    if (verbose) {
      message(paste0("Input has ", num_total_reads, " reads. Sampling ",
                     sample_size, " pairs for optimization..."))
    }

    sample_indices <- sample(seq_len(num_total_reads), sample_size)

    fastq_input <- fastq_input[sample_indices, ]
    if (!is.null(reverse)) {
      reverse <- reverse[sample_indices, ]
    }
    num_readpairs <- sample_size
    is_sampled <- TRUE
  } else {
    num_readpairs <- num_total_reads
  }

  # Create data frame for storing results
  res.df <- data.frame(
    truncee_rate_value = truncee_rate_range,
    merged_read_pairs = 0,
    R1_length = 0,
    R2_length = 0
  )

  # Setting up progress bar
  pb <- NULL
  if (verbose) {
    pb = utils::txtProgressBar(min = 0,
                               max = length(truncee_rate_range),
                               initial = 0,
                               style = 3)
    on.exit(try(close(pb), silent = TRUE), add = TRUE)
  }

  # Looping through truncee_rate values
  for (i in 1:length(truncee_rate_range)) {

    # Update progress bar
    if (!is.null(pb)){
      utils::setTxtProgressBar(pb, i)
    }

    # Trim R1 and R2 reads together
    trim_R1.df <- vs_fastx_trim_filt(fastx_input = fastq_input,
                                     reverse = reverse,
                                     maxee_rate = maxee_rate,
                                     minlen = minlen,
                                     truncee_rate = truncee_rate_range[i],
                                     threads = threads,
                                     tmpdir = tmpdir)
    trim_R2.df <- attr(trim_R1.df, "reverse")

    # Merge R1 and R2 reads
    merge.df <- tryCatch({vs_fastq_mergepairs(fastq_input = trim_R1.df,
                                              reverse = trim_R2.df,
                                              minovlen = minovlen,
                                              output_format = "fasta",
                                              minlen = minlen,
                                              threads = threads,
                                              tmpdir = tmpdir)
    }, error = function(e) {
      res.df$merged_read_pairs[i] <<- 0
      res.df$R1_length[i] <<- if (nrow(trim_R1.df) > 0) round(mean(nchar(trim_R1.df$Sequence)), 2) else 0
      res.df$R2_length[i] <<- if (nrow(trim_R2.df) > 0) round(mean(nchar(trim_R2.df$Sequence)), 2) else 0
      return(NULL)
    })

    if (is.null(merge.df)) next

    # Dereplicate merged reads
    derep.df <- vs_fastx_uniques(fastx_input = merge.df,
                                 output_format = "fasta",
                                 relabel_sha1 = TRUE,
                                 tmpdir = tmpdir) |>
      dplyr::mutate(size = stringr::str_extract(Header, "(?<=;size=)\\d+")) |>
      dplyr::mutate(size = as.numeric(size))

    # Find number of dereplicated merged reads with size >= min_size
    derep.df_filt <- derep.df |>
      dplyr::filter(size >= min_size)

    # Add results to table
    res.df$merged_read_pairs[i] = sum(derep.df_filt$size)
    res.df$R1_length[i] = round(mean(nchar(trim_R1.df$Sequence)), 2)
    res.df$R2_length[i] = round(mean(nchar(trim_R2.df$Sequence)), 2)

  }

  # Find optimal truncee_rate value from res.df
  optimal_truncee_rate <- res.df$truncee_rate_value[which.max(res.df$merged_read_pairs)]

  long.df <- res.df |>
    tidyr::pivot_longer(cols = c(merged_read_pairs, R1_length, R2_length),
                        names_to = "metric",
                        values_to = "value") |>
    dplyr::mutate(facet = dplyr::case_when(
      metric == "merged_read_pairs" ~ "Merged read-pairs",
      metric %in% c("R1_length", "R2_length") ~ "Read Lengths",
    ))

  # Define color palette
  pal <- RColorBrewer::brewer.pal(4, "YlGnBu")

  # Common text theme (bold text and axis title font size)
  text_theme <- ggplot2::theme(
    text = ggplot2::element_text(face = "bold"),
    axis.title = ggplot2::element_text(size = axis_title_size)
  )

  # Make plot for merging proportion
  p1 <- ggplot2::ggplot(long.df[long.df$facet == "Merged read-pairs", ],
                        ggplot2::aes(x = truncee_rate_value, y = value, color = metric)) +
    ggplot2::geom_line() +
    ggplot2::geom_point(size = 2) +
    ggplot2::geom_vline(xintercept = optimal_truncee_rate, color = "red", linetype = "dashed") +
    ggplot2::labs(title = "Merged read-pairs",
                  x = "Truncee_rate value",
                  y = "Number of read-pairs",
                  color = "") +
    ggplot2::scale_color_manual(values = c("merged_read_pairs" = pal[2]),
                                labels = c(
                                  merged_read_pairs = paste0("Number of", "\n", "merged read-pairs"))) +
    ggplot2::theme_minimal() +
    text_theme +
    # Remove x-axis because this is common with p2
    ggplot2::theme(axis.title.x = ggplot2::element_blank(),
                   axis.text.x = ggplot2::element_blank(),
                   axis.ticks.x = ggplot2::element_blank())

  # Make plot for read lengths
  p2 <- ggplot2::ggplot(long.df[long.df$facet == "Read Lengths", ],
                        ggplot2::aes(x = truncee_rate_value, y = value, color = metric)) +
    ggplot2::geom_line() +
    ggplot2::geom_point(size = 2) +
    ggplot2::geom_vline(xintercept = optimal_truncee_rate, color = "red", linetype = "dashed") +
    ggplot2::labs(title = "Read Lengths",
                  x = "truncee_rate",
                  y = "Length (bases)",
                  color = "") +
    ggplot2::scale_color_manual(values = c("R1_length" = pal[3],
                                           "R2_length" = pal[4]),
                                labels = c(R1_length = "Mean R1 Length",
                                           R2_length = "Mean R2 Length"
                                )) +
    ggplot2::theme_minimal() +
    text_theme

  # Combine the two plots
  combined_plot <- cowplot::plot_grid(p1, p2, ncol = 1, align = "v")

  # Create the main title
  if (plot_title) {
    sample_info <- if(is_sampled) paste0("sampled ", num_readpairs) else paste0("total ", num_readpairs)
    title <- paste0(max(res.df$merged_read_pairs), " merged pairs at rate ",
                    optimal_truncee_rate, " (", sample_info, ", size >= ", min_size, ")")
  } else {
    title <- ""
  }

  # "Draw" the main title
  common_title <- cowplot::ggdraw() +
    cowplot::draw_label(title,
                        size = title_size,
                        x = 0.01,
                        hjust = 0,
                        fontface = "bold")

  # Combine title and plot
  final_plot <- cowplot::plot_grid(common_title, combined_plot, ncol = 1, rel_heights = c(0.1, 1))

  # Add plot as attribute
  attr(res.df, "plot") <- final_plot
  # Add optimal truncee_rate as attribute
  attr(res.df, "optimal_truncee_rate") <- optimal_truncee_rate

  return(res.df)
}
