# ============================================================
# 4_scan_and_plot.R  ---- Motif scanning + summary + plotting
# Scans each sequence with each PWM, returns tidy hits,
# summarizes REF vs ALT deltas per rsid, and plots.
# ============================================================

scan_pwms_on_sequences <- function(
    pwm_list,
    seqs,
    min_score = "80%",
    strand = "*"
) {
  if (!requireNamespace("TFBSTools", quietly = TRUE)) stop("Need TFBSTools")
  if (!requireNamespace("dplyr", quietly = TRUE)) stop("Need dplyr")
  if (!requireNamespace("tibble", quietly = TRUE)) stop("Need tibble")
  if (!requireNamespace("stringr", quietly = TRUE)) stop("Need stringr")

  # pwm_list can be PWMatrixList
  motif_ids <- names(pwm_list)
  if (is.null(motif_ids) || any(motif_ids == "")) {
    # fallback to matrix IDs if names missing
    motif_ids <- vapply(pwm_list, function(m) TFBSTools::ID(m), character(1))
  }

  rows <- list()
  idx <- 1L

  for (m in seq_along(pwm_list)) {
    pwm <- pwm_list[[m]]
    mid <- motif_ids[m]

    for (s in seq_along(seqs)) {
      seqname <- names(seqs)[s]
      hits <- TFBSTools::searchSeq(pwm, seqs[[s]], seqname = seqname, strand = strand, min.score = min_score)

      if (length(hits) == 0) next

      gff <- TFBSTools::writeGFF3(hits)
      if (nrow(gff) == 0) next

      gff$motif_id <- mid
      gff$seq_id   <- seqname
      rows[[idx]] <- gff
      idx <- idx + 1L
    }
    message("Scanned motif ", mid, " (", m, "/", length(pwm_list), ")")
  }

  if (length(rows) == 0) {
    return(dplyr::tibble())
  }

  dplyr::bind_rows(rows)
}

# Parse seq_id names produced earlier:
# "<peak>|REF" or "<peak>|<rsid>|ALT:<A>"
parse_seq_labels <- function(df) {
  if (!requireNamespace("dplyr", quietly = TRUE)) stop("Need dplyr")
  if (!requireNamespace("stringr", quietly = TRUE)) stop("Need stringr")

  df |>
    dplyr::mutate(
      is_ref = stringr::str_detect(seq_id, "\\|REF$"),
      peak_id = stringr::str_replace(seq_id, "\\|REF$", ""),
      peak_id = stringr::str_replace(peak_id, "\\|[^|]+\\|ALT:.*$", ""),
      rsid = dplyr::if_else(is_ref, NA_character_, stringr::str_match(seq_id, "\\|([^|]+)\\|ALT:")[,2]),
      alt  = dplyr::if_else(is_ref, NA_character_, stringr::str_match(seq_id, "ALT:([^|]+)$")[,2])
    )
}

# Summarize per rsid & motif:
# e.g., max score in REF peak vs max score in ALT peak for same peak_id, then delta.
summarize_ref_alt_delta <- function(hits_df) {
  if (!requireNamespace("dplyr", quietly = TRUE)) stop("Need dplyr")
  if (nrow(hits_df) == 0) return(hits_df)

  df <- parse_seq_labels(hits_df)

  # score column name can vary; in TFBSTools GFF3 it’s usually "score"
  if (!("score" %in% colnames(df))) stop("Expected 'score' column in hits_df")

  ref_max <- df |>
    dplyr::filter(is_ref) |>
    dplyr::group_by(motif_id, peak_id) |>
    dplyr::summarise(ref_max_score = max(score, na.rm=TRUE), .groups="drop")

  alt_max <- df |>
    dplyr::filter(!is_ref) |>
    dplyr::group_by(motif_id, peak_id, rsid, alt) |>
    dplyr::summarise(alt_max_score = max(score, na.rm=TRUE), .groups="drop")

  out <- alt_max |>
    dplyr::left_join(ref_max, by = c("motif_id","peak_id")) |>
    dplyr::mutate(delta = alt_max_score - ref_max_score)

  out
}

plot_delta_distribution <- function(delta_df, facet_by = "motif_id") {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Need ggplot2")
  if (!requireNamespace("dplyr", quietly = TRUE)) stop("Need dplyr")

  if (nrow(delta_df) == 0) return(NULL)

  ggplot2::ggplot(delta_df, ggplot2::aes(x = delta)) +
    ggplot2::geom_density() +
    ggplot2::facet_wrap(stats::as.formula(paste("~", facet_by))) +
    ggplot2::labs(
      title = "Motif score delta (ALT - REF)",
      x = "Delta score",
      y = "Density"
    )
}
