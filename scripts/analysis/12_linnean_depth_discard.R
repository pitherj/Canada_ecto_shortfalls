# =============================================================================
# 12_linnean_depth_discard.R  —  Sequencing depth discarded by EcM-genus filtering (Fig S3)
# =============================================================================
# PURPOSE
#   Quantify how much of each Canadian GlobalFungi soil sample's total sequencing
#   depth is discarded by the EcM-genus filtering step (FungalTraits). For every
#   soil sample with at least one EcM-classified read, we compute the percentage
#   of total ITS reads that are NOT retained after filtering to EcM genera, and
#   plot the distribution. This is Figure S3 of the manuscript.
#
# INPUTS
#   paths$gf_meta_out   Canadian GlobalFungi sample metadata checkpoint
#                       (data_derived/checkpoints/globalfungi_canada_metadata.csv;
#                       provides sample_type and ITS_total = total fungal ITS
#                       read count per sample, i.e. depth before EcM filtering).
#                       Written by 02_globalfungi_canada.R.
#   paths$emf_data      combined EcM dataset (auto-loaded as `emf`); GlobalFungi
#                       rows give per-sample EcM read sums.
#
# OUTPUTS
#   data_derived/values/depth_discard_values.csv   n and quartiles (always written)
#   figures/Figure-S3_depth_discard.png   (paths$fig_depth_discard; drawn if absent)
#
# MANUSCRIPT ITEMS IT FEEDS
#   Figure S3 and its caption; the depth-discard numbers in the main text.
#
# RE-RUN WHEN
#   The EcM dataset (04) or the GlobalFungi records (02) change.
# =============================================================================

source(here::here("scripts", "00_setup.R"))

# ---- Files this script writes -------------------------------------------------
# Listed so that run_all.R can delete them before rerunning this step when
# it is forced (ECM_FORCE; see run_all.R). Paths are relative to the project
# root. Nothing in data_raw/ is ever listed here.
OUTPUTS <- c(
  "data_derived/values/depth_discard_values.csv",
  "figures/Figure-S3_depth_discard.jpg",
  "figures/Figure-S3_depth_discard.png",
  "figures/Figure-S3_depth_discard.tif"
)

if (!file.exists(paths$gf_meta_out))
  stop("Not found: ", paths$gf_meta_out, "\n  Run 02_globalfungi_canada.R first.",
       call. = FALSE)

# ---- 1. Canadian soil-sample total sequencing depth (ITS_total) ------------
# Only soil samples are used here; root samples (the other sample type the
# pipeline keeps) are left out on purpose. Root tips are EcM tissue, so most
# of their reads are EcM by design. Including them would lower the non-EcM
# percentage and make Figure S3 a poorer measure of how diluted EcM reads are
# in ordinary soil samples. This is why the sample count reported for
# Figure S3 is smaller than the total count of EcM-positive samples (soil +
# root) reported elsewhere, such as in Table 1.
soil_meta <- readr::read_csv(paths$gf_meta_out, show_col_types = FALSE,
                             guess_max = Inf) |>
  dplyr::filter(sample_type == "soil") |>
  dplyr::distinct(sample_ID, ITS_total)

# ---- 2. Per-sample EcM read sum (post-filter depth) ------------------------
ecm_per_sample <- emf |>
  dplyr::filter(source == "GlobalFungi", sample_ID %in% soil_meta$sample_ID,
                !is.na(sh_code), !is.na(abundance), abundance > 0) |>
  dplyr::group_by(sample_ID) |>
  dplyr::summarise(ecm_reads = sum(abundance), .groups = "drop")

# ---- 3. Percentage of total depth discarded by EcM-genus filtering ---------
# Every soil sample with >= 1 EcM-classified read (no minimum on observed
# richness, since no richness estimator is being fed).
dilution_df <- soil_meta |>
  dplyr::left_join(ecm_per_sample, by = "sample_ID") |>
  dplyr::mutate(ecm_reads     = dplyr::coalesce(ecm_reads, 0),
                pct_discarded = 100 * (1 - ecm_reads / ITS_total)) |>
  dplyr::filter(ecm_reads >= 1)

discard_q <- stats::quantile(dilution_df$pct_discarded, probs = c(0, .25, .5, .75, 1))

# ---- 4. Values for the documents (Figure S3 caption, Methods text) ---------
write_values(dplyr::bind_rows(
  value_row("depth_discard_n",
            "Canadian GlobalFungi soil samples with >= 1 EcM read (Figure S3)",
            nrow(dilution_df)),
  value_row("depth_discard_q1", "% of sequencing depth discarded: first quartile",
            unname(discard_q[["25%"]])),
  value_row("depth_discard_q2", "% of sequencing depth discarded: median",
            unname(discard_q[["50%"]])),
  value_row("depth_discard_q3", "% of sequencing depth discarded: third quartile",
            unname(discard_q[["75%"]]))
), "depth_discard")

# ---- 5. Histogram (drawn only if the figure does not exist yet) -------------
if (!file.exists(paths$fig_depth_discard)) {
  p_hist <- ggplot2::ggplot(dilution_df, ggplot2::aes(x = pct_discarded)) +
    ggplot2::geom_histogram(binwidth = 2, boundary = 0,
                            fill = "grey60", colour = "white", linewidth = 0.1) +
    ggplot2::geom_vline(xintercept = discard_q[["50%"]], linetype = "dashed",
                        colour = "firebrick", linewidth = 0.6) +
    ggplot2::scale_x_continuous(limits = c(0, 100), expand = c(0.01, 0)) +
    ggplot2::labs(x = "% of total sequencing depth discarded by EcM-genus filtering",
                  y = "Number of samples") +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank())

  save_fig_formats(paths$fig_depth_discard, p_hist, width = 10, height = 6, dpi = 300)
}
