#' Figures of the climate response
#'
#' One figure for growth and one for mortality, both as a % of the reference on a shared y scale: per species
#' (3 columns at most), the projected years relative to the normal (as Biomass_core applies them) and relative
#' to the historical mean (Jensen gap removed). The gap between the two lines is the Jensen gap. Growth is the
#' mean of per-pixelGroup ratios (as Biomass_core applies them); mortality the ratio of the species means.
#'
#' @param byYear `gmcsResponseByYear`.
#' @param jensen `gmcsJensen` (unused in the figures; kept for a future panel).
#' @param outDir directory for the figures.
#' @param caption figure subtitle.
#' @param prevalence optional `data.table` of `speciesCode` and `pctPixels` (`speciesPrevalence()`); species on
#'   fewer than `minPrevalence` % of forested pixels are left out of the figures (their averages are noisy).
#' @param minPrevalence % of forested pixels below which a species is not shown.
#' @return the file paths, invisibly.
#' @keywords internal
plotClimateResponse <- function(byYear, jensen, outDir, caption = NULL, prevalence = NULL, minPrevalence = 5) {
  dir.create(outDir, showWarnings = FALSE, recursive = TRUE)
  if (!is.null(prevalence)) {
    keep <- c(prevalence[pctPixels >= minPrevalence, speciesCode], "All species")
    dropped <- setdiff(unique(byYear$speciesCode), keep)
    byYear <- byYear[speciesCode %in% keep]
    if (length(dropped))
      caption <- paste0(caption, "\nNot shown (on < ", minPrevalence, "% of forested pixels): ",
                        paste(dropped, collapse = ", "))
  }
  nSp <- length(unique(byYear$speciesCode))
  nc <- min(3L, nSp)
  long <- function(cols, labs) {
    d <- data.table::melt(byYear, id.vars = c("speciesCode", "year"), measure.vars = cols,
                          variable.name = "reference", value.name = "value")
    ## the fold-spread interval (`<col>_lo`, `<col>_hi`), if present
    for (b in c("lo", "hi")) {
      bc <- paste0(cols, "_", b)
      d[, (b) := if (all(bc %in% names(byYear))) data.table::melt(byYear, id.vars = c("speciesCode", "year"),
                                                                  measure.vars = bc)$value else NA_real_]
    }
    d[, reference := factor(reference, levels = cols, labels = labs)]
    d
  }
  refLabs <- c("vs. prediction at the normal (as simulated)", "vs. mean of historical-year predictions")
  mk <- function(d, ylab, hline, file, title) {
    p <- ggplot2::ggplot(d, ggplot2::aes(year, value, colour = reference)) +
      ggplot2::geom_hline(yintercept = hline, linetype = "dashed", colour = "grey40")
    if (!all(is.na(d$lo)))
      p <- p + ggplot2::geom_ribbon(ggplot2::aes(ymin = lo, ymax = hi, fill = reference), alpha = 0.2,
                                    colour = NA, show.legend = FALSE)
    p <- p +
      ggplot2::geom_line() +
      ggplot2::facet_wrap(~speciesCode, ncol = nc) +
      ggplot2::labs(x = "Climate year", y = ylab, colour = NULL, title = title,
                    subtitle = caption,
                    caption = if (!all(is.na(d$lo)))
                      "Ribbons: ensemble +/- 1.96 jackknife SE across the cross-validation fold models") +
      ggplot2::theme_minimal() + ggplot2::theme(legend.position = "bottom")
    f <- file.path(outDir, file)
    ggplot2::ggsave(f, p, width = 4.3 * nc + 1, height = 3 * ceiling(nSp / nc) + 1.8, dpi = 150)
    f
  }
  f <- c(
    mk(long(c("growthVsNormalPct", "growthVsHistoricalPct"), refLabs), "Growth (% of reference)", 100,
       "climateResponse_growth.png", "Growth of the fixed initial forest under each projected climate year"),
    mk(long(c("mortalityVsNormalPct", "mortalityVsHistoricalPct"), refLabs), "Mortality (% of reference)", 100,
       "climateResponse_mortality.png", "Mortality of the fixed initial forest under each projected climate year"))
  invisible(f)
}
