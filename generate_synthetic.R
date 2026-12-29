# Generate artificial input tables from scratch. No files are read.
# From the repository root in R:
# source("generate_synthetic.R")
# write_synthetic("new_inputs")

make_synthetic <- function() {
  # Restore the caller's random number stream after the simulation.
  old <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    if (is.null(old)) rm(".Random.seed", envir = .GlobalEnv)
    else assign(".Random.seed", old, envir = .GlobalEnv)
  }, add = TRUE)
  set.seed(39041L, kind = "Mersenne-Twister", normal.kind = "Inversion")
  design <- list("17-AAG" = c("WT", "Mut", "2 uM", "4 uM"),
                 "DHA" = c("WT", "Mut", "0.125 uM", "0.06 uM"),
                 "ART" = c("WT", "Mut", "50 uM"),
                 "fish-water" = c("WT", "19ins", "20ins"))
  pn <- c(1740:1799, 5340:5460)
  t <- pn - 5400L
  rows <- list()
  for (s in names(design)) for (g in design[[s]]) for (plate in 1:3) {
    id <- length(rows) + 1L
    # All groups share the same artificial pulse and noise model.
    light <- round(runif(1L, 10, 20), 4)
    pulse <- 0.8 * exp(-0.5 * ((t - 4) / 2.5)^2)
    background <- 0.50 + 0.04 * plate + 0.02 * (light - 15) * (t < 0 & t >= -60)
    displacement <- background + pulse + runif(length(t), -0.25, 0.25)
    duration <- rep(1, length(t))
    # Exercise tracking QC without removing seconds from the analysis windows.
    duration[t %in% c(-3640L + plate, -9L - 2L * plate)] <- 0.75
    if (s == "ART") duration[] <- NA_real_
    rows[[id]] <- data.frame(data_type = "SYNTHETIC", series = s,
                             plate = plate, well = sprintf("SIM%03d", id),
                             group = g, well_light = light, pn = pn,
                             distance_mm = round(displacement, 6), lardur = duration,
                             stringsAsFactors = FALSE)
  }
  d <- do.call(rbind, rows)
  list(Figure7 = d[d$series != "fish-water", ],
       VMR_S4 = d[d$series == "fish-water", ])
}

write_synthetic <- function(folder) {
  if (!dir.exists(folder) && !dir.create(folder, recursive = TRUE))
    stop("Could not create the synthetic data directory.")
  d <- make_synthetic()
  for (nm in names(d)) {
    path <- file.path(folder, paste0(nm, "_synthetic.csv"))
    if (file.exists(path)) stop("Choose a fresh directory. File exists: ", path)
    write.csv(d[[nm]], path, na = "", row.names = FALSE)
  }
  invisible(folder)
}
