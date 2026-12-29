# Test the VMR workflow on three simulated larvae per group across three plates.
# Open this file in RStudio and click Source, or run Rscript run_example.R.
# The example refits all corrections. Its results are illustrative only.

local({
  # Find the two synthetic files relative to this script, including in RStudio.
  files <- unlist(lapply(rev(sys.frames()), function(f) {
    if (is.character(f$ofile) && length(f$ofile) == 1L) f$ofile
  }), use.names = FALSE)
  args <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  paths <- c(files, gsub("~+~", " ", sub("^--file=", "", args), fixed = TRUE))
  roots <- unique(c(dirname(as.character(paths)), getwd()))
  ok <- roots[file.exists(file.path(roots, "synthetic_data", "Figure7_synthetic.csv")) &
              file.exists(file.path(roots, "synthetic_data", "VMR_S4_synthetic.csv"))]
  if (!length(ok)) stop("Keep run_example.R and the synthetic_data folder together.")
  root <- normalizePath(ok[1], winslash = "/")
  source(file.path(root, "generate_synthetic.R"), local = TRUE)
  generated <- make_synthetic()
  read_sample <- function(file, expected) {
    d <- read.csv(file.path(root, "synthetic_data", file), stringsAsFactors = FALSE,
                  na.strings = c("", "NA"))
    # Check every input against the seeded generator, including artificial IDs.
    if (!isTRUE(all.equal(d, expected, check.attributes = FALSE, tolerance = 1e-11)) ||
        !identical(names(d), names(expected)) || !all(d$data_type == "SYNTHETIC") ||
        !all(grepl("^SIM[0-9]{3}$", d$well))) stop("Synthetic input mismatch: ", file)
    bins <- c(1740:1799, 5340:5460)
    d$id <- paste(d$series, d$plate, d$well, sep = "_")
    stopifnot(!anyDuplicated(d[c("id", "pn")]), all(d$pn %in% bins),
              all(table(d$id) == length(bins)), all(d$plate %in% 1:3),
              all(is.finite(d$well_light)), all(d$well_light > 0),
              all(is.na(d$lardur) == (d$series == "ART")))
    d
  }
  data <- rbind(read_sample("Figure7_synthetic.csv", generated$Figure7),
                read_sample("VMR_S4_synthetic.csv", generated$VMR_S4))
  plot_groups <- list("17-AAG" = c("WT", "Mut", "2 uM"),
                      "DHA" = c("WT", "Mut", "0.125 uM"),
                      "ART" = c("WT", "Mut", "50 uM"),
                      "fish-water" = c("WT", "19ins", "20ins"))
  stopifnot(setequal(unique(data$series), names(plot_groups)))

  # The sample includes three distinct fish per group across all three runs.
  sample_fish <- unique(data[c("id", "series", "group", "plate", "well")])
  sample_counts <- with(sample_fish, table(interaction(series, group, drop = TRUE), plate))
  if (anyDuplicated(sample_fish$id) || nrow(sample_counts) != 14L ||
      ncol(sample_counts) != 3L || any(sample_counts != 1L)) {
    stop("Expected three simulated larvae per group across three plates. Check both synthetic CSV files.")
  }

  # Load a small set of definitions from the original scripts. Their full-data
  # entry points require the complete inputs and are deliberately not invoked.
  load_definitions <- function(file, wanted, wrapped = FALSE) {
    env <- new.env(parent = environment(load_definitions))
    code <- parse(file.path(root, "full_analysis", file), encoding = "UTF-8")
    if (wrapped) code <- as.list(code[[1]][[2]])[-1L]  # local({ ... })
    for (expr in code) {
      if (is.call(expr) && identical(expr[[1]], as.name("<-")) &&
          is.symbol(expr[[2]]) && as.character(expr[[2]]) %in% wanted)
        eval(expr, envir = env)
    }
    if (!all(wanted %in% ls(env))) stop("Required definitions missing in ", file)
    env
  }
  fg <- load_definitions("Figure7.R", c("drugs", "doses", "groups", "pairs_ij",
                                       "plate_codes", "rebuild", "dunn_test"), TRUE)
  s4 <- load_definitions("VMR_S4.R", c("s4_normalize", "s4_curves"))
  # Give the original analysis functions synthetic CSV inputs instead of plates.
  fg$intensity <- with(sample_fish, setNames(data$well_light[match(well, data$well)], well))
  fg$read_run <- function(k, b) {
    x <- data[data$series == fg$drugs[k] & data$plate == b, ]
    g <- match(x$group, sub("\u00b5", "u", fg$plate_codes[[k]]))
    stopifnot(!anyNA(g))
    data.frame(batch = b, well = x$well, g = g, pn = x$pn,
               mm = x$distance_mm, duration = x$lardur)
  }
  normalize <- function(x) {
    series <- unique(x$series)
    if (series == "fish-water") {
      coding <- c(WT = "Gmc500", "19ins" = "Pde6b19ins", "20ins" = "Pde6b20ins")
      raw <- data.frame(run = x$plate, well = x$well, group = unname(coding[x$group]),
                        pn = x$pn, lardur = x$lardur, lardist = x$distance_mm,
                        well_light = x$well_light)
      y <- s4$s4_normalize(raw)$off
    } else {
      y <- fg$rebuild(match(series, fg$drugs))
    }
    m <- match(y$well, x$well)
    stopifnot(!anyNA(m))
    data.frame(id = x$id[m], series = series, plate = x$plate[m], well = y$well,
               group = x$group[m], second = y$second, normalized_mm = y$normalized_mm)
  }

  compare_groups <- function(y, group, groups) {
    g <- factor(group, levels = groups)
    n <- as.numeric(table(g))
    stopifnot(all(n == 3L))
    tests <- fg$dunn_test(split(y, g))
    i <- fg$pairs_ij[, 1]
    j <- fg$pairs_ij[, 2]
    data.frame(kw_p = kruskal.test(y, g)$p.value,
               group1 = groups[i], group2 = groups[j], n1 = n[i], n2 = n[j],
               dunn_p = tests$p_raw, dunn_holm_p = tests$p_holm)
  }

  analyse <- function(series) {
    groups <- plot_groups[[series]]
    water <- series == "fish-water"
    span <- if (water) -60:60 else -30:30
    late_end <- if (water) 60L else 20L
    windows <- list(1:3, 4:10, 11:late_end)
    d <- normalize(data[data$series == series, ])
    d <- d[d$group %in% groups & d$second %in% span, ]
    fish <- unique(d[c("id", "series", "plate", "well", "group")])
    mat <- matrix(NA_real_, nrow(fish), length(span),
                  dimnames = list(fish$id, as.character(span)))
    mat[cbind(match(d$id, fish$id), match(d$second, span))] <- d$normalized_mm
    # Require all seconds from 1 to 10. Later missing bins affect only the late window.
    keep <- complete.cases(mat[, as.character(1:10), drop = FALSE])
    mat <- mat[keep, , drop = FALSE]
    fish <- fish[keep, , drop = FALSE]
    points <- d[d$id %in% fish$id,
                c("series", "plate", "well", "group", "second", "normalized_mm")]
    message(series, ": ", nrow(fish), " larvae eligible for the response curves.")

    curves <- do.call(rbind, lapply(groups, function(g) {
      m <- mat[fish$group == g, , drop = FALSE]
      n <- colSums(!is.na(m))
      stopifnot(all(n >= 2))
      data.frame(series = series, group = g, second = span, n = n,
                 mean_mm = colMeans(m, na.rm = TRUE),
                 sem_mm = apply(m, 2, sd, na.rm = TRUE) / sqrt(n))
    }))
    if (water) {
      labels <- c(WT = "Gmc500", "19ins" = "Pde6b19ins", "20ins" = "Pde6b20ins")
      ids <- data.frame(group = unname(labels[fish$group]), run = fish$plate)
      original <- s4$s4_curves(mat, ids)
      stopifnot(all(curves$n == original$n), all(curves$second == original$second),
                all(abs(curves$mean_mm - original$mean_mm) < 1e-10),
                all(abs(curves$sem_mm - original$sem_mm) < 1e-10))
    }
    means <- tests <- list()
    for (i in seq_along(windows)) {
      s <- windows[[i]]
      label <- sprintf("%d-%d s", min(s), max(s))
      y <- rowMeans(mat[, as.character(s), drop = FALSE])
      good <- is.finite(y)
      means[[i]] <- data.frame(fish[, -1], window = label, mean_mm = y)
      tests[[i]] <- data.frame(series = series, window = label,
                               compare_groups(y[good], fish$group[good], groups))
    }
    peaks <- NULL
    if (!water) {
      peak_block <- mat[, as.character(0:12), drop = FALSE]
      first <- apply(peak_block, 1L, which.max)
      peaks <- data.frame(fish[, -1], peak_s = first - 1L,
                          peak_mm = peak_block[cbind(seq_len(nrow(fish)), first)])
    }
    list(normalized = points, curves = curves, window_means = do.call(rbind, means),
         rank_tests = do.call(rbind, tests), peaks = peaks)
  }
  results <- lapply(names(plot_groups), analyse)

  # Check the supplied test case before creating any files.
  for (i in seq_along(results)) {
    r <- results[[i]]
    window_n <- with(r$window_means, table(group, window))
    stopifnot(identical(dim(window_n), c(3L, 3L)), all(window_n == 3L),
              all(is.finite(r$window_means$mean_mm)),
              all(is.finite(r$normalized$normalized_mm)),
              all(is.finite(r$curves$mean_mm)), all(is.finite(r$curves$sem_mm)),
              nrow(r$rank_tests) == 9L,
              all(r$rank_tests$dunn_holm_p >= 0 & r$rank_tests$dunn_holm_p <= 1))
    if (names(plot_groups)[i] != "fish-water") {
      stopifnot(nrow(r$peaks) == 9L, all(r$peaks$peak_s %in% 0:12),
                all(is.finite(r$peaks$peak_mm)))
    }
  }

  # Show mean displacement with a shaded band of one SEM on either side.
  draw_curves <- function(path) {
    pdf(path, width = 11, height = 7.5, useDingbats = FALSE)
    on.exit(dev.off(), add = TRUE)
    par(mfrow = c(2, 2), mar = c(4.1, 4.5, 2.3, 1.2), oma = c(0.2, 0.1, 2.8, 0.1),
        las = 1, bty = "l", mgp = c(2.6, 0.8, 0), family = "sans")
    colors <- c("#242424", "#BF3C37", "#007F95")
    for (i in seq_along(results)) {
      d <- results[[i]]$curves
      series <- names(plot_groups)[i]
      groups <- plot_groups[[i]]
      title <- if (series == "fish-water") "Supplementary Figure 4   |   Fish water" else
        paste("Figure 7   |  ", series)
      top <- max(d$mean_mm + d$sem_mm)
      bottom <- min(0, d$mean_mm - d$sem_mm)
      plot(range(d$second), c(bottom, top + 0.24 * (top - bottom)), type = "n",
           main = title, xlab = "Time from light-off (s)", ylab = "Displacement (mm)")
      abline(v = 0, col = "gray55", lty = 2)
      for (j in seq_along(groups)) {
        z <- d[d$group == groups[j], ]
        polygon(c(z$second, rev(z$second)),
                c(z$mean_mm - z$sem_mm, rev(z$mean_mm + z$sem_mm)),
                border = NA, col = adjustcolor(colors[j], alpha.f = 0.14))
        lines(z$second, z$mean_mm, col = colors[j], lwd = 1.35)
      }
      labels <- groups
      if (series != "fish-water") labels[3] <- paste("Mut +", series, groups[3])
      legend("topleft", legend = labels, col = colors, lwd = 2, horiz = TRUE,
             bty = "n", cex = 0.78)
    }
    mtext("SYNTHETIC DATA ONLY   |   Mean +/- SEM   |   Light-off at 0 s",
          side = 3, outer = TRUE, line = 0.7, font = 2, cex = 1.03)
  }

  out <- file.path(root, "synthetic_output")
  run <- 1L
  while (file.exists(out)) {
    run <- run + 1L
    out <- file.path(root, paste0("synthetic_output_", run))
  }
  if (!dir.create(out)) stop("Cannot create ", out)
  for (item in names(results[[1]])) {
    rows <- do.call(rbind, lapply(results, function(x) x[[item]]))
    write.csv(data.frame(data_type = "SYNTHETIC", rows), file.path(out, paste0(item, ".csv")), row.names = FALSE, na = "")
  }
  draw_curves(file.path(out, "synthetic_curves.pdf"))
  expected <- c("synthetic_curves.pdf", "normalized.csv", "curves.csv",
                "window_means.csv", "rank_tests.csv", "peaks.csv")
  sizes <- file.size(file.path(out, expected))
  stopifnot(all(is.finite(sizes)), all(sizes > 0))
  message("PASS - synthetic analysis completed")
  message("Three simulated larvae per group. Test outputs saved in ", out)
})
