# Supplementary Fig. 4 | Visual motor response in fish water, 25 July 2024
# In RStudio, open this file and click Source. If needed, run once:
# install.packages("openxlsx")
#
# Inputs: tracking/Light_intensity.xlsx and three experiment folders containing
# a plate map and unnormalized one-second records. The CSV alongside this file
# is optional and used for comparison only. Results go to a new output folder.

# 1. Read the three experiments ---------------------------------------------
s4_location <- function() {
  files <- unlist(lapply(rev(sys.frames()), function(f) {
    if (is.character(f$ofile) && length(f$ofile) == 1L) f$ofile
  }), use.names = FALSE)
  cmd <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  paths <- c(files, gsub("~+~", " ", sub("^--file=", "", cmd), fixed = TRUE))
  roots <- unique(c(dirname(as.character(paths)), getwd()))
  ok <- roots[file.exists(file.path(roots, "tracking", "Light_intensity.xlsx")) &
              file.exists(file.path(roots, "tracking", "Exp1", "Tracking.csv"))]
  if (!length(ok) && interactive()) {
    message("Select Light_intensity.xlsx in the extracted tracking folder.")
    f <- file.choose()
    if (basename(f) == "Light_intensity.xlsx") ok <- dirname(dirname(f))
  }
  if (!length(ok)) stop("Extract the full VMR_S4 folder first, then open VMR_S4.R and click Source.")
  normalizePath(ok[1], winslash = "/", mustWork = TRUE)
}

s4_read <- function(root) {
  raw <- function(...) file.path(root, "tracking", ...)
  wells <- paste0(rep(LETTERS[1:8], 12), rep(sprintf("%02d", 1:12), each = 8))
  used <- wells[substr(wells, 1, 1) %in% LETTERS[2:7]]
  bins <- c(1740:1799, 5340:5460)
  names_in_plot <- c(WT = "Gmc500", "19ins" = "Pde6b19ins", "20ins" = "Pde6b20ins")
  # Physical wells, in column-major order A01, B01, ..., H12.
  grid <- function(file, top) {
    tab <- openxlsx::read.xlsx(file, rows = top + 0:8, cols = 1:13, colNames = FALSE,
                              skipEmptyRows = FALSE, skipEmptyCols = FALSE)
    if (!identical(dim(tab), c(9L, 13L)) ||
        !identical(as.integer(unlist(tab[1,-1])), 1:12) ||
        !identical(tab[[1]][-1], LETTERS[1:8]))
      stop("Unexpected well grid in ", file)
    setNames(trimws(as.character(as.matrix(tab[-1,-1]))), wells)
  }
  intensity <- setNames(as.numeric(grid(raw("Light_intensity.xlsx"), 2L)), wells)
  stopifnot(length(intensity) == 96, all(is.finite(intensity)), min(intensity) > 0)
  read_experiment <- function(i) {
    path <- raw(paste0("Exp", i))
    codes <- grid(file.path(path, "Plate_scheme.xlsx"), 4L)
    if (!setequal(names(codes)[!is.na(codes) & nzchar(codes)], used) ||
        !all(codes[used] %in% names(names_in_plot)))
      stop("Check plate assignments in ", path)
    u <- read.csv(file.path(path, "Tracking.csv"), stringsAsFactors = FALSE,
                  colClasses = c("character", "integer", "numeric", "numeric"))
    stopifnot(identical(names(u), c("well","pn","distance_mm","lardur")),
              !anyNA(u), setequal(u$well, used), setequal(u$pn, bins),
              !anyDuplicated(u[c("well","pn")]), nrow(u) == length(used) * length(bins),
              all(is.finite(u$lardur)), all(is.finite(u$distance_mm)), all(u$distance_mm >= 0))
    data.frame(run = i, well = u$well, group = unname(names_in_plot[codes[u$well]]),
               pn = u$pn, lardur = u$lardur, lardist = u$distance_mm,
               well_light = unname(intensity[u$well]), stringsAsFactors = FALSE)
  }
  d <- do.call(rbind, lapply(1:3, read_experiment))
  stopifnot(nrow(d) == 39096L, nrow(unique(d[c("well","group","well_light")])) == length(used))
  d[order(d$run, d$pn, d$well), ]
}

# 2. Filter bins, then correct light intensity, plate and baseline ------------

s4_normalize <- function(d) {
  groups <- c("Gmc500", "Pde6b19ins", "Pde6b20ins")
  # Keep all valid bins for fitting, then apply the window completeness rules.
  keep <- d[d$lardur >= 0.9, ]
  dark <- keep[keep$pn >= 1740 & keep$pn <= 1799, ]
  off <- keep[keep$pn >= 5340 & keep$pn <= 5460, ]
  off$second <- off$pn - 5400L
  before <- off$second < 0L

  # Light. Pre-off values use a separate fit by genotype. From 0 s onward
  # the reference is that genotype's mean in the dark before light-on.
  fits <- data.frame(group = groups, intercept = NA_real_, light_slope = NA_real_,
                     dark_mean_mm = NA_real_, stringsAsFactors = FALSE)
  off$reference_mm <- NA_real_
  for (i in seq_along(groups)) {
    g <- groups[i]
    pre <- before & off$group == g
    model <- lm(lardist ~ well_light, data = off[pre, ])
    co <- unname(coef(model))
    dark_mean <- mean(dark$lardist[dark$group == g])
    fits[i, 2:4] <- c(co, dark_mean)
    off$reference_mm[pre] <- co[1L] + co[2L] * off$well_light[pre]
    off$reference_mm[!before & off$group == g] <- dark_mean
  }
  residual <- off$lardist - off$reference_mm
  shift_light <- abs(min(residual[before]))
  off$light_mm <- residual + shift_light

  # Batch. Subtract the fitted mean for each genotype and plate, then apply
  # the same offset to all plates. Each plate contains different larvae.
  off$run_mean_mm <- ave(off$light_mm, off$group, off$run, FUN = mean)
  residual <- off$light_mm - off$run_mean_mm
  shift_run <- abs(min(residual))
  off$batch_mm <- residual + shift_run

  # Baseline. Align the three pre-off group means to their unweighted mean.
  base <- tapply(off$batch_mm[before], off$group[before], mean)
  common <- mean(base)
  off$normalized_mm <- off$batch_mm - as.numeric(base[off$group]) + common
  final <- tapply(off$normalized_mm[before], off$group[before], mean)
  stopifnot(all(is.finite(off$normalized_mm)), max(abs(final - common)) < 1e-10)
  fits$light_shift_mm <- shift_light
  fits$run_shift_mm <- shift_run
  fits$pre_baseline_mm <- as.numeric(base[groups])
  fits$common_baseline_mm <- common
  list(off = off, fits = fits)
}

# 3. Select complete windows, compute curves and run tests ------------------
s4_curves <- function(mat, ids, by_run = FALSE) {
  groups <- c("Gmc500", "Pde6b19ins", "Pde6b20ins")
  runs <- if (by_run) sort(unique(ids$run)) else 0L
  ans <- list()
  for (run in runs) for (g in groups) {
    rows <- ids$group == g & (!by_run | ids$run == run)
    x <- mat[rows, , drop = FALSE]
    n <- colSums(!is.na(x))
    summary <- data.frame(group = g, second = as.integer(colnames(x)),
                          n = n, mean_mm = colMeans(x, na.rm = TRUE),
                          sem_mm = apply(x, 2L, sd, na.rm = TRUE) / sqrt(n),
                          stringsAsFactors = FALSE)
    if (by_run) summary <- data.frame(run = run, summary)
    ans[[length(ans) + 1L]] <- summary
  }
  out <- do.call(rbind, ans)
  rownames(out) <- NULL
  out
}

s4_analyse <- function(root) {
  d <- s4_read(root)
  fit <- s4_normalize(d)
  off <- fit$off
  ids <- unique(d[c("run", "well", "group")])
  ids <- ids[order(ids$run, ids$well), ]
  rownames(ids) <- NULL
  keys <- function(x) paste(x$run, x$well, sep = "_")
  row_id <- match(keys(off), keys(ids))
  mat <- matrix(NA_real_, nrow(ids), 121L, dimnames = list(keys(ids), as.character(-60:60)))
  mat[cbind(row_id, off$second + 61L)] <- off$normalized_mm
  count <- function(s) rowSums(!is.na(mat[, as.character(s), drop = FALSE]))
  status <- data.frame(ids, n_1_10 = count(1:10), n_11_60 = count(11:60),
                       n_pre = count(-60:-1))
  early <- status$n_1_10 == 10L
  late <- early & status$n_11_60 == 50L
  status$curve_and_early_boxes <- early
  status$late_box <- late
  status$missing_seconds <- apply(is.na(mat), 1L, function(x)
    paste(colnames(mat)[x], collapse = ","))
  off$curve_and_early_boxes <- early[row_id]
  off$late_box <- late[row_id]
  plotted <- off[off$curve_and_early_boxes, c("run","well","group","second","normalized_mm")]
  wide <- mat[early, , drop = FALSE]
  fish <- ids[early, ]
  list_data <- list(fits = fit$fits, eligibility = status, normalization = off,
                    plot_data = plotted, curves = s4_curves(wide, fish),
                    curves_by_run = s4_curves(wide, fish, TRUE))
  c(list_data, s4_statistics(wide, fish))
}


# Supplementary Fig. 4. Each row is a larva, each column a one-second bin.
# Uses only the packages supplied with R.
s4_statistics <- function(wide, ids) {
  groups <- c("Gmc500", "Pde6b19ins", "Pde6b20ins")
  windows <- list(1:3, 4:10, 11:60)
  pairs <- matrix(c(1L, 2L, 1L, 3L, 2L, 3L), ncol = 2L, byrow = TRUE)
  stopifnot(is.matrix(wide), is.numeric(wide), nrow(wide) == nrow(ids),
            all(as.character(-60:60) %in% colnames(wide)),
            !anyDuplicated(colnames(wide)), !any(is.infinite(wide)),
            !anyNA(wide[, as.character(1:10), drop = FALSE]))
  fish <- data.frame(run = as.integer(ids$run), well = as.character(ids$well),
                     group = as.character(ids$group), stringsAsFactors = FALSE)
  stopifnot(!anyNA(fish), !anyDuplicated(fish[c("run", "well")]),
            setequal(fish$group, groups))
  rownames(fish) <- NULL

  label <- function(p) {
    ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "ns")))
  }

  # Equal-weight Schafer-Strimmer shrinkage, as in corpcor::cov.shrink.
  # The targets are the median variance and zero off-diagonal correlation.
  shrink_cov <- function(x) {
    n <- nrow(x)
    p <- ncol(x)
    centered <- sweep(x, 2L, colMeans(x), "-")
    sq <- centered^2
    v <- colSums(sq) / (n - 1)
    if (any(v <= 0)) stop("A time bin has no within-group variation.")
    m2 <- colMeans(sq)
    spread <- sum((m2 - median(m2))^2)
    noise <- sum(sweep(sq, 2L, m2, "-")^2) / (n * (n - 1))
    alpha <- if (spread > 0) min(1, noise / spread) else 1
    variances <- (1 - alpha) * v + alpha * median(v)

    z <- sweep(centered, 2L, sqrt(v), "/")
    cross <- crossprod(z)
    off <- row(cross) != col(cross)
    energy <- sum((cross[off] / n)^2)
    fourth <- sum(crossprod(z^2)[off]) / n
    beta <- if (energy > 0) min(1, max(0, (fourth / energy - 1) / (n - 1))) else 1
    correlations <- (1 - beta) * cross / (n - 1) + beta * diag(p)
    correlations * sqrt(outer(variances, variances))
  }

  # Hotelling::hotelling.test with var.equal = FALSE, shrinkage = TRUE,
  # perm = FALSE. The F reference distribution is approximate.
  profile_test <- function(x, y) {
    nx <- nrow(x)
    ny <- nrow(y)
    p <- ncol(x)
    stopifnot(p == ncol(y), nx + ny - 1 > p, nx > 1, ny > 1)
    a <- shrink_cov(x) / nx
    b <- shrink_cov(y) / ny
    delta <- colMeans(x) - colMeans(y)
    t2 <- as.numeric(crossprod(delta, solve(a + b, delta)))
    tr_term <- function(v) sum(diag(v %*% v)) + sum(diag(v))^2
    df2 <- tr_term(a + b) / (tr_term(a) / (nx - 1) + tr_term(b) / (ny - 1))
    f_stat <- t2 * (nx + ny - p - 1) / (p * (nx + ny - 2))
    data.frame(T2 = t2, F = f_stat, df1 = p, df2 = df2,
               raw_p = pf(f_stat, p, df2, lower.tail = FALSE))
  }

  boxes <- intervals <- omnibus <- dunn <- profiles <- list()
  for (w in seq_along(windows)) {
    seconds <- windows[[w]]
    lo <- min(seconds)
    hi <- max(seconds)
    window <- sprintf("%d-%d s", lo, hi)
    block <- wide[, as.character(seconds), drop = FALSE]
    keep <- complete.cases(block)
    # Partial windows remain missing. Never fill a missing time bin with zero.
    y <- rowMeans(block, na.rm = FALSE)
    y[!keep] <- NA_real_
    fish[[sprintf("mean_%d_%d_mm", lo, hi)]] <- y
    take <- lapply(groups, function(g) keep & fish$group == g)
    values <- lapply(take, function(idx) y[idx])
    ns <- lengths(values)
    for (i in seq_along(groups)) {
      x <- sort(unname(values[[i]]))
      n <- length(x)
      q <- quantile(x, c(0.25, 0.5, 0.75), type = 7L, names = FALSE)
      pad <- 1.5 * (q[3] - q[1])
      key <- data.frame(window = window, group = groups[i], n = n,
                        stringsAsFactors = FALSE)
      boxes[[length(boxes) + 1L]] <- data.frame(
        key, mean = mean(x), sd = sd(x), q1 = q[1], median = q[2], q3 = q[3],
        whisker_min = min(x[x >= q[1] - pad]), whisker_max = max(x[x <= q[3] + pad]),
        min = min(x), max = max(x))

      # Distribution-free, equal-tailed 95% interval for the group median.
      k <- qbinom(0.025, n, 0.5)
      stopifnot(k >= 1L, pbinom(k - 1, n, 0.5) <= 0.025)
      intervals[[length(intervals) + 1L]] <- data.frame(
        key, median_mm = q[2], ci_low_mm = x[k], ci_high_mm = x[n - k + 1L],
        lower_rank = k, upper_rank = n - k + 1L)
    }

    kw <- kruskal.test(values)
    omnibus[[w]] <- data.frame(window = window, H = unname(kw$statistic),
                               df = unname(kw$parameter), raw_p = kw$p.value,
                               stringsAsFactors = FALSE)
    # Dunn's test uses all three groups' pooled ranks. Their sample variance
    # accounts for ties. Adjust the three two-sided tests within this window.
    ranks <- rank(unlist(values, use.names = FALSE), ties.method = "average")
    grp <- rep(seq_along(groups), times = ns)
    mean_rank <- vapply(seq_along(groups), function(i) mean(ranks[grp == i]), numeric(1))
    i <- pairs[, 1L]
    j <- pairs[, 2L]
    z <- (mean_rank[i] - mean_rank[j]) / sqrt(var(ranks) * (1 / ns[i] + 1 / ns[j]))
    raw <- 2 * pnorm(abs(z), lower.tail = FALSE)
    holm <- p.adjust(raw, method = "holm")
    keys <- data.frame(window = window, group1 = groups[i], group2 = groups[j],
                       n1 = ns[i], n2 = ns[j], stringsAsFactors = FALSE)
    dunn[[w]] <- data.frame(keys, z = z, raw_p = raw, holm_p = holm,
                            label = label(holm), stringsAsFactors = FALSE)
    # Compare the same larvae as in the boxes using their per-second vectors.
    for (r in seq_len(nrow(pairs))) {
      test <- profile_test(block[take[[i[r]]], , drop = FALSE],
                           block[take[[j[r]]], , drop = FALSE])
      profiles[[length(profiles) + 1L]] <- data.frame(keys[r, , drop = FALSE], test)
    }
  }
  bind <- function(rows) {
    out <- do.call(rbind, rows)
    rownames(out) <- NULL
    out
  }
  ht <- bind(profiles)
  # One medium. BH adjustment spans three windows per genotype pair.
  ht$bh_p <- ave(ht$raw_p, ht$group1, ht$group2,
                 FUN = function(p) p.adjust(p, method = "BH"))
  ht$label <- label(ht$bh_p)
  list(per_fish = fish, box_summary = bind(boxes), kruskal_wallis = bind(omnibus),
       dunn = bind(dunn), median_ci = bind(intervals), hotelling = ht)
}

# 4. Reproduce the original layout on A4 ----------------------------------
# Base R graphics. All coordinates use printer's points from the top left of A4.
draw_s4 <- function(out_dir, curves, per_fish, box_summary, dunn) {
  groups <- c("Gmc500", "Pde6b19ins", "Pde6b20ins")
  labels <- c("WT", "19ins", "20ins")
  colours <- c("#121212", "#D52C3A", "#009CB6")
  windows <- c("1-3 s", "4-10 s", "11-60 s")
  measures <- c("mean_1_3_mm", "mean_4_10_mm", "mean_11_60_mm")
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  prefix <- file.path(out_dir, "VMR_S4_BG")
  # R's PDF device uses integer points for its MediaBox.
  page <- c(0, 0, round(210 * 72 / 25.4), round(297 * 72 / 25.4))
  title <- "Light-off responses in gmc500 and two pde6b mutant lines"


  # Horizontal dot spacing is fixed in the layout appendix. The y coordinates,
  # box boundaries, curves, error bands and comparison labels all come from x.
  offsets <- function(win, d) {
    j <- dot_layout[[win]][[d$group[1L]]]
    stopifnot(length(j) == nrow(d), identical(order(d$run, d$well), seq_len(nrow(d))))
    j
  }
  series <- lapply(groups, function(g) {
    a <- curves[curves$group == g, , drop = FALSE]
    a <- a[order(a$second), , drop = FALSE]
    stopifnot(nrow(a) == 121L, all(a$second == -60:60),
              all(a$mean_mm - a$sem_mm > 0.6), all(a$mean_mm + a$sem_mm < 3.65))
    a
  })
  # R line widths are measured in units of 1/96 inch. Type sizes are points.
  ln <- function(x, y, x1, y1, width = 0.6, col = "#111111") {
    segments(x, y, x1, y1, col = col, lwd = width * 4/3, lend = "butt")
  }
  lab <- function(s, x, y, size = 8, bold = FALSE, angle = 0, col = "black") {
    text(x, y, labels = s, cex = size / 10, font = if (bold) 2L else 1L,
         col = col, srt = angle, adj = c(0.5, 0.5))
  }
  frame_pt <- function(x0, y0, x1, y1) {
    rect(x0, y0, x1, y1, border = "#111111", col = NA, lwd = 0.79 * 4/3)
  }
  bracket <- function(x0, x1, y, s) {
    ln(c(x0, x0, x1), c(y + 2.35, y, y), c(x0, x1, x1), c(y, y, y + 2.35), 0.57)
    lab(s, (x0 + x1) / 2, y - if (s == "ns") 5.2 else 3.85,
        if (s == "ns") 8 else 9, bold = TRUE)
  }
  bottom <- 505
  panel_a <- function() {
    xval <- function(t) 72 + (t + 60) * 180 / 120
    yval <- function(mm) bottom - (mm - 0.6) * (bottom - 347) / (3.65 - 0.6)
    lab("a", 47, 323.5, 12, TRUE)
    rect(c(72, 162), 328.5, c(162, 252), 343.5, col = c("white", "black"),
         border = "black", lwd = 0.8 * 4/3)
    lab("Light on", 117, 336, 8.5)
    lab("Light off", 207, 336, 8.5, col = "white")
    lab("Average displacement (mm)", 47.5, 426, 9, angle = 90)
    lab("Time (s)", 162, 528, 9)
    ticks <- seq(1, 3.5, by = 0.5)
    yy <- yval(ticks)
    ln(72, yy, 252, yy, 0.35, "#E0E0E0")
    ln(69.5, yy, 72, yy)
    lab(sprintf("%.1f", ticks), 61.7, yy)
    xx <- xval(c(seq(-50, -10, 10), seq(10, 50, 10)))
    ln(xx, 347, xx, bottom, 0.35, "#E6E6E6")
    dash <- seq(347, bottom, by = 2.7)
    ln(162, dash, 162, pmin(bottom, dash + 1.35), 0.54, "#828282")
    seconds <- seq(-60, 60, 20)
    ln(xval(seconds), bottom, xval(seconds), bottom + 2.6)
    lab(sub("-", "\u2013", as.character(seconds)), xval(seconds), bottom + 9)

    # Per-second means and shaded bands of +/- one SEM.
    for (i in seq_along(series)) {
      a <- series[[i]]
      t <- xval(a$second)
      polygon(c(t, rev(t)), yval(c(a$mean_mm - a$sem_mm, rev(a$mean_mm + a$sem_mm))),
              col = grDevices::adjustcolor(colours[i], alpha.f = 0.135), border = NA)
    }
    for (i in seq_along(series)) {
      a <- series[[i]]
      lines(xval(a$second), yval(a$mean_mm), col = colours[i], lwd = 0.91 * 4/3)
    }
    frame_pt(72, 347, 252, bottom)
  }

  panel_b <- function() {
    lefts <- c(298, 385, 472)
    yval <- function(mm) bottom - mm * (bottom - 365) / 5.65
    lab("b", 267, 323.5, 12, TRUE)
    lab("Average displacement (mm)", 267.5, 435, 9, angle = 90)
    lab("Time after light-off", 425, 528, 9)
    for (j in seq_along(windows)) {
      win <- windows[j]
      x <- lefts[j]
      centres <- x + c(15, 40, 65)
      lab(sub("-", "\u2013", win), x + 40, 324.5, 9, TRUE)
      if (j == 1L) {
        ln(x - 2.6, yval(0:5), x, yval(0:5), 0.65)
        lab(0:5, x - 9, yval(0:5))
      } else {
        ln(x, yval(1:5), x + 1.9, yval(1:5), 0.48)
      }
      # Brackets use the Holm-adjusted Dunn tests for the current window.
      for (pair in list(c(1L, 2L), c(2L, 3L), c(1L, 3L))) {
        i <- pair[1]
        k <- pair[2]
        take <- dunn$window == win & dunn$group1 == groups[i] & dunn$group2 == groups[k]
        stars <- as.character(dunn$label[take])
        stopifnot(length(stars) == 1L, stars %in% c("ns", "*", "**", "***"))
        bracket(centres[i], centres[k], if (k - i == 2L) 345 else 357, stars)
      }
      for (i in seq_along(groups)) {
        mid <- centres[i]
        col <- colours[i]
        use <- per_fish$group == groups[i] & is.finite(per_fish[[measures[j]]])
        larvae <- per_fish[use, , drop = FALSE]
        values <- larvae[[measures[j]]]
        box <- box_summary[box_summary$window == win & box_summary$group == groups[i], , drop = FALSE]
        stopifnot(nrow(box) == 1L, length(values) == box$n, all(values >= 0 & values <= 5.65),
                  abs(stats::median(values) - box$median) < 1e-9)
        symbols(mid + offsets(win, larvae), yval(values),
                circles = rep(sqrt(4.1) / 2, length(values)), inches = FALSE, add = TRUE,
                fg = NA, bg = grDevices::adjustcolor(col, alpha.f = 0.28))
        bounds <- yval(c(box$q1, box$q3))
        whiskers <- yval(c(box$whisker_min, box$whisker_max))
        ln(mid, bounds, mid, whiskers, 0.7, col)
        ln(mid - 3.9, whiskers, mid + 3.9, whiskers, 0.7, col)
        rect(mid - 7.5, bounds[1], mid + 7.5, bounds[2], border = col,
             col = grDevices::adjustcolor(col, alpha.f = 0.19), lwd = 0.83 * 4/3)
        ln(mid - 7.5, yval(box$median), mid + 7.5, yval(box$median), 1.26, col)
        ln(mid, bottom, mid, bottom + 2.6)
        lab(labels[i], mid, bottom + 9)
      }
      frame_pt(x, 365, x + 80, bottom)
    }
  }

  grDevices::pdf(paste0(prefix, "_A4.pdf"), width = page[3] / 72, height = page[4] / 72,
                 paper = "special", family = "Helvetica", encoding = "WinAnsi.enc",
                 pointsize = 10, version = "1.4", useDingbats = FALSE, bg = "white", title = title)
  on.exit(grDevices::dev.off(), add = TRUE)
  par(mar = rep(0, 4), oma = rep(0, 4), lend = "butt", ljoin = "round", xpd = NA)
  plot.new()
  plot.window(xlim = page[c(1, 3)], ylim = page[c(4, 2)], xaxs = "i", yaxs = "i")
  panel_a()
  panel_b()
  invisible(NULL)
}

# Arrange comparisons in the order used by the two Excel sheets.
s4_tables <- function(x) {
  h <- x$hotelling
  d <- x$dunn
  keys <- c("window", "group1", "group2", "n1", "n2")
  stopifnot(identical(h[keys], d[keys]))
  names_display <- c(Gmc500 = "WT", Pde6b19ins = "19ins", Pde6b20ins = "20ins")
  nm <- function(v) unname(names_display[v])
  comparison <- data.frame(
    window = h$window, comparison = paste(nm(h$group1), "vs", nm(h$group2)),
    n1 = h$n1, n2 = h$n2,
    Hotelling_raw_P = h$raw_p, Hotelling_BH_P = h$bh_p, Hotelling_label = h$label,
    Dunn_raw_P = d$raw_p, Dunn_Holm_P = d$holm_p, Boxplot_label = d$label,
    stringsAsFactors = FALSE)
  ci <- x$median_ci
  description <- data.frame(
    medium = "Fish water", window = ci$window, group = nm(ci$group), n = ci$n,
    median_mm = ci$median_mm, CI95_lower_mm = ci$ci_low_mm,
    CI95_upper_mm = ci$ci_high_mm, stringsAsFactors = FALSE)
  pairs <- c("WT vs 19ins", "19ins vs 20ins", "WT vs 20ins")
  windows <- c("1-3 s", "4-10 s", "11-60 s")
  comparison <- comparison[order(match(comparison$window, windows),
                                 match(comparison$comparison, pairs)), ]
  rownames(comparison) <- NULL
  list(Comparison = comparison, Description = description)
}

# 5. Consolidate the statistical results in one workbook ---------------------
s4_excel <- function(x, tables, path) {
  wb <- openxlsx::createWorkbook(creator = "VMR")
  openxlsx::modifyBaseFont(wb, fontName = "Arial", fontSize = 10)
  heading <- openxlsx::createStyle(textDecoration = "bold", halign = "center", valign = "center",
    wrapText = TRUE, border = "bottom", borderColour = "#525A60")
  title <- openxlsx::createStyle(textDecoration = "bold", fontSize = 11, valign = "center",
    border = "bottom", borderColour = "#52616D", fontColour = "#203746")
  note <- openxlsx::createStyle(textDecoration = "italic", fontColour = "#404A50",
    wrapText = TRUE, valign = "center")
  rule <- openxlsx::createStyle(border = "bottom", borderColour = "#B9C2C8")
  center <- openxlsx::createStyle(halign = "center")
  pformat <- "[<0.0001]0.000E+00;0.000000"
  tab <- function(name, widths, freeze = 1L, long = FALSE) {
    openxlsx::addWorksheet(wb, name, gridLines = FALSE)
    openxlsx::setColWidths(wb, name, seq_along(widths), widths)
    openxlsx::freezePane(wb, name, firstActiveRow = freeze + 1L)
    openxlsx::pageSetup(wb, name, orientation = if (length(widths) > 8L) "landscape" else "portrait",
                        paperSize = 9, fitToWidth = 1, fitToHeight = if (long) 0 else 1,
                        printTitleRows = if (long) seq_len(freeze) else NULL)
    name
  }
  style <- function(rows, cols, st) {
    if (is.character(st)) st <- openxlsx::createStyle(numFmt = st)
    openxlsx::addStyle(wb, sh, st, rows, cols, gridExpand = TRUE, stack = TRUE)
  }
  put <- function(row, col, data) {
    openxlsx::writeData(wb, sh, data, startRow = row, startCol = col,
                        colNames = FALSE, rowNames = FALSE, keepNA = FALSE)
  }
  span <- function(row, cols, label, st = title, height = 23) {
    if (length(cols) > 1) openxlsx::mergeCells(wb, sh, cols = cols, rows = row)
    put(row, min(cols), label)
    style(row, cols, st)
    openxlsx::setRowHeights(wb, sh, row, height)
  }
  block <- function(row, headings, data, ends = integer()) {
    stopifnot(length(headings) == ncol(data))
    put(row, 1, t(headings))
    style(row, seq_along(headings), heading)
    openxlsx::setRowHeights(wb, sh, row, 30)
    put(row + 1, 1, data)
    style(unique(c(row + ends, row + nrow(data))), seq_along(headings), rule)
  }
  names_short <- c(Gmc500 = "WT", Pde6b19ins = "19ins", Pde6b20ins = "20ins")
  short <- function(v) unname(names_short[v])
  window <- function(v) sub("-", "\u2013", v, fixed = TRUE)
  tnames <- window(x$kruskal_wallis$window)
  comp <- tables$Comparison
  sh <- tab("Comparison", c(14,20,rep(c(13,6),6)), 2L)
  for (k in 1:2) {
    adj <- k == 1L
    r <- if (adj) 1L else 8L
    span(r, 1:2, if (adj) "Supplementary Fig. 4" else "Pairwise comparisons")
    span(r, 3:8, if (adj) "Hotelling\u2019s T\u00b2 test (BH-adjusted P)" else "Hotelling\u2019s T\u00b2 test (raw P)")
    span(r, 9:14, if (adj) "Dunn\u2019s test (Holm-adjusted P)" else "Dunn\u2019s test (raw P)")
    span(r+1, 1, "Medium", heading)
    span(r+1, 2, "Comparison", heading)
    span(r+2, 1, "Fish water", center, 17)
    put(r+2, 2, sub(" vs ", " vs. ", comp$comparison[1:3]))
    for (w in 1:3) {
      z <- comp[3*(w-1) + 1:3, ]
      for (test in 1:2) {
        col <- 2*w + 1L + 6L*(test-1L)
        span(r+1, col:(col+1L), tnames[w], heading)
        if (adj) {
          put(r+2, col, if (test == 1) z$Hotelling_BH_P else z$Dunn_Holm_P)
          put(r+2, col+1, if (test == 1) z$Hotelling_label else z$Boxplot_label)
          style((r+2):(r+4), col+1, center)
        } else {
          put(r+2, col, if (test == 1) z$Hotelling_raw_P else z$Dunn_raw_P)
          for (u in (r+2):(r+4)) openxlsx::mergeCells(wb, sh, cols = col:(col+1L), rows = u)
          style((r+2):(r+4), col:(col+1L), center)
        }
        style((r+2):(r+4), col, pformat)
      }
    }
    style(r+4, 1:14, rule)
  }
  span(6, 1:14, "Box plot labels use Holm-adjusted Dunn P values.  * P < 0.05,  ** P < 0.01,  *** P < 0.001.  ns indicates P \u2265 0.05.", note)
  span(14, 1:2, "Kruskal\u2013Wallis test")
  for (i in 1:3) {
    col <- 4*i - 1L
    span(14, col:(col+3L), tnames[i], heading)
    span(14+i, 1:2, c("H","Degrees of freedom","Raw P")[i], center, 17)
    for (j in 1:3) span(14+j, col:(col+3L), x$kruskal_wallis[[j+1L]][i], center, 17)
  }
  style(15, 3:14, "0.0000")
  style(17, 3:14, pformat)
  style(17, 1:14, rule)
  span(19, 1:14, "Hotelling\u2019s T\u00b2 compares per-second profiles. Benjamini\u2013Hochberg adjustment covers three windows for each genotype pair.", note)
  span(20, 1:14, "Kruskal\u2013Wallis compares all three groups. Holm adjustment covers the three two-sided Dunn tests in each window.", note)
  span(21, 1:14, "The 11\u201360 s profile comparison is exploratory. It uses 50 time points and a shrinkage estimate of covariance.", note)

  sh <- tab("Description", c(15,16,19,14,15,15,15))
  q <- tables$Description
  q$group[q$group == "WT"] <- "WT (gmc500)"
  q$window <- window(q$window)
  block(1, c("Medium","Time window","Group","Sample size\n(n)","Median\n(mm)",
             "95% CI lower\n(mm)","95% CI upper\n(mm)"), q, c(3,6))
  style(2:10, 1:4, center)
  style(2:10, 5:7, "0.0000")
  span(12, 1:7, "Each larva contributes one value per window, the mean of its normalized 1-s displacements.", note, 30)
  span(13, 1:7, "The 95% confidence intervals for medians use binomial order statistics. Larvae are pooled across three plates.", note, 30)
  span(14, 1:7, "Early windows require all ten bins at 1\u201310 s. Late comparisons also require all 50 bins at 11\u201360 s.", note, 30)

  sh <- tab("Box plots", c(14,14,8,rep(12,9)))
  b <- x$box_summary
  b$group <- short(b$group)
  b$window <- window(b$window)
  block(1, c("Window", "Group", "n", "Mean", "SD", "Q1", "Median", "Q3", "Lower\nwhisker",
             "Upper\nwhisker","Minimum","Maximum"), b, c(3,6))
  style(2:10, 1:3, center)
  style(2:10, 4:12, "0.0000")
  span(12, 1:12, "All distances are in mm per 1-s bin. Whiskers extend to the most extreme values within 1.5 interquartile ranges of the box.", note, 28)

  sh <- tab("Pairwise", c(14,12,12,8,8,11,13,13,10,11,13,13,10))
  stopifnot(identical(x$hotelling[1:5], x$dunn[1:5]))
  vals <- cbind(x$dunn, x$hotelling[c("T2","raw_p","bh_p","label")])
  vals$group1 <- short(vals$group1)
  vals$group2 <- short(vals$group2)
  vals$window <- window(vals$window)
  block(1, c("Window","Group 1","Group 2","n1","n2","Dunn\nz","Dunn\nRaw P",
             "Dunn\nHolm P","Box plot\nlabel","Hotelling\nT\u00b2","Hotelling\nRaw P",
             "Hotelling\nBH P","Profile\nlabel"), vals, c(3,6))
  style(2:10, 1:5, center)
  style(2:10, c(6,10), "0.0000")
  style(2:10, c(7,8,11,12), pformat)
  style(2:10, c(9,13), center)
  span(12, 1:13, "n1 and n2 count larvae with complete records in Group 1 and Group 2. Only Dunn labels appear on the box plots.", note, 28)

  sh <- tab("Larvae", c(14,12,17,18,18,18), long = TRUE)
  larvae <- x$per_fish
  larvae$group <- short(larvae$group)
  block(1, c("Experiment","Well","Group",paste0(tnames, "\n(mm)")), larvae,
        which(diff(larvae$run) != 0))
  style(2:(1+nrow(larvae)), 1:3, center)
  style(2:(1+nrow(larvae)), 4:6, "0.0000")
  span(3+nrow(larvae), 1:6, "Blank cells indicate incomplete windows. Each larva is identified by experiment and well.", note, 30)

  sh <- tab("Curves", c(16,16,14,18,18), long = TRUE)
  curves <- x$curves
  curves$group <- short(curves$group)
  block(1, c("Group","Time (s)","n","Mean (mm)","SEM (mm)"), curves, c(121,242))
  style(2:(1+nrow(curves)), 1:3, center)
  style(2:(1+nrow(curves)), 4:5, "0.0000")

  sh <- tab("Tracking QC", c(14,10,13,13,14,13,16,13,46), long = TRUE)
  e <- x$eligibility
  e$group <- short(e$group)
  e$curve_and_early_boxes <- ifelse(e$curve_and_early_boxes, "Yes", "No")
  e$late_box <- ifelse(e$late_box, "Yes", "No")
  block(1, c("Experiment","Well","Group","Valid bins\n1\u201310 s","Valid bins\n11\u201360 s",
             "Valid bins\n\u221260 to \u22121 s","Curve and\nearly boxes","Late box",
             "Missing seconds relative to light-off"), e, c(72,144))
  style(2:(1+nrow(e)), 1:8, center)
  style(2:(1+nrow(e)), 9, openxlsx::createStyle(wrapText = TRUE, valign = "center"))
  long <- which(nchar(e$missing_seconds) > 38)
  if (length(long)) openxlsx::setRowHeights(wb, sh, long + 1, 17 * ceiling(nchar(e$missing_seconds[long])/37))
  span(3+nrow(e), 1:9, "Light-off occurs at 0 s. All valid bins contribute to normalization before the two completeness checks.", note, 27)
  # These sheets contain no drawings. Remove unused links left by openxlsx.
  wb$worksheets_rels <- lapply(wb$worksheets_rels, function(rels)
    rels[!grepl("relationships/(drawing|vmlDrawing)", rels)])
  openxlsx::saveWorkbook(wb, path, overwrite = FALSE)
}

# Layout appendix | horizontal offsets in points, ordered by experiment and well.
# These fixed x offsets reproduce the archived scatter positions exactly.
# They do not contain measured values or affect any test.
dot_layout <- list(
  "1-3 s" = list(
    Gmc500 = c(
      4.543926155234, -2.600775984987, -5.590722565799, -1.677753470832, 2.407225454101,
      -0.4704328943584, 0.9852692902474, 6.052641187214, -3.885233721222, 6.749742316868,
      1.50793769587, 6.203388453517, -1.130626872129, 2.595522210119, 4.944283058506,
      -2.929164373793, -2.253676609505, -5.598201496075, -2.932121674777, -2.803288877856,
      2.646237509034, -1.570357480079, 0.01248486304084, 3.498740937623, 3.676132673766,
      -1.449727608678, -2.130793790074, 2.729019005557, 0.8623298935484, 1.629573979456,
      2.94038305808, -4.458057570862, -2.703955301796, 5.626770518684, 1.97778022964,
      -1.86919579258, 4.965572103805, -2.412800616993, 1.686177697513, 2.583271620377,
      1.294091833303, 4.029421372361, 6.453723078064, 0.3166882790389, 0.8850429345933,
      1.230818751951, -1.785314945194, 1.305034622204, -1.15930725726, 2.099050438418,
      -1.529137629874, -4.041905365243, 0.9501695891352, -1.589694465504, 5.407616309834,
      -0.4926467457283, 2.398637611, -0.1488647808624, -6.727862011988, 2.12265149724,
      -3.544426762499, -1.014397322614, 2.974949159101, 5.026923257127, -0.3670527915692,
      -4.323137917056, 1.760454311538, 4.300892482096, -0.451473453682, 5.845436367919,
      -0.3421190048714, 6.484452982637, 0.4712567525328, 5.838979539967, 5.725225993583,
      -5.499286609827, -1.290827393453, 6.591576281611, 0.6125920365951, 3.942137616391,
      4.581034895807, -6.073130301567, 0.5024298492151, -3.484171173189, -0.4070448757759,
      -0.04228659125568, -1.073964362327),
    Pde6b19ins = c(
      -1.257599070351, -3.870615854299, -6.489288095772, -0.05988916927625, -0.1798947449657,
      -2.714104335701, -3.692494054529, -2.321633670823, 0.7826978122034, 4.801370919991,
      2.606000741004, -5.067938945547, 2.746743356927, -3.172643203919, -0.8171190828447,
      -5.518497733235, -3.363539425362, -6.45369903903, -1.044351627777, -3.043842325028,
      0.7341329731085, -3.759160833981, -6.228400977761, 5.914272074055, -2.991671701572,
      1.201335919368, 6.16380207331, -1.431179595324, 1.453885833321, -5.163958598872,
      5.492174657208, -1.068636847457, -1.520713008621, -0.2234988074202, -1.174841232101,
      6.075751211384, -4.815857742426, -6.416866498898, -2.631633080408, -1.935495228178,
      0.42656828652, 0.4092712222314, -2.971687893213, 0.0635493348896, 1.007579393272,
      0.6253802560962, 5.108042977309, 1.029357090265, 0.6392045093326, 1.073561100288,
      -5.195545475489, -3.966561282636, -4.473064810748, 3.080090815953, -1.382188353848,
      5.266531369142, 2.74207879517, -4.967101478606, 5.171612827112, 0.2134982945229,
      4.578759442866, 2.229402731158, 6.524534839076, 2.802620311125, -3.898482707592,
      -3.154652924853, -3.662902631853, 6.158669281739, -3.06916474816, -2.419861324402,
      -1.107220023607, -6.173179579402, -6.059019076282, -2.91003976298, -4.790781455054,
      -5.795784623723, -5.534902856653, 3.843742995557, 4.373576798629, 5.727013015782,
      3.182360840219, 2.899703149035, -2.834278965753, 5.156089700894, 0.8035427200611,
      0.6147206007548, 4.099432124018, -2.181072725503),
    Pde6b20ins = c(
      3.932027208517, -3.984735330417, -4.52369351854, -1.081008198316, 3.436571565423,
      4.327709218283, 5.666714164473, 1.038092826806, 1.081299630958, -4.343298762549,
      3.225082917641, 5.074579112209, -2.258227594424, -3.673448259926, 4.506087235938,
      4.390789589824, -2.831535062925, 3.155053210533, -5.219182245392, -4.50501897375,
      -2.363105424993, 1.385633415556, -2.70040760041, -4.32679216586, 6.449347969108,
      5.070286067711, -0.9474201142494, 2.583760947235, 3.14920832984, 5.225261993746,
      6.512268521661, 6.530437451384, 0.3732552135321, 5.989353297683, -3.717710335368)),
  "4-10 s" = list(
    Gmc500 = c(
      -6.732181808937, 3.412878213391, 2.904655060941, 2.770234385372, -1.561841010907,
      0.6118041533641, -5.188424549225, -0.8128445416537, 1.193064692812, -3.79789706293,
      -2.13803098512, 0.5197822855318, 5.774536475917, -0.8145450752536, -1.498926684488,
      -3.360197102538, 4.878358756319, -4.07480427833, 5.796419004593, 1.763428317273,
      -3.2598965732, 0.1204851617276, 5.390927066904, -6.428831107914, 6.544058364799,
      -1.012803226217, 1.987893402863, -6.085524967233, -3.164887796251, 1.650370212189,
      -2.985228182653, 5.433076602071, 4.142908390873, -2.219226328465, -0.5410499304747,
      3.681909547046, -1.837067291521, -6.245598877615, 5.274545460877, 6.333159976573,
      -0.9433158396286, 3.076392575367, -5.644506939674, -3.355430450514, -1.177992705735,
      4.645268574715, 1.611272363717, -0.0154452216005, -0.4131904465862, 3.197392769074,
      -5.738657149088, 2.604888108536, 5.335747938264, 1.926573060447, -1.608919969424,
      6.091217792753, 0.06147498102768, 5.398511430122, -2.229005287688, -1.050294704201,
      -1.412056074607, -4.108085999008, -4.370550173068, -0.8432590908225, 6.483991193735,
      1.471734813662, 6.742219433708, 4.377072372003, -6.086918731978, -0.3774252739451,
      2.078605288511, -1.663556886571, -2.818389078982, 0.03246797880212, 4.49536922749,
      4.545733649407, 2.74322098018, -2.38874856105, -0.9271073652916, 2.974604241884,
      6.634300322672, 5.414763175682, 4.724319432377, 0.549742638526, -0.5036307882962,
      0.5366528552573, 2.097514128741),
    Pde6b19ins = c(
      5.846308622842, -1.148136794151, -3.042713693419, -2.487524982723, -3.367434864281,
      6.656370663963, -5.616362305178, 4.369766451386, -2.708829710031, 6.183102058174,
      5.190179276285, 1.241361501994, 1.41731393655, -3.740103340615, 2.307990196416,
      5.98990364949, -1.149129084979, 4.531263029821, 3.946640293939, 2.817921873633,
      -3.613861730443, 1.476810023806, -0.6795457634546, -1.756148632137, 3.10969044458,
      -6.424106971626, 5.006026923385, 1.803405282306, 1.685761782196, -1.188291824785,
      4.198502462593, -5.188821527446, -1.756272798672, 1.947784102485, 1.207938119637,
      -5.046088012608, -4.54420491406, 4.641199612853, 5.926322657945, -2.913499031993,
      -0.3442843284462, 3.321639527321, 5.284523375703, 1.801492867869, -3.441498483162,
      -3.80514541064, 0.8243040010653, -0.5936345458074, 0.7642656868664, 0.4465299742825,
      1.261390118497, 2.644298912605, -4.782183026413, 3.632835698585, -5.475333188852,
      -2.814677510444, 1.911203760118, 3.618487233629, -4.561243164094, 3.559632583414,
      1.293112038331, -0.1086349988102, 1.2263781281, -3.889631473856, 5.20475508392,
      -0.05836679994605, 4.254049088249, -6.249497455465, -1.055811261365, -1.918726755621,
      -0.0893073421287, 3.245491405613, -6.257366423536, 3.831255113024, 6.393594394891,
      2.344968641328, 2.350325011946, -2.618478145392, 6.621635060069, -1.023788979253,
      4.658989756798, 5.701800364969, -3.412269557254, 6.373265390955, 2.742398028681,
      -3.230156209414, -2.389493285102, 4.900232959621),
    Pde6b20ins = c(
      4.40599064823, 3.921422130574, -1.019197503398, -3.142917826573, -0.5726417321888,
      -5.04218337851, -2.328499452655, -5.229213198252, -1.772068352195, 3.939913358568,
      4.500296316118, -1.799415405811, 4.993803716467, -2.903790580982, 5.904592485352,
      -0.6818588342525, 4.109583928863, 1.367422018394, 1.489980994358, 3.38974256376,
      4.722189682911, -3.842934868382, 2.105268635828, -2.939972894392, -4.295982312056,
      -5.056529912156, 3.708950519479, -2.89607141512, -1.613424418375, 2.515920494704,
      -2.826530981964, -2.224957546929, -0.2853135557683, 5.761000209391, 6.257430482552)),
  "11-60 s" = list(
    Gmc500 = c(
      -1.893887513661, -5.503781633254, -1.686400420921, -6.138812164651, -0.9001337728252,
      -5.950956309848, -1.466149370924, 3.521973080973, 6.258825673612, 4.460816629521,
      1.791081633884, 1.107880788399, 2.949047930472, 3.406064346769, 0.9219182738129,
      3.892138563603, -4.241863216672, -3.80926014469, -0.9729066738302, 2.706556722134,
      -0.5328374081189, 2.870883267315, 3.725504148987, -4.638026220568, 4.79000154137,
      5.358952350769, 2.804355325463, 3.147631645933, 6.630303168537, 2.429848599572,
      4.995778405635, -5.265091084663, -5.041801735392, -1.936628654631, 1.004641781028,
      -5.301756436476, 1.501330652898, 0.3422634604144, 3.1382458446, -4.741291178053,
      -1.297265566004, 0.4476632444314, 2.685228948681, 4.180453108216, -0.8716103658355,
      -4.93071323597, -1.430764290477, -6.373219112707, -4.689780453112, -1.433086748448,
      -0.1304565386649, -6.727963672125, 1.628821669903, 1.976153425022, 0.2840764054306,
      -3.695521835491, 0.7194997496151, 4.743355352663, 2.433462298274, 4.916266248108,
      -2.283980350518, 1.590492692318, -3.475730263061, 4.306422069858, 6.650798795092,
      4.933016511369, -6.542788483685, 4.786471897964, -5.354999888897, -4.91184003559,
      4.193510010231, -4.249439318278, 1.987552400253, -1.786442779622, 2.35583508185,
      -5.677017953686, -6.154310919819, -4.577844747625),
    Pde6b19ins = c(
      2.924456188679, 4.503129619755, 2.309809213201, 4.138062151916, 5.366978342653,
      -6.152875109968, -3.14362960643, -2.575547910774, 1.085832468015, -0.628422178887,
      -5.933149845736, -1.529420303132, 0.663139867038, 0.1197155875349, -2.168298169499,
      6.538719512583, 6.00579305384, -3.224912239043, -1.157106329986, 3.533332842164,
      -4.920464640686, 0.6937919040826, -5.460955221386, -4.581515279504, 2.013324539041,
      -6.666693184213, 4.382552067031, 0.6668489048406, 2.446976475639, -5.675763260335,
      -1.013306560284, 0.1298535523555, 4.614126257812, 6.700101398563, 3.259296501829,
      -4.712083568654, 3.356618732066, 0.8914838378091, 3.180025153988, -3.044946098387,
      -4.55569658014, -5.118056311405, 4.641080721928, 2.580919224774, -5.960474445294,
      -4.479443455744, -3.852708575408, 0.1602010931417, -0.837831939078, -4.703673824077,
      1.082053454997, -1.991448979376, -3.542512124706, -4.704912412541, 3.778822465014,
      0.0005935883625972, -2.525739396994, 0.9848877024985, -4.769328436353, -3.508000658185,
      0.2243003122968, 3.440808367608, -2.162065887478, 4.183377218168, 2.94308480494,
      0.4528813800929, 1.611415451351, 2.379821674771, -4.141165179416, 1.400432342273,
      -2.019038904457, 1.667515685361, 6.18793077249, 5.090117891669, -2.8001536247,
      -0.3515981568207, 3.99796999314, -3.019439716921, -6.583026356523, -3.992201163731,
      0.9803470760981, 3.548782322997, 6.494198243853, -2.364272286955, -0.3398670815874,
      -6.508044109214),
    Pde6b20ins = c(
      -5.381667467402, -4.34306384737, 0.9550271508498, 5.542004312785, 0.0111908856656,
      -0.3867684140614, 6.724760871868, 1.241938124075, -5.178029820825, -5.233563212662,
      3.901438082177, -5.5200498809, 4.105198041982, 3.169771583022, 4.045267853721,
      3.777754033591, 5.799998636847, 6.573998822228, 1.883673494817, 2.981992026094,
      0.2131460368549, 4.778663619945, -0.1289487320786, -3.737021421016, 1.849543008628,
      -4.869221636062, -4.535259209706, 2.374588418086, 4.648418197787, 3.530569482923,
      -6.33232480793, 1.985365032653, 6.005311974077, -1.668027956107, -5.882575742263))
)

# Run the analysis ----------------------------------------------------------
run_s4 <- function(root = s4_location()) {
  force(root)
  if (!requireNamespace("openxlsx", quietly = TRUE))
    stop('First run install.packages("openxlsx") in the Console. Then click Source again.', call. = FALSE)
  old <- options(OutDec = ".", digits = 15)
  on.exit(options(old), add = TRUE)
  message("Reading three plates and normalizing valid tracking bins ...")
  x <- s4_analyse(root)
  tables <- s4_tables(x)
  stopifnot(nrow(x$eligibility) == 216L, nrow(x$per_fish) == 210L,
            sum(x$eligibility$late_box) == 199L, nrow(x$plot_data) == 25301L,
            all(tables$Description$n == c(87,88,35,87,88,35,78,86,35)),
            !anyNA(x$plot_data), sum(x$curves$n) == nrow(x$plot_data))
  # This comparison runs after computation. The reference never feeds a plot or test.
  ref <- file.path(root, "VMR_S4_data.csv")
  if (file.exists(ref)) {
    y <- read.csv(ref, stringsAsFactors = FALSE)
    key <- function(d) paste(d$run, d$well, d$group, d$second, sep = "|")
    a <- key(x$plot_data)
    b <- key(y)
    if (anyDuplicated(a) || anyDuplicated(b) || !setequal(a, b) ||
        !identical(names(y), names(x$plot_data)))
      stop("The plotted wells or seconds differ from the reference CSV. Check the input files.")
    delta <- max(abs(x$plot_data$normalized_mm - y$normalized_mm[match(a, b)]))
    if (!is.finite(delta) || delta >= 1e-10)
      stop("The normalized values differ from the reference CSV. Check the input files.")
    message(sprintf("PASS: 25,301 plotted records matched. Maximum difference %.3g mm.", delta))
  } else message("No reference CSV. Rebuilding the figure from tracking only.")

  folder <- file.path(root, "output")
  i <- 1L
  while (file.exists(folder)) {
    i <- i + 1L
    folder <- file.path(root, paste0("output_", i))
  }
  if (!dir.create(folder)) stop("Cannot create ", folder)
  write.csv(x$plot_data, file.path(folder, "VMR_S4_data.csv"),
            row.names = FALSE, na = "", fileEncoding = "UTF-8")
  draw_s4(folder, x$curves, x$per_fish, x$box_summary, x$dunn)
  s4_excel(x, tables, file.path(folder, "VMR_S4_results.xlsx"))
  print(tables$Description, digits = 5, row.names = FALSE)
  message("Saved in ", normalizePath(folder, winslash = "/"))
  invisible(c(x, tables))
}

VMR_S4_results <- run_s4()
