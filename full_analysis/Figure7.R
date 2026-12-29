# Figure 7 | Light-off visual motor responses in larval zebrafish
# Extract the full folder. Open Figure7.R in RStudio and click Source.
# First run only, if needed: install.packages(c("openxlsx", "Hotelling", "corpcor"))
# Inputs: one light map, nine plate maps and nine tracking tables.
# The script checks the reconstruction against Figure7_data.csv before plotting.
# Outputs: output/Figure7_R.pdf and output/Figure7_results.xlsx.

local({
  # 1. Paths and experimental design -----------------------------------------
  files <- unlist(lapply(rev(sys.frames()), function(f) {
    if (is.character(f$ofile) && length(f$ofile) == 1L) f$ofile
  }), use.names = FALSE)
  cmd <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  paths <- c(files, gsub("~+~", " ", sub("^--file=", "", cmd), fixed = TRUE))
  roots <- unique(c(dirname(as.character(paths)), getwd()))
  ok <- roots[file.exists(file.path(roots, "tracking", "Light_intensity.xlsx")) &
              file.exists(file.path(roots, "Figure7_data.csv"))]
  if (!length(ok) && interactive()) {
    message("Select Figure7_data.csv from this extracted folder.")
    ok <- dirname(file.choose())
  }
  if (!length(ok)) stop("Please extract the full Figure7 folder first.")
  root <- normalizePath(ok[1], winslash = "/", mustWork = TRUE)
  required <- c("Hotelling", "corpcor", "openxlsx")
  missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) {
    stop('Run this in the RStudio Console first, then click Source again:\ninstall.packages(c("',
         paste(missing, collapse = '", "'), '"))', call. = FALSE)
  }

  drugs <- c("17-AAG", "DHA", "ART")
  doses <- c(2, 0.125, 50)
  groups <- c("WT", "Mut", "Mut + drug")
  windows <- list(1:3, 4:10, 11:20)
  window_names <- c("1\u20133 s", "4\u201310 s", "11\u201320 s")
  value_cols <- c("mean_1_3", "mean_4_10", "mean_11_20")
  pairs_ij <- rbind(c(1L, 2L), c(2L, 3L), c(1L, 3L))
  times <- -30:30

  # 2. Read a physical plate and its unnormalized one-second records ---------
  input <- file.path(root, "Figure7_data.csv")
  raw <- function(...) file.path(root, "tracking", ...)
  light <- openxlsx::read.xlsx(raw("Light_intensity.xlsx"), rows = 3:10,
                               cols = 1:13, colNames = FALSE)
  wells <- paste0(rep(LETTERS[1:8], 12), rep(sprintf("%02d", 1:12), each = 8))
  intensity <- setNames(as.numeric(as.matrix(light[, -1])), wells)
  stopifnot(identical(light[[1]], LETTERS[1:8]), length(intensity) == 96,
            all(is.finite(intensity)), min(intensity) > 0)
  plate_codes <- list(c("WT", "Mut", "2 \u00b5M", "4 \u00b5M"),
                      c("WT", "Mut", "0.125 \u00b5M", "0.06 \u00b5M"),
                      c("WT", "Mut", "50 \u00b5M"))
  bins <- c(1740:1799, 5340:5460)
  read_run <- function(k, b) {
    path <- raw(drugs[k], paste0("Exp", b))
    plate <- openxlsx::read.xlsx(file.path(path, "Plate_scheme.xlsx"),
              sheet = "Plate", rows = 4:12, cols = 1:13, colNames = FALSE,
              skipEmptyRows = FALSE, skipEmptyCols = FALSE)
    stopifnot(identical(dim(plate), c(9L, 13L)),
              all(as.integer(unlist(plate[1, -1])) == 1:12),
              identical(plate[[1]][-1], LETTERS[1:8]))
    codes <- trimws(as.character(as.matrix(plate[-1, -1])))
    assigned <- !is.na(codes) & nzchar(codes)
    g <- setNames(match(codes, plate_codes[[k]]), wells)
    if (anyNA(g[assigned])) stop("Unrecognized well label in ", path)
    u <- read.csv(file.path(path, "Tracking.csv"), stringsAsFactors = FALSE,
                  colClasses = c("character", "integer", "numeric", "numeric"))
    stopifnot(identical(names(u), c("well", "pn", "distance_mm", "lardur")),
              setequal(u$well, wells[assigned]), all(u$pn %in% bins),
              !anyDuplicated(u[c("well", "pn")]), nrow(u) == sum(assigned) * length(bins))
    if (k == 3) stopifnot(all(is.na(u$lardur)), b != 1 || !"D02" %in% u$well)
    data.frame(batch = b, well = u$well, g = unname(g[u$well]), pn = u$pn,
               mm = u$distance_mm, duration = u$lardur)
  }

  # 3. Reconstruct the original normalization for one drug -------------------
  # The two extra doses enter the common shifts. They never enter the plots.
  # ART exports have no lardur field. ART Exp1 D02 was omitted before fitting.
  rebuild <- function(k) {
    d <- do.call(rbind, lapply(1:3, function(b) read_run(k, b)))
    d$id <- paste(d$batch, d$well, sep = "_")
    valid <- is.finite(d$mm) & d$mm >= 0
    if (k < 3) valid <- valid & is.finite(d$duration) & d$duration >= 0.9
    invalid <- d[!valid, ]
    d <- d[valid, ]
    d$light <- unname(intensity[d$well])
    # Dark reference (1740-1799) and pre-off light regression (-60 to -1 s).
    ref <- tapply(d$mm[d$pn < 1800], d$g[d$pn < 1800], mean)
    d <- d[d$pn >= 5340, ]
    d$second <- d$pn - 5400
    # Group-specific fits precede the final concentration and completeness filters.
    pieces <- lapply(split(d, d$g), function(v) {
      pre <- v$second < 0
      fit <- lm(mm ~ light, data = v[pre, ])
      v$res <- v$mm - unname(ref[as.character(v$g)])
      v$res[pre] <- residuals(fit)
      v
    })
    mu <- abs(min(unlist(lapply(pieces, function(v) v$res[v$second < 0]))))
    # Remove plate effects within each group and align pre-off baselines.
    d <- do.call(rbind, lapply(pieces, function(v) {
      v$lit <- v$res + mu
      v$resB <- residuals(lm(lit ~ factor(batch), data = v))
      v
    }))
    d$batch_mm <- d$resB + abs(min(d$resB))
    pre <- d$second < 0
    baseline <- tapply(d$batch_mm[pre], d$g[pre], mean)
    d$normalized_mm <- d$batch_mm - unname(baseline[as.character(d$g)]) + mean(baseline)
    stopifnot(all(is.finite(d$normalized_mm)))
    # Require all ten early bins. The later window is assessed independently.
    n <- table(d$id[d$second %in% 1:10])
    keep <- names(n[n == 10L])
    d <- d[d$id %in% keep & d$g <= 3 & abs(d$second) <= 30, ]
    missing <- invalid[invalid$id %in% d$id & abs(invalid$pn - 5400) <= 30, ]
    stopifnot(nrow(d) + nrow(missing) == 61L * length(unique(d$id)),
              all(missing$duration < .9))
    message(sprintf("%s: %d retained larvae, %d bins, %d failed duration checks in the plotted span",
                    drugs[k], length(unique(d$id)), nrow(d), nrow(missing)))
    data.frame(drug = drugs[k], dose = doses[k], batch = d$batch, well = d$well,
               group = groups[d$g], second = d$second, normalized_mm = d$normalized_mm)
  }
  # The target CSV is opened only after reconstructing all three arms.
  obs <- do.call(rbind, lapply(seq_along(drugs), rebuild))
  target <- read.csv(input, stringsAsFactors = FALSE)
  key <- function(x) do.call(paste, c(as.list(x[1:6]), list(sep = "|")))
  v <- key(obs)
  w <- key(target)
  stopifnot(identical(names(obs), names(target)), !anyDuplicated(v), !anyDuplicated(w),
            length(v) == 34902L, setequal(v, w))
  obs <- obs[match(w, v), ]
  delta <- abs(obs$normalized_mm - target$normalized_mm)
  stopifnot(all(is.finite(delta)), max(delta) < 1e-10)
  message(sprintf("PASS: %s normalized records. Maximum absolute difference %.4g mm.",
                  format(length(w), big.mark = ","), max(delta)))

  # 4. Per-larva values, box plots, peaks, rank and profile tests -------------
  # Matrix rows are individual larvae. Missing timestamps are not zeroes.
  load_data <- function(path) {
    d <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE,
                  colClasses = c("character", "numeric", "integer", "character",
                                 "character", "integer", "numeric"))
    stopifnot(identical(names(d), c("drug", "dose", "batch", "well", "group",
                                     "second", "normalized_mm")),
              nrow(d) == 34902L, !anyNA(d), all(is.finite(d$normalized_mm)),
              all(d$drug %in% drugs), all(d$group %in% groups),
              all(d$dose == doses[match(d$drug, drugs)]),
              all(d$batch %in% 1:3), all(d$second %in% times),
              all(grepl("^[A-H](0[1-9]|1[012])$", d$well)),
              !anyDuplicated(d[c("drug", "batch", "well", "second")]))
    id <- paste(d$drug, d$batch, d$well, sep = "_")
    meta <- unique(d[c("batch", "well", "group", "drug", "dose")])
    meta <- meta[order(match(meta$drug, drugs), meta$batch, meta$well), ]
    key <- paste(meta$drug, meta$batch, meta$well, sep = "_")
    stopifnot(!anyDuplicated(key), length(key) == 575L, !"ART_1_D02" %in% key,
              all(c("ART_2_D02", "ART_3_A03", "DHA_3_H05") %in% key))
    x <- matrix(NA_real_, nrow(meta), length(times),
                dimnames = list(key, as.character(times)))
    x[cbind(match(id, key), match(d$second, times))] <- d$normalized_mm
    stopifnot(all(complete.cases(x[, as.character(0:12)])),
              sum(complete.cases(x[, as.character(11:20)])) == 562L)
    rownames(meta) <- key
    list(meta = meta, x = x)
  }

  # Show all observations. Type 7 sample quartiles match the reference plot.
  box_stats <- function(y) {
    q <- unname(quantile(y, c(.25, .50, .75), type = 7))
    pad <- 1.5 * (q[3] - q[1])
    data.frame(n = length(y), mean = mean(y), sd = sd(y),
               q1 = q[1], median = q[2], q3 = q[3],
               lower_whisker = min(y[y >= q[1] - pad]),
               upper_whisker = max(y[y <= q[3] + pad]),
               min = min(y), max = max(y))
  }

  # All three groups contribute to the pooled ranks. Their sample rank variance
  # incorporates ties. Adjust the three two-sided contrasts per drug and window.
  dunn_test <- function(scores) {
    n <- lengths(scores)
    r <- rank(unlist(scores, use.names = FALSE), ties.method = "average")
    mr <- as.numeric(tapply(r, rep(1:3, n), mean))
    i <- pairs_ij[, 1]
    j <- pairs_ij[, 2]
    z <- (mr[i] - mr[j]) / sqrt(var(r) * (1 / n[i] + 1 / n[j]))
    p <- 2 * pnorm(-abs(z))
    ph <- p.adjust(p, method = "holm")
    lab <- ifelse(ph < .001, "***", ifelse(ph < .01, "**", ifelse(ph < .05, "*", "ns")))
    data.frame(z = z, p_raw = p, p_holm = ph, label = lab, stringsAsFactors = FALSE)
  }

  profile_test <- function(mats) {
    ans <- lapply(seq_len(nrow(pairs_ij)), function(k) {
      a <- mats[[pairs_ij[k, 1]]]
      b <- mats[[pairs_ij[k, 2]]]
      t2 <- Hotelling::hotelling.test(a, b, var.equal = FALSE,
                                      shrinkage = TRUE, perm = FALSE)
      data.frame(T2 = unname(t2$stats$statistic), p_raw = unname(t2$pval))
    })
    do.call(rbind, ans)
  }

  analyze_vmrs <- function(src, do_profiles) {
    fish <- src$meta
    x <- src$x
    peak_block <- x[, as.character(0:12), drop = FALSE]
    # which.max returns the first occurrence even when multiple seconds tie.
    first <- apply(peak_block, 1, which.max)
    fish$peak_s <- first - 1L
    fish$peak_mm <- peak_block[cbind(seq_len(nrow(fish)), first)]
    for (w in 1:3) {
      fish[[value_cols[w]]] <- rowMeans(x[, as.character(windows[[w]]), drop = FALSE],
                                        na.rm = FALSE)
    }
    curves <- boxes <- kw <- dunn <- hot <- list()
    for (k in seq_along(drugs)) {
      idx <- lapply(groups, function(g) which(fish$drug == drugs[k] & fish$group == g))
      for (a in 1:3) {
        v <- x[idx[[a]], , drop = FALSE]
        n <- colSums(!is.na(v))
        curves[[length(curves) + 1L]] <- data.frame(
          drug = drugs[k], dose = doses[k], group = groups[a], second = times, n = n,
          mean_mm = colMeans(v, na.rm = TRUE), sem_mm = apply(v, 2, sd, na.rm = TRUE) / sqrt(n))
      }
      for (w in 1:3) {
        m <- lapply(idx, function(ii) {
          sub <- x[ii, as.character(windows[[w]]), drop = FALSE]
          sub[complete.cases(sub), , drop = FALSE]
        })
        y <- lapply(m, rowMeans)
        n <- lengths(y)
        mu <- vapply(y, mean, numeric(1))
        key <- data.frame(drug = drugs[k], dose = doses[k], window = window_names[w],
                          stringsAsFactors = FALSE)
        for (a in 1:3) {
          boxes[[length(boxes) + 1L]] <- cbind(key, group = groups[a], box_stats(y[[a]]))
        }
        h <- kruskal.test(y)
        d <- dunn_test(y)
        kw[[length(kw) + 1L]] <- cbind(key, n_wt = n[1], n_mut = n[2], n_drug = n[3],
          mean_wt = mu[1], mean_mut = mu[2], mean_drug = mu[3], diff_mm = mu[3] - mu[2],
          H = unname(h$statistic), kw_p = h$p.value, wt_mut_p = d$p_holm[1],
          mut_drug_p = d$p_holm[2], wt_drug_p = d$p_holm[3])
        i <- pairs_ij[, 1]
        j <- pairs_ij[, 2]
        contrasts <- data.frame(drug = drugs[k], dose = doses[k], window = window_names[w],
                                g1 = groups[i], g2 = groups[j], n1 = n[i], n2 = n[j],
                                stringsAsFactors = FALSE)
        dunn[[length(dunn) + 1L]] <- cbind(contrasts, d)
        if (do_profiles) hot[[length(hot) + 1L]] <- cbind(contrasts, profile_test(m))
      }
    }
    results <- list(per_fish = fish, curves = do.call(rbind, curves),
                    box_statistics = do.call(rbind, boxes), summary = do.call(rbind, kw),
                    dunn = do.call(rbind, dunn))
    if (do_profiles) {
      ht <- do.call(rbind, hot)
      family_id <- interaction(ht$g1, ht$g2, drop = TRUE)
      stopifnot(all(table(family_id) == 9L), nlevels(family_id) == 3L,
                !anyDuplicated(ht[c("drug", "window", "g1", "g2")]))
      # One BH family per contrast across 3 drugs x 3 windows, including 11-20 s.
      ht$p_BH9 <- ave(ht$p_raw, family_id, FUN = function(p) p.adjust(p, method = "BH"))
      results$hotelling <- ht
    }
    results
  }

  # Guard against accidental cohort changes or lost observations.
  validate_vmrs <- function(out) {
    early_n <- rbind(c(60,68,64), c(61,62,60), c(66,67,67))
    late_n  <- rbind(c(55,66,61), c(58,62,60), c(66,67,67))
    for (k in 1:3) for (w in 1:3) {
      s <- out$summary[3 * (k - 1) + w, ]
      n_expected <- if (w == 3) late_n[k, ] else early_n[k, ]
      stopifnot(s$drug == drugs[k], s$window == window_names[w],
                all(c(s$n_wt, s$n_mut, s$n_drug) == n_expected))
    }
    stopifnot(nrow(out$curves) == 549, sum(out$curves$n) == 34902,
              nrow(out$box_statistics) == 27, nrow(out$dunn) == 27,
              all(out$dunn$p_holm >= out$dunn$p_raw),
              all(out$dunn$p_holm <= 1))
    if (!is.null(out$hotelling)) {
      stopifnot(nrow(out$hotelling) == 27, all(out$hotelling$p_BH9 >= out$hotelling$p_raw),
                all(out$hotelling$p_BH9 <= 1))
    }
  }


  # 5. Original Figure 7 plotting functions ---------------------------------
  # Vector graphics. Coordinates are in points from the upper left of the page.
  # One fixed jitter sequence spreads boxplot points horizontally only.
  cols <- c("#000000", "#D52224", "#199CB6")
  alpha <- function(col, opacity) adjustcolor(col, alpha.f = opacity)
  lab <- function(x, y, s, size, bold = FALSE, rot = 0, align = .5, color = "black") {
    text(x, y, labels = s, cex = size / 12, adj = c(align, .5), font = if (bold) 2 else 1,
         srt = rot, col = color)
  }
  stroke <- function(x, y, X, Y, color = "black", width = 1, type = 1) {
    segments(x, y, X, Y, col = color, lwd = width / .75, lty = type, lend = "butt")
  }
  frame_rect <- function(x, y, X, Y, fill = NA, color = "black", width = 1.2) {
    rect(x, y, X, Y, col = fill, border = color, lwd = width / .75)
  }
  dots <- function(x, y, color, diameter) {
    # x and y use the same physical unit, so a polygon is circular in print.
    symbols(x, y, circles = rep(diameter / 2, length(x)), inches = FALSE,
            fg = NA, bg = color, add = TRUE)
  }
  axes <- function(left, top, right, bottom, xr, yr, xt, yt, xtext, ytext,
                   grid = FALSE, ylab_x = left - 37) {
    M <- function(v) left + (v - xr[1]) * (right - left) / diff(xr)
    N <- function(v) bottom - (v - yr[1]) * (bottom - top) / diff(yr)
    if (grid) {
      stroke(M(xt), top, M(xt), bottom, "#E7E9EA", .62)
      stroke(left, N(yt), right, N(yt), "#E7E9EA", .62)
    }
    stroke(M(xt), bottom, M(xt), bottom + 3.5)
    stroke(left - 3.5, N(yt), left, N(yt))
    lab(M(xt), bottom + 13, xt, 13.1)
    yl <- if (grid && any(yt != round(yt))) sprintf("%.1f", yt) else as.character(yt)
    lab(left - 7, N(yt), yl, 13.1, align = 1)
    lab((left + right) / 2, bottom + 33, xtext, 15)
    lab(ylab_x, (top + bottom) / 2, ytext, 15, rot = 90)
    list(x = M, y = N)
  }

  draw_curve <- function(k, y0, data) {
    z <- data$curves[data$curves$drug == drugs[k], ]
    extent <- range(z$mean_mm + z$sem_mm, z$mean_mm - z$sem_mm)
    yt <- list(seq(1.5, 3, .5), 2:4, seq(.5, 2.5, .5))[[k]]
    yr <- range(yt, extent + c(-.028, .028) * diff(extent))
    left <- 59
    right <- 303
    top <- y0 + 27
    bot <- y0 + 201
    ax <- axes(left, top, right, bot, c(-30,30), yr, seq(-30,30,10), yt,
               "Time (s)", "Average displacement (mm)", TRUE, 19)
    M <- ax$x
    N <- ax$y
    stroke(M(0), top, M(0), bot, "#7C858B", .8, "44")
    for (g in 1:3) {
      a <- z[z$group == groups[g], ]
      x <- M(a$second)
      polygon(c(x, rev(x)), N(c(a$mean_mm + a$sem_mm, rev(a$mean_mm - a$sem_mm))),
              col = alpha(cols[g], .15), border = NA)
    }
    for (g in 1:3) {
      a <- z[z$group == groups[g], ]
      lines(M(a$second), N(a$mean_mm), col = cols[g], lwd = 1.45 / .75, ljoin = "round")
    }
    frame_rect(left, top, right, bot)
    frame_rect(left, top - 21, M(0), top - 5, "white", width = 1)
    frame_rect(M(0), top - 21, right, top - 5, "black", width = 1)
    lab(M(-15), top - 13, "Light on", 12)
    lab(M(15), top - 13, "Light off", 12, color = "white")
  }

  # Normal-reference data ellipse for individual observations, not a mean CI.
  data_ellipse <- function(pts) {
    theta <- seq(0, 2*pi, length.out = 52)
    unit <- cbind(cos(theta), sin(theta))
    radius <- sqrt(2 * qf(.95, 2, nrow(pts) - 1))
    sweep((unit * radius) %*% chol(cov(pts)), 2, colMeans(pts), "+")
  }
  draw_peaks <- function(k, y0, data) {
    f <- data$per_fish[data$per_fish$drug == drugs[k], ]
    pts <- lapply(groups, function(g) as.matrix(f[f$group == g, c("peak_s", "peak_mm")]))
    ell <- lapply(pts, data_ellipse)
    bounds <- do.call(rbind, c(pts, ell))
    xr <- extendrange(bounds[,1], f = .05)
    yr <- extendrange(bounds[,2], f = .05)
    ax <- axes(640, y0 + 8, 888, y0 + 201, xr, yr, seq(0, 12, 2),
               seq(0, yr[2], 4), "Time to peak (s)", "Peak displacement (mm)", FALSE, 605)
    M <- ax$x
    N <- ax$y
    for (g in 1:3) {
      z <- pts[[g]]
      dots(M(z[,1]), N(z[,2]), alpha(cols[g], .55), sqrt(14))
      lines(M(ell[[g]][,1]), N(ell[[g]][,2]), col = cols[g], lwd = 1.4 / .75)
    }
    for (g in 1:3) {
      z <- pts[[g]]
      for (sec in unique(z[,1])) {
        avg <- mean(z[z[,1] == sec, 2])
        polygon(M(sec) + c(0,2,0,-2), N(avg) + c(-3.5,0,3.5,0), col = cols[g], border = NA)
      }
    }
    frame_rect(640, y0 + 8, 888, y0 + 201)
  }


  draw_boxes <- function(k, y0, data) {
    left <- 365
    right <- 579
    top <- y0 + 47
    bot <- y0 + 201
    centers <- c(0, 4.47, 8.94)
    M <- function(x) left + (x + 1.93) * (right - left) / 12.8
    yt <- c(0,2,4,6)
    split <- (k == 2)
    if (split) {
      # No observations or whiskers fall in the omitted range on panel E.
      N <- function(y) ifelse(y <= 6.4, bot - y * 116 / 6.4,
                              top + 31 - (y - 7.12) * 31 / (16.9 - 7.12))
      yt <- c(yt, 8, 12, 16)
    } else {
      limits <- if (k == 1) c(0,6.22) else c(-.10,6.55)
      N <- function(y) bot - (y - limits[1]) * (bot - top) / diff(limits)
    }
    for (x in c(left, right)) {
      if (split) {
        stroke(x, top, x, top + 31)
        stroke(x, top + 38, x, bot)
        stroke(x - 3.5, top + c(33,40), x + 3.5, top + c(29,36))
      } else stroke(x, top, x, bot)
    }
    stroke(left, top, right, top)
    stroke(left, bot, right, bot)
    for (xx in M(centers[1:2]+4.47/2)) {
      if (split) {
        stroke(xx, top, xx, top + 31, "#D5DADE", .8)
        stroke(xx, top + 38, xx, bot, "#D5DADE", .8)
      } else stroke(xx, top, xx, bot, "#D5DADE", .8)
    }
    stroke(left - 3, N(yt), left, N(yt), width = .9)
    lab(left - 6, N(yt), yt, 10.9, align = 1)
    lab(332, y0 + 116, "Average displacement (mm)", 12.35, rot = 90)
    lab(M(centers), bot + 12.5, window_names, 11.5)
    lab((left + right) / 2, bot + 31, "Time after light-off", 13)
    f <- data$per_fish[data$per_fish$drug == drugs[k], ]
    b <- data$box_statistics[data$box_statistics$drug == drugs[k], ]
    d <- data$dunn[data$dunn$drug == drugs[k], ]
    for (w in 1:3) {
      cen <- centers[w]
      for (g in 1:3) {
        a <- b[b$window == window_names[w] & b$group == groups[g], ]
        v <- f[f$group == groups[g], value_cols[w]]
        v <- v[is.finite(v)]
        stopifnot(nrow(a) == 1L, length(v) == a$n, all(N(v) >= top & N(v) <= bot))
        if (split) stopifnot(all(v < 6.4 | v > 7.12), a$upper_whisker < 6.4)
        cx <- cen + (g - 2) * .966
        x <- M(cx)
        xs <- M(cx + runif(length(v), -.259, .259))
        color <- cols[g]
        upper <- split & v > 7.12
        dots(xs[!upper], N(v[!upper]), alpha(color, if (g == 1) .29 else .36), sqrt(7.95))
        if (any(upper)) dots(xs[upper], N(v[upper]), alpha(color, .58), sqrt(10))
        ycap <- N(c(a$lower_whisker, a$upper_whisker))
        stroke(x, ycap, x, N(c(a$q1,a$q3)), color, .92)
        stroke(M(cx - .1565), ycap, M(cx + .1565), ycap, color, .94)
        frame_rect(M(cx - .313), N(a$q1), M(cx + .313), N(a$q3),
                   alpha(color, if (g == 1) .18 else .22), color, 1.04)
        stroke(M(cx - .313), N(a$median), M(cx + .313), N(a$median), color, 1.74)
      }
      # Brackets map to WT vs Mut, Mut vs treated, and WT vs treated.
      for (j in 1:3) {
        z <- d[d$window == window_names[w] & d$g1 == groups[pairs_ij[j,1]] &
               d$g2 == groups[pairs_ij[j,2]], ]
        stopifnot(nrow(z) == 1L)
        x1 <- M(cen + c(-.966,.082,-.966)[j])
        x2 <- M(cen + c(-.082,.966,.966)[j])
        y <- y0 + c(39,39,22.2)[j]
        lines(c(x1,x1,x2,x2), y + c(3.6,0,0,3.6), col = "#262626", lwd = .86 / .75)
        lab((x1+x2)/2, y - if (z$label == "ns") 6.4 else 4.5,
            z$label, if (z$label == "ns") 9.4 else 11.1, bold = TRUE)
      }
    }
  }

  draw_figure <- function(data, path) {
    pdf(path, width = 904/72, height = 945/72, paper = "special", pointsize = 12,
        family = "Helvetica", encoding = "WinAnsi.enc", useDingbats = FALSE,
        title = "Figure 7. Light-off visual motor responses", bg = "white")
    on.exit(dev.off())
    par(mar = rep(0,4), xaxs = "i", yaxs = "i", xpd = NA, family = "Helvetica")
    plot.new()
    plot.window(xlim = c(0,904), ylim = c(945,0))
    set.seed(3700)
    for (k in 1:3) {
      y <- 21 + 299 * (k - 1)
      lab(c(11,325,597), y, LETTERS[3*(k-1) + 1:3], 22, TRUE, align = 0)
      title <- paste0(drugs[k], " (", doses[k], " \u00b5M)")
      lab(174, y, title, 18, TRUE)
      for (j in 1:3) {
        xx <- c(351,407,466)[j]
        frame_rect(xx, y-3.7, xx+7.4, y+3.7, cols[j], NA)
        lab(xx+13, y, if (j == 3) paste("Mut +", drugs[k]) else groups[j], 13.35, align = 0)
      }
      draw_curve(k, y + 16, data)
      draw_boxes(k, y + 16, data)
      draw_peaks(k, y + 16, data)
    }
    lab(272,905,"Dunn\u2019s test with Holm correction for three comparisons per drug and time window.",12.5)
    lab(556,905,expression("ns  P" >= 0.05),12.5)
    lab(730,905,"* P < 0.05       ** P < 0.01       *** P < 0.001",12.5)
    lab(452,926,paste0("Curves show mean \u00b1 SEM. Each boxplot point represents one larva. ",
                       "Panel E uses a split y-axis. The 11\u201320 s window was exploratory."),12.2)
  }



  # 6. Summaries and all pairwise tests in a single Excel workbook -----------
  save_tables <- function(res, folder) {
    dest <- file.path(folder, "Figure7_results.xlsx")
    # Two-sided, distribution-free 95% CI for the group median. The bounds
    # are the kth smallest and kth largest observations. Under independence,
    # P[Bin(n, 0.5) <= k-1] <= 0.025. Ties can make the interval conservative.
    median_ci <- function(x) {
      x <- sort(x[!is.na(x)])
      n <- length(x)
      k <- qbinom(0.025, n, 0.5)
      stopifnot(k >= 1L, all(is.finite(x)), pbinom(k - 1L, n, 0.5) <= 0.025)
      c(lower = x[k], upper = x[n - k + 1L])
    }

    # Preserve the Figure 7 group order. Each larva is identified by drug,
    # batch and well. Missing window means stay missing in the source sheet.
    f <- res$per_fish
    f <- f[order(match(f$drug, drugs), match(f$group, groups), f$batch, f$well), ]
    ids <- c("drug", "dose", "group")
    fish <- f[c(ids, "batch", "well", "peak_s", "peak_mm", value_cols)]
    stopifnot(nrow(fish) == 575L, !anyDuplicated(fish[c("drug","batch","well")]),
              !anyNA(fish[c("peak_s","peak_mm")]), all(fish$peak_s %in% 0:12),
              all(colSums(!is.na(fish[value_cols])) == c(575L,575L,562L)))
    select_group <- function(key) {
      fish$drug == key$drug & fish$dose == key$dose & fish$group == key$group
    }

    # Individual 0-12 s maxima and first times of maximum come from Figure7.R.
    # Summarize both variables separately. No extra peak hypothesis tests.
    keys <- unique(fish[ids])
    stats_cols <- c("n", "mean", "sd", "q1", "median", "q3")
    peak_summary <- function(metric) {
      do.call(rbind, lapply(seq_len(nrow(keys)), function(i) {
        key <- keys[i, ]
        x <- fish[[metric]][select_group(key)]
        ci <- median_ci(x)
        cbind(key, box_stats(x)[stats_cols], lower = ci[1], upper = ci[2])
      }))
    }
    heights <- peak_summary("peak_mm")
    times <- peak_summary("peak_s")

    # Add the new CI to the exact box statistics used in panels B, E and H.
    b <- res$box_statistics
    ci <- t(vapply(seq_len(nrow(b)), function(i) {
      j <- match(b$window[i], window_names)
      x <- fish[[value_cols[j]]][select_group(b[i, ])]
      stopifnot(sum(!is.na(x)) == b$n[i], median(x, na.rm = TRUE) == b$median[i])
      median_ci(x)
    }, c(lower = 0, upper = 0)))
    key_cols <- c("drug", "dose", "window")
    boxes <- cbind(b[c(key_cols, "group", stats_cols)], ci, b[c("lower_whisker","upper_whisker")])

    # Table A shows all three groups. Table B retains the three adjusted Dunn
    # comparisons and the treated versus vehicle-mutant profile comparison.
    s <- res$summary
    same_order <- function(x) {
      stopifnot(nrow(x) == nrow(s), all(x$drug == s$drug), all(x$dose == s$dose),
                all(x$window == s$window))
      x
    }
    tab_a <- s[key_cols]
    for (g in groups) {
      z <- same_order(b[b$group == g, ])
      tab_a <- cbind(tab_a, z[c("n", "mean", "sd")])
    }
    h <- same_order(subset(res$hotelling, g1 == "Mut" & g2 == "Mut + drug"))
    stopifnot(all(h$n1 == s$n_mut), all(h$n2 == s$n_drug),
              isTRUE(all.equal(h$p_BH9, p.adjust(h$p_raw, "BH"), tolerance = 1e-12)))
    tab_b <- cbind(s[c(key_cols, "H", "kw_p", "wt_mut_p", "mut_drug_p", "wt_drug_p", "diff_mm")],
                   h[c("T2", "p_raw", "p_BH9")])

    # Excel layout. Numeric cells retain their precision, independent of the
    # number of decimal places displayed. All values are calculated in R.
    wb <- openxlsx::createWorkbook(creator = "Figure 7")
    openxlsx::modifyBaseFont(wb, fontSize = 10, fontName = "Arial")
    bold <- openxlsx::createStyle(textDecoration = "bold", valign = "center")
    title <- openxlsx::createStyle(fontSize = 14, textDecoration = "bold",
                                   border = "bottom", borderColour = "#555555", valign = "center")
    header <- openxlsx::createStyle(textDecoration = "bold", halign = "center",
                  valign = "center", wrapText = TRUE, border = "bottom", borderColour = "#606060")
    note <- openxlsx::createStyle(textDecoration = "italic", fontColour = "#404040",
                                  wrapText = TRUE, valign = "center")
    rule <- openxlsx::createStyle(border = "bottom", borderColour = "#C5C5C5")
    center <- openxlsx::createStyle(halign = "center")
    style <- function(sh, rows, cols, st) {
      openxlsx::addStyle(wb, sh, st, rows, cols, gridExpand = TRUE, stack = TRUE)
    }
    fmt <- function(sh, rows, cols, pattern) {
      style(sh, rows, cols, openxlsx::createStyle(numFmt = pattern))
    }
    span <- function(sh, row, cols, text, st = bold) {
      if (length(cols) > 1L) openxlsx::mergeCells(wb, sh, cols = cols, rows = row)
      openxlsx::writeData(wb, sh, text, startRow = row, startCol = min(cols), colNames = FALSE)
      style(sh, row, cols, st)
    }
    notes <- function(sh, row, last, lines) {
      for (i in seq_along(lines)) span(sh, row+i-1L, 2:last, lines[i], note)
      openxlsx::setRowHeights(wb, sh, row+seq_along(lines)-1L, 27)
    }
    new_sheet <- function(sh, label, widths, freeze = 6L) {
      openxlsx::addWorksheet(wb, sh, gridLines = FALSE)
      n <- length(widths) + 1L
      openxlsx::setColWidths(wb, sh, 1:n, c(2.8, widths))
      span(sh, 2, 2:n, label, title)
      span(sh, 3, 2:n, sh, note)
      openxlsx::setRowHeights(wb, sh, 1:4, c(6,25,16,6))
      openxlsx::freezePane(wb, sh, firstActiveRow = freeze+1L)
      openxlsx::pageSetup(wb, sh, orientation = "landscape", fitToWidth = 1,
                          fitToHeight = if (sh %in% c("Larvae", "Curves")) 0 else 1,
                          printTitleRows = if (sh %in% c("Larvae", "Curves")) 6 else NULL)
    }
    block <- function(sh, row, labels, values, breaks = integer()) {
      stopifnot(length(labels) == ncol(values))
      cols <- 2:(ncol(values)+1L)
      openxlsx::writeData(wb, sh, t(labels), startCol = 2, startRow = row, colNames = FALSE)
      style(sh, row, cols, header)
      openxlsx::setRowHeights(wb, sh, row, 30)
      openxlsx::writeData(wb, sh, values, startCol = 2, startRow = row+1L,
                          colNames = FALSE, rowNames = FALSE, keepNA = FALSE)
      rows <- row + seq_len(nrow(values))
      openxlsx::setRowHeights(wb, sh, rows, 14)
      style(sh, rows, 3, center)
      style(sh, unique(c(breaks, max(rows))), cols, rule)
    }

    dose <- "Dose (\u00b5M)"
    h1 <- c("Drug", dose, "Window")
    sh <- "Figure 7"
    new_sheet(sh, "Supplementary Table S4. Visual motor responses after light-off in zebrafish larvae",
              c(11,12,11,10,13,13,14,15,13,11,14,14), 7)
    span(sh, 5, 2:13, "A. Normalized displacement per 1-s interval (mm)")
    for (i in 1:3) span(sh, 6, (2:4)+3*i, groups[i], header)
    block(sh, 7, c(h1, rep(c("n","Mean","SD"),3)), tab_a, c(10,13))
    fmt(sh, 8:16, c(6,7,9,10,12,13), "0.000")
    span(sh, 18, 2:13, "B. Group comparisons after light-off")
    span(sh, 19, 5:6, "Kruskal\u2013Wallis", header)
    span(sh, 19, 7:9, "Dunn\u2019s test (Holm-adjusted P)", header)
    span(sh, 19, 11:13, "Hotelling\u2019s T\u00b2 (Mut vs. Mut + drug)", header)
    openxlsx::setRowHeights(wb, sh, c(5,6,18,19), c(19,18,19,24))
    block(sh, 20, c(h1, "H", "P", "WT vs. Mut", "Mut vs.\nMut + drug", "WT vs.\nMut + drug",
                    "\u0394 mean\n(mm)", "T\u00b2", "Raw P", "BH P"), tab_b, c(23,26))
    fmt(sh, 21:29, 5, "0.00")
    fmt(sh, 21:29, 10, "+0.000;-0.000;0.000")
    fmt(sh, 21:29, 11, "0.0000")
    fmt(sh, 21:29, c(6:9,12,13), "[<0.0001]0.00E+00;0.000000")
    notes(sh, 31, 13, c(
      "WT and Mut received vehicle. Mut + drug denotes mutants treated at the indicated dose.",
      "Each larva contributed its mean displacement in each complete window. The 11\u201320 s window was exploratory.",
      "n counts larvae with complete data. SD is the sample standard deviation. \u0394 mean is the treated minus vehicle mutant mean.",
      "Kruskal\u2013Wallis P values are unadjusted. Holm adjustment covered all three two-sided Dunn tests per drug and window.",
      "Hotelling\u2019s T\u00b2 compared per-second profiles. Benjamini\u2013Hochberg adjustment covered nine drug-window tests per group pair.",
      "Each drug included three batches. DHA used batches 1\u20133. ART excluded one vehicle-treated mutant (batch 1, D02)."))

    ci_note <- paste("Median CIs use binomial order statistics. They assume independent larvae",
                     "and do not account for batch clustering.")
    common <- c("n","Mean","SD","Q1","Median","Q3","Lower","Upper")
    sh <- "Box plots"
    new_sheet(sh, "Normalized displacement by time after light-off (mm)",
              c(11,12,11,16,6,10,9,9,10,9,10,10,10,10))
    span(sh, 5, 2:6, "Figure 7B, E and H")
    span(sh, 5, 7:8, "Mean and SD", header)
    span(sh, 5, 9:11, "Box limits and median", header)
    span(sh, 5, 12:13, "95% CI for median", header)
    span(sh, 5, 14:15, "Whiskers", header)
    openxlsx::setRowHeights(wb, sh, 5, 20)
    block(sh, 6, c(h1,"Group",common,"Lower","Upper"), boxes, seq(9,33,3))
    fmt(sh, 7:33, 7:15, "0.000")
    notes(sh, 35, 15, c(
      "Each point is one larva's mean normalized displacement per 1-s bin in a complete window.",
      "Boxes span Q1 to Q3. Whiskers extend to the most extreme values within 1.5 interquartile ranges of the box.",
      ci_note, "Group comparisons and adjusted P values appear on the Figure 7 sheet."))

    sh <- "Peaks"
    new_sheet(sh, "Peak displacement and time to peak after light-off",
              c(12,12,17,8,12,12,11,11,11,12,12))
    for (i in 1:2) {
      row <- c(5L,18L)[i]
      span(sh, row, 2:5, c("Peak height (mm)", "Time to peak (s)")[i])
      span(sh, row, 6:7, "Mean and SD", header)
      span(sh, row, 8:10, "Quartiles", header)
      span(sh, row, 11:12, "95% CI for median", header)
      openxlsx::setRowHeights(wb, sh, row, 20)
      block(sh, row+1L, c("Drug",dose,"Group",common), list(heights,times)[[i]], row+c(4,7))
      fmt(sh, row+(2:10), 6:12, c("0.000","0.00")[i])
    }
    notes(sh, 30, 12, c(
      "Peak height is the largest normalized displacement in a 1-s bin from 0 through 12 s (Figure 7C, F and I).",
      "Time to peak is the first second at which that maximum occurred. The Larvae sheet pairs height and time for each fish.",
      "Group medians are calculated separately for each measure. Peaks are limited to the specified search window.",
      ci_note, "Peak summaries are descriptive. No separate between-group tests were performed for these measures."))

    sh <- "Larvae"
    new_sheet(sh, "Source data for individual larvae", c(12,12,17,9,9,14,15,15,15,15))
    span(sh, 5, 2:11, "Peaks use 0\u201312 s. Each window gives mean displacement per 1-s bin. Blanks indicate incomplete windows.", note)
    openxlsx::setRowHeights(wb, sh, 5, 22)
    block(sh, 6, c("Drug", dose, "Group", "Batch", "Well", "Time to peak\n(s)", "Peak height\n(mm)",
                   paste0(window_names, "\n(mm)")), fish, 6+cumsum(heights$n))
    style(sh, 7:(6+nrow(fish)), 5:7, center)
    fmt(sh, 7:(6+nrow(fish)), 8:11, "0.0000")

    sh <- "Pairwise"
    new_sheet(sh, "Pairwise tests for Figure 7", c(11,12,11,15,15,6,6,10,12,12,8,11,12,12))
    stopifnot(identical(res$dunn[1:7], res$hotelling[1:7]))
    pairs <- cbind(res$dunn, res$hotelling[8:10])
    span(sh, 5, 2:8, "Groups and sample sizes")
    span(sh, 5, 9:12, "Dunn\u2019s test", header)
    span(sh, 5, 13:15, "Hotelling\u2019s T\u00b2", header)
    openxlsx::setRowHeights(wb, sh, 5, 20)
    block(sh, 6, c(h1, "Group 1", "Group 2", "n1", "n2", "z", "Raw P", "Holm P", "Label",
                   "T\u00b2", "Raw P", "BH P"), pairs, seq(9,33,3))
    fmt(sh, 7:33, c(9,13), "0.0000")
    fmt(sh, 7:33, c(10,11,14,15), "[<0.0001]0.00E+00;0.000000")
    style(sh, 7:33, 12, center)
    notes(sh, 35, 15, c(
      "n1 and n2 count larvae in groups 1 and 2 with complete records in the indicated window.",
      "Box plot labels use Holm-adjusted Dunn P values. * P < 0.05, ** P < 0.01, *** P < 0.001. ns indicates P \u2265 0.05.",
      "Hotelling tests compare per-second profiles. BH adjustment covers nine drug and window combinations per group pair."))

    sh <- "Curves"
    new_sheet(sh, "Time courses around light-off", c(12,12,16,13,9,16,16))
    span(sh, 5, 2:8, "Light-off is at 0 s. Each point uses the available larvae at that second.", note)
    openxlsx::setRowHeights(wb, sh, 5, 24)
    block(sh, 6, c("Drug", dose, "Group", "Time (s)", "n", "Mean (mm)", "SEM (mm)"),
          res$curves, 6 + 61 * (1:9))
    fmt(sh, 7:(6+nrow(res$curves)), 7:8, "0.0000")
    style(sh, 7:(6+nrow(res$curves)), 5:6, center)

    # Tell streaming Excel readers the used ranges. These sheets have
    # no drawings. Omit the unused drawing links created by openxlsx 4.2.8.
    ends <- c("M36", "O38", "L34", paste0("K", 6L + nrow(fish)),
              "O37", paste0("H", 6L + nrow(res$curves)))
    for (i in seq_along(ends)) {
      wb$worksheets[[i]]$dimension <- sprintf('<dimension ref="A1:%s"/>', ends[i])
      rel <- wb$worksheets_rels[[i]]
      wb$worksheets_rels[[i]] <- rel[!grepl("/drawings/", rel, fixed = TRUE)]
    }

    # Read every data block back before publishing the workbook.
    tmp <- tempfile("S4_", tmpdir = folder, fileext = ".xlsx")
    openxlsx::saveWorkbook(wb, tmp, overwrite = FALSE)
    check_block <- function(sheet, first, expected) {
      actual <- openxlsx::read.xlsx(tmp, sheet = sheet, rows = first-1L+seq_len(nrow(expected)),
                                   cols = 1L+seq_len(ncol(expected)), colNames = FALSE)
      stopifnot(identical(dim(actual), dim(expected)))
      for (j in seq_along(expected)) {
        x <- actual[[j]]
        y <- expected[[j]]
        if (is.numeric(y)) {
          stopifnot(is.numeric(x), identical(is.na(x),is.na(y)),
                    all(abs(x-y) < 1e-10, na.rm = TRUE))
        } else stopifnot(identical(as.character(x),as.character(y)))
      }
    }
    check_block("Figure 7", 8, tab_a)
    check_block("Figure 7", 21, tab_b)
    check_block("Box plots", 7, boxes)
    check_block("Peaks", 7, heights)
    check_block("Peaks", 20, times)
    check_block("Larvae", 7, fish)
    check_block("Pairwise", 7, pairs)
    check_block("Curves", 7, res$curves)
    if (file.exists(dest) || !file.rename(tmp, dest)) stop("Could not save ", dest)
    message("Verified and saved ", normalizePath(dest))
    invisible(dest)
  }

  # 7. Run only after every reconstructed bin has passed the comparison ------
  # Retain the archived decimal precision for tie handling and rank tests.
  res <- analyze_vmrs(load_data(input), do_profiles = TRUE)
  validate_vmrs(res)
  outbase <- file.path(root, "output")
  folder <- outbase
  attempt <- 1L
  while (file.exists(folder)) {
    attempt <- attempt + 1L
    folder <- paste0(outbase, "_", attempt)
  }
  if (!dir.create(folder)) stop("Cannot create ", folder)
  draw_figure(res, file.path(folder, "Figure7_R.pdf"))
  save_tables(res, folder)
  message("Done. Results in ", normalizePath(folder, winslash = "/"))
  invisible(res)
})
