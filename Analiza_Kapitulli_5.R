options(stringsAsFactors = FALSE, digits = 15)
arguments <- commandArgs(trailingOnly = TRUE)
script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
frame_paths <- unlist(lapply(rev(sys.frames()), function(x) x$ofile), use.names = FALSE)
script_paths <- c(dirname(as.character(frame_paths)), dirname(sub("^--file=", "", script_arg)))
roots <- unique(c(if (length(arguments)) arguments[1], script_paths, getwd()))
roots <- roots[!is.na(roots) & nzchar(roots)]
roots <- unique(c(roots, file.path(roots, "data"), file.path(roots, "upload")))
patterns <- c("bwm_it", "bwm_de", "topsis_it", "topsis_de",
              "profili per turistet italiane", "profili per turistet gjermane")
extensions <- c(rep("csv", 4), rep("xlsx", 2))
find_input <- function(directory, stem, ext) {
  if (!dir.exists(directory)) return(NA_character_)
  exact <- file.path(directory, paste0(stem, ".", ext))
  if (file.exists(exact)) return(exact)
  found <- list.files(directory, pattern = paste0("^", stem, "([ ]*[(][0-9]+[)])?[.]", ext, "$"),
                      full.names = TRUE, ignore.case = TRUE)
  if (length(found) == 1L) found else NA_character_
}
candidate_files <- lapply(roots, function(p) mapply(find_input, p, patterns, extensions, USE.NAMES = FALSE))
valid_roots <- which(vapply(candidate_files, function(x) all(!is.na(x)), logical(1)))
if (!length(valid_roots)) {
  stop("Nuk u gjeten gjashte skedaret burimore ne nje dosje. Vendosini ne data/ ose jepni adresen e dosjes si argument.", call. = FALSE)
}
files <- setNames(normalizePath(candidate_files[[valid_roots[1]]], winslash = "/", mustWork = TRUE), patterns)
data_dir <- dirname(files[1])
project_dir <- if (basename(data_dir) %in% c("data", "upload")) dirname(data_dir) else data_dir
out_dir <- if (length(arguments) >= 2L) arguments[2] else file.path(project_dir, "rezultate")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
required_packages <- c("readxl", "highs", "gtools")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) stop(paste0("Instaloni paketat: install.packages(c(",
                                         paste(sprintf('"%s"', missing_packages), collapse = ", "), "))"), call. = FALSE)
B <- 10000L
B_fisher <- 1000000L
seed_fisher <- 20261212L
seed_mc <- 20261218L
delta <- 0.001
threshold_cr <- 0.10
threshold_cv <- 20
kappas <- c(20, 50, 100, 150, 200, 250, 300, 350, 400, 450, 500)
scenarios <- c(100, 300, 500)
tolerance <- 1e-7
groups <- c("it", "de")
C <- paste0("C", 1:7)
S <- paste0(rep(C, each = 4), ".", rep(1:4, 7))
A <- c("TB", "AM", "KE", "EA")
parent <- rep(1:7, each = 4)
blocks <- c(list(C), split(S, parent))
criteria_names <- c("Infrastruktura dhe lidhshmëria", "Digjitalizimi dhe gatishmëria inteligjente",
                    "Qëndrueshmëria mjedisore", "Cilësia e shërbimit dhe kapitali njerëzor",
                    "Dobia dhe vlera ekonomike", "Siguria dhe komoditeti", "Atraktiviteti dhe përvoja turistike")
sub_names <- c("Cilësia dhe siguria e rrugëve", "Sinjalistika dhe orientimi", "Shërbimet shëndetësore", "Aksesi në pjesën e fundit të udhëtimit",
               "Mbulimi me internet dhe rrjete celulare", "Pagesat elektronike", "Shërbimet digjitale të informacionit", "Lehtësia e rezervimit online",
               "Menaxhimi i mbetjeve", "Ruajtja e integritetit ekologjik", "Menaxhimi i mbingarkesës turistike", "Cilësia e ujit dhe e ajrit",
               "Njohja e gjuhëve të huaja", "Profesionalizmi i personelit", "Mikpritja vendase", "Qëndrueshmëria e standardeve",
               "Raporti çmim–cilësi", "Transparenca e çmimeve", "Larmishmëria e akomodimit", "Integrimi ekonomik lokal",
               "Siguria personale", "Siguria gjatë natës", "Kushtet për këmbësorët", "Komoditeti akustik",
               "Atraksionet natyrore", "Tërheqja kulturore dhe historike", "Larmishmëria e aktiviteteve", "Autenticiteti i përvojës")
alternative_names <- c("Trashëgimi bregdetare", "Aventurë malore", "Turizëm kulturor/elitar", "Eko-agroturizëm")
names_dict <- setNames(c(criteria_names, sub_names, alternative_names), c(C, S, A))
name_of <- function(id) unname(names_dict[id])
group_name <- function(group) ifelse(group == "it", "Italianët", "Gjermanët")
write_result <- function(x, filename) {
  write.csv(x, file.path(out_dir, paste0(filename, ".csv")), row.names = FALSE, na = "", fileEncoding = "UTF-8")
}
tables <- vector("list", 26)
append_table <- function(i, x) tables[[i]] <<- rbind(tables[[i]], x)
gm <- function(x) drop(as.matrix(x) %*% c(1, 4, 1) / 6)
normalize <- function(x) {
  d <- sum(gm(x))
  stopifnot(is.finite(d), d > 0)
  x / d
}
global_weights <- function(cw, lw) normalize(cw[parent, , drop = FALSE] * lw)
ord <- function(x) order(-x, seq_along(x))
rankd <- function(x) match(seq_along(x), ord(x))
key <- function(k, type) if (k == 1L) type else paste0("sub_", type, "_C", k - 1L)
fuzzy_bw <- function(x) if (x == 1) c(1, 1, 1) else c(x - 1, x, min(9, x + 1))
scale_topsis <- rbind(c(1,1,2), c(1,2,3), c(2,3,4), c(3,4,5), c(4,5,5))
block_name <- c("Kriteret", criteria_names)
block_id <- c("criteria", C)
validate_fuzzy <- function(x, normalized = TRUE) {
  stopifnot(all(is.finite(x)), min(x) >= -tolerance,
            all(x[, 1] <= x[, 2] + tolerance), all(x[, 2] <= x[, 3] + tolerance))
  if (normalized) stopifnot(abs(sum(gm(x)) - 1) < tolerance)
  invisible(TRUE)
}
solve_bw <- function(a, b, bi, wi) {
  n <- length(a)
  m <- 3L * n + 1L
  L <- matrix(0, 14L * n, m)
  row <- 0L
  for (j in seq_len(n)) {
    for (s in 1:3) {
      for (v in list(c(bi, j, fuzzy_bw(a[j])[s]), c(j, wi, fuzzy_bw(b[j])[s]))) {
        z <- numeric(m)
        i <- 3L * (v[1] - 1L) + s
        k <- 3L * (v[2] - 1L) + s
        z[i] <- z[i] + 1
        z[k] <- z[k] - v[3]
        for (sign in c(1, -1)) {
          row <- row + 1L
          L[row, ] <- sign * z
          L[row, m] <- -1
        }
      }
    }
    for (s in 1:2) {
      row <- row + 1L
      L[row, 3L * (j - 1L) + s] <- 1
      L[row, 3L * (j - 1L) + s + 1L] <- -1
    }
  }
  eq <- c(rep(c(1, 4, 1) / 6, n), 0)
  mat <- rbind(L, eq)
  lo <- c(rep(delta, m - 1L), 0)
  rhs <- c(rep(0, row), 1)
  sol <- highs::highs_solve(L = c(rep(0, m - 1L), 1), lower = lo, upper = rep(Inf, m),
                           A = mat, lhs = c(rep(-Inf, row), 1), rhs = rhs,
                           types = rep("C", m), maximum = FALSE,
                           control = list(solver = "simplex", output_flag = FALSE))
  stopifnot(identical(tolower(as.character(sol$status_message)), "optimal"), is.finite(sol$objective_value))
  x <- sol$primal_solution
  stopifnot(length(x) == m, all(is.finite(x)), all(x >= lo - tolerance),
            max(drop(L %*% x)) < tolerance, abs(sum(eq * x) - 1) < tolerance)
  w <- matrix(x[-m], n, 3, byrow = TRUE)
  validate_fuzzy(w)
  aa <- t(vapply(a, fuzzy_bw, numeric(3)))
  bb <- t(vapply(b, fuzzy_bw, numeric(3)))
  residual <- max(abs(matrix(w[bi, ], n, 3, byrow = TRUE) - aa * w),
                  abs(w - bb * matrix(w[wi, ], n, 3, byrow = TRUE)))
  stopifnot(residual <= x[m] + tolerance, abs(sol$objective_value - x[m]) < tolerance)
  list(w = w, xi = x[m], residual = residual)
}
cr_classic <- function(a, b, bi, wi) {
  ab <- a[wi]
  idx <- setdiff(seq_along(a), c(bi, wi))
  feasible <- function(eta) {
    lower <- max(0, ab - eta, pmax(0, a[idx] - eta) * pmax(0, b[idx] - eta))
    upper <- min(ab + eta, (a[idx] + eta) * (b[idx] + eta))
    lower <= upper && upper > 0
  }
  lo <- 0
  hi <- 9
  stopifnot(feasible(hi))
  if (feasible(0)) hi <- 0 else {
    for (i in 1:60) {
      mid <- (lo + hi) / 2
      if (feasible(mid)) hi <- mid else lo <- mid
    }
  }
  CI <- c(0, .44, 1, 1.63, 2.30, 3, 3.73, 4.47, 5.23)[ab]
  cr <- if (CI == 0) if (hi < 1e-12) 0 else Inf else hi / CI
  c(xi_classic = hi, CR = cr)
}
read_profile <- function(group, n) {
  f <- files[if (group == "it") "profili per turistet italiane" else "profili per turistet gjermane"]
  x <- readxl::read_excel(f)
  stopifnot(nrow(x) == n, ncol(x) == 5)
  nationality <- tolower(trimws(as.character(x[[1]])))
  stopifnot(all(nationality == (if (group == "it") "italia" else "deutsch")))
  age <- trimws(as.character(x[[2]]))
  visit <- trimws(as.character(x[[3]]))
  travel <- trimws(as.character(x[[4]]))
  expenses <- trimws(as.character(x[[5]]))
  counts <- c(sum(startsWith(age, "18")), sum(startsWith(age, "36")), sum(startsWith(age, "56")),
              sum(visit %in% c("SI", "Ja")), sum(visit %in% c("No", "Nein")),
              sum(expenses %in% c("Media / Standard", "Mittel / Standard")),
              sum(expenses %in% c("Bassa / Budget", "Gering / Budget")),
              sum(expenses %in% c("Alta / Lusso", "Hoch / Luxus")),
              sum(travel %in% c("Coppia / Famiglia", "Als Paar / Mit der Familie")),
              sum(travel %in% c("Solo / Amici", "Allein / Mit Freunden")),
              sum(travel %in% c("Tour organizzato", "Organisierte Gruppenreise")))
  stopifnot(all(c(sum(counts[1:3]), sum(counts[4:5]), sum(counts[6:8]), sum(counts[9:11])) == n))
  data.frame(group = group, karakteristika = rep(c("Grupmosha", "Përvoja me Shqipërinë", "Kategoria e shpenzimeve", "Mënyra e udhëtimit"), c(3,2,3,3)),
             kategoria = c("18–35 vjeç", "36–55 vjeç", "56 vjeç e lart", "Vizita e parë", "Vizita të mëparshme",
                           "Shpenzime mesatare", "Shpenzime të ulëta", "Shpenzime të larta",
                           "Në dyshe ose me familje", "Vetëm ose me miq", "Udhëtim i organizuar"),
             n = counts, pct = 100 * counts / n)
}
unpack <- function(x) {
  cw <- normalize(matrix(x[1:21], ncol = 3, byrow = TRUE))
  lw <- do.call(rbind, lapply(1:7, function(k) normalize(matrix(x[21L + (k - 1L) * 12L + 1:12], ncol = 3, byrow = TRUE))))
  list(c = cw, l = lw, g = global_weights(cw, lw))
}
performance <- function(x) {
  r <- array(NA_real_, c(4, 28, 3))
  counts <- matrix(0L, 4, 28)
  means <- matrix(0, 4, 28)
  complete <- matrix(FALSE, nrow(x), 4)
  any_rating <- complete
  for (a in 1:4) {
    cols <- (a - 1L) * 28L + 1:28
    values <- x[, cols, drop = FALSE]
    complete[, a] <- rowSums(!is.na(values)) == 28L
    any_rating[, a] <- rowSums(!is.na(values)) > 0
    for (j in 1:28) {
      v <- values[, j]
      v <- v[!is.na(v)]
      stopifnot(length(v) > 0L)
      counts[a, j] <- length(v)
      means[a, j] <- mean(v)
      r[a, j, ] <- exp(colMeans(log(scale_topsis[v, , drop = FALSE])))
    }
  }
  raw <- r
  r <- sweep(r, 2, apply(r[, , 3], 2, max), "/")
  perf <- t(apply(means, 1, function(x) colMeans(matrix(x, 4, 7))))
  stopifnot(all(is.finite(r)), all(r >= 0), max(r) <= 1 + tolerance)
  list(r = r, raw = raw, counts = counts, means = means, perf = perf, complete = complete, any_rating = any_rating)
}
topsis <- function(r, w, keep = seq_len(28)) {
  v <- sweep(r[, keep, , drop = FALSE], c(2, 3), w[keep, , drop = FALSE], "*")
  plus <- apply(v, c(2, 3), max)
  minus <- apply(v, c(2, 3), min)
  dist <- function(z) sqrt(apply(sweep(v, c(2, 3), z, "-")^2, c(1, 2), mean))
  dplus <- dist(plus)
  dminus <- dist(minus)
  dp <- rowSums(dplus)
  dm <- rowSums(dminus)
  stopifnot(all(dp + dm > 0))
  CC <- dm / (dp + dm)
  stopifnot(all(CC >= 0 & CC <= 1))
  list(table = data.frame(alternative = A, emertimi = alternative_names, D_plus = dp, D_minus = dm, CC = CC, rank = rankd(CC)),
       dp = dplus, dm = dminus)
}
rank_matrix <- function(x) t(apply(x, 1, rankd))
rank_probabilities <- function(ranks) {
  d <- ncol(ranks)
  p <- vapply(seq_len(d), function(j) 100 * colMeans(ranks == j), numeric(d))
  colnames(p) <- paste0("rank_", seq_len(d))
  stopifnot(max(abs(rowSums(p) - 100)) < tolerance, max(abs(colSums(p) - 100)) < tolerance)
  p
}
rank_summary <- function(ranks, base) {
  n <- ncol(ranks)
  order_base <- ord(base)
  r <- ranks[, order_base, drop = FALSE]
  target <- matrix(rep(seq_len(n), each = nrow(r)), nrow(r), n)
  hits <- r == target
  rho <- 1 - 6 * rowSums((r - target)^2) / (n * (n^2 - 1))
  inversions <- numeric(nrow(r))
  for (j in seq_len(n - 1L)) for (k in (j + 1L):n) inversions <- inversions + (r[, j] > r[, k])
  tau <- 1 - 4 * inversions / (n * (n - 1))
  full <- rowSums(hits) == n
  top3 <- rowSums(hits[, 1:3, drop = FALSE]) == 3
  first <- hits[, 1]
  p <- c(mean(first), mean(top3), mean(full))
  data.frame(first_pct = 100 * p[1], top3_order_pct = 100 * p[2], full_pct = 100 * p[3],
             spearman_mean = mean(rho), kendall_mean = mean(tau),
             first_MCSE_pct = 100 * sqrt(p[1] * (1-p[1]) / nrow(r)),
             full_MCSE_pct = 100 * sqrt(p[3] * (1-p[3]) / nrow(r)))
}
cv <- function(x) 100 * apply(x, 2, sd) / colMeans(x)
summary_mc <- function(x, base, ids, group, kappa, level) {
  data.frame(group = group, kappa = kappa, level = level, id = ids, emertimi = name_of(ids),
             base = base, mean = colMeans(x), sd = apply(x, 2, sd), cv_pct = cv(x),
             q025 = apply(x, 2, quantile, probs = .025), q975 = apply(x, 2, quantile, probs = .975),
             row.names = NULL)
}
cv_summary <- function(x, group, kappa, level) {
  z <- cv(x)
  data.frame(group = group, kappa = kappa, level = level, min_pct = min(z), mean_pct = mean(z), max_pct = max(z),
             n_under20 = sum(z < threshold_cv), n = length(z))
}
models <- list()
consistency <- NULL
individual_diagnostics <- NULL
performance_counts <- NULL
performance_cells <- NULL
exclusion_full <- NULL
exclusion_summary <- NULL
for (group in groups) {
  message("Modeli bazë: ", group)
  d <- read.csv(files[paste0("bwm_", group)], check.names = FALSE, fileEncoding = "UTF-8-BOM")
  n <- nrow(d)
  stopifnot(n == (if (group == "it") 132L else 133L), ncol(d) == 86L, !anyNA(d))
  append_table(1, read_profile(group, n))
  X <- matrix(NA_real_, n, 105)
  CR <- matrix(NA_real_, n, 8)
  XI <- CR
  classic_xi <- CR
  exceeded <- matrix(FALSE, n, 8)
  at <- 0L
  for (k in 1:8) {
    ids <- blocks[[k]]
    m <- length(ids)
    ix <- at + seq_len(3L * m)
    at <- at + 3L * m
    aa <- as.matrix(d[paste0("bto_", ids)])
    bb <- as.matrix(d[paste0("otw_", ids)])
    bi <- match(d[[key(k, "best")]], ids)
    wi <- match(d[[key(k, "worst")]], ids)
    stopifnot(!anyNA(c(aa, bb, bi, wi)), all(aa %in% 1:9), all(bb %in% 1:9), all(bi != wi),
              all(aa[cbind(seq_len(n), bi)] == 1), all(bb[cbind(seq_len(n), wi)] == 1),
              all(aa[cbind(seq_len(n), wi)] == bb[cbind(seq_len(n), bi)]))
    bn <- tabulate(bi, m)
    wn <- tabulate(wi, m)
    append_table(if (k == 1) 2 else 3, data.frame(group = group, block = block_id[k], kriteri = block_name[k],
                 id = ids, emertimi = name_of(ids), best_n = bn, best_pct = 100 * bn / n, worst_n = wn, worst_pct = 100 * wn / n))
    for (i in seq_len(n)) {
      s <- solve_bw(aa[i, ], bb[i, ], bi[i], wi[i])
      X[i, ix] <- as.vector(t(s$w))
      z <- cr_classic(aa[i, ], bb[i, ], bi[i], wi[i])
      classic_xi[i, k] <- z[1]
      CR[i, k] <- z[2]
      XI[i, k] <- s$xi
      exceeded[i, k] <- any(c(aa[i, ], bb[i, ]) > aa[i, wi[i]])
    }
  }
  stopifnot(all(is.finite(X)), min(X) >= delta - tolerance)
  passed <- CR < threshold_cr
  counts <- c(colSums(passed), sum(rowSums(passed) == 8))
  consistency <- rbind(consistency, data.frame(group = group, block = c(block_id, "all"),
                   niveli = c(block_name, "Të gjitha nivelet e krahasimit"), n_pass = counts, n = n, pct = 100 * counts/n))
  individual_diagnostics <- rbind(individual_diagnostics, data.frame(group = group, respondent = rep(seq_len(n), times = 8),
                                      block = rep(block_id, each = n), xi_classic = as.vector(classic_xi),
                                      CR_classic = as.vector(CR), xi_fuzzy_linear = as.vector(XI),
                                      pass = as.vector(passed), exceeds_BW = as.vector(exceeded)))
  base <- unpack(exp(colMeans(log(X))))
  cw <- base$c
  lw <- base$l
  w <- base$g
  validate_fuzzy(cw)
  for (k in 1:7) validate_fuzzy(lw[parent == k, , drop = FALSE])
  validate_fuzzy(w)
  ic <- t(apply(X[, 1:21, drop = FALSE], 1, function(x) gm(matrix(x, ncol = 3, byrow = TRUE))))
  ig <- t(apply(X, 1, function(x) gm(global_weights(matrix(x[1:21], ncol = 3, byrow = TRUE), matrix(x[22:105], ncol = 3, byrow = TRUE)))))
  colnames(ic) <- C
  colnames(ig) <- S
  stopifnot(max(abs(rowSums(ic) - 1)) < tolerance, max(abs(rowSums(ig) - 1)) < tolerance)
  write_result(data.frame(respondent = seq_len(n), ic, ig, check.names = FALSE), paste0("Pesha_individuale_GMIR_", group))
  write_result(data.frame(respondent = seq_len(n), setNames(as.data.frame(X), paste0(rep(c(C, S), each = 3), "_", rep(c("l","m","u"), 35))),
                          check.names = FALSE), paste0("Pesha_individuale_fuzzy_", group))
  append_table(5, data.frame(group = group, id = C, emertimi = criteria_names, l = cw[, 1], m = cw[, 2], u = cw[, 3], weight = gm(cw), rank = rankd(gm(cw))))
  append_table(6, data.frame(group = group, criterion = C[parent], kriteri = criteria_names[parent], id = S, emertimi = sub_names,
                             local_l = lw[,1], local_m = lw[,2], local_u = lw[,3],
                             local_width = lw[,3] - lw[,1], local_width_printed = round(lw[,3], 3)-round(lw[,1], 3),
                             global_l = w[,1], global_m = w[,2], global_u = w[,3],
                             global_width = w[,3]-w[,1], global_width_printed = round(w[,3],3)-round(w[,1],3)))
  append_table(7, data.frame(group = group, id = S, emertimi = sub_names, local_weight = gm(lw), global_weight = gm(w), rank = rankd(gm(w))))
  tt <- read.csv(files[paste0("topsis_", group)], check.names = FALSE, fileEncoding = "UTF-8-BOM", na.strings = c("", "NA"))
  expected_columns <- unlist(lapply(1:4, function(a) paste0(S, "_A", a)), use.names = FALSE)
  stopifnot(nrow(tt) == n, ncol(tt) == 112L, setequal(names(tt), expected_columns))
  tt <- as.matrix(tt[, expected_columns, drop = FALSE])
  stopifnot(all(tt[!is.na(tt)] %in% 1:5))
  p <- performance(tt)
  performance_counts <- rbind(performance_counts, data.frame(group = group, alternative = A, emertimi = alternative_names,
         n_any = colSums(p$any_rating), n_complete = colSums(p$complete), n_all_four = sum(rowSums(p$complete) == 4)))
  for (a in 1:4) {
    performance_cells <- rbind(performance_cells, data.frame(group = group, alternative = A[a], id = S, emertimi = sub_names,
        n = p$counts[a, ], mean_raw = p$means[a, ], l = p$raw[a,,1], m = p$raw[a,,2], u = p$raw[a,,3],
        norm_l = p$r[a,,1], norm_m = p$r[a,,2], norm_u = p$r[a,,3]))
  }
  append_table(10, data.frame(group = group, alternative = rep(A, each = 7), tipologjia = rep(alternative_names, each = 7),
                              id = rep(C, 4), kriteri = rep(criteria_names, 4), mean_performance = as.vector(t(p$perf))))
  top <- topsis(p$r, w)
  append_table(11, data.frame(group = group, top$table))
  base_alt_order <- ord(top$table$CC)
  for (level in c("criterion", "subcriterion")) {
    ids <- if (level == "criterion") C else S
    checks <- matrix(FALSE, length(ids), 5)
    checks_alt <- matrix(FALSE, length(ids), 2)
    for (j in seq_along(ids)) {
      keep <- if (level == "criterion") which(parent != j) else setdiff(seq_len(28), j)
      if (level == "criterion") {
        ww <- w
        ww[-keep, ] <- 0
        ww <- normalize(ww)
      } else {
        ll <- lw
        ll[j, ] <- 0
        ix <- which(parent == parent[j])
        ll[ix, ] <- normalize(ll[ix, , drop = FALSE])
        ww <- global_weights(cw, ll)
      }
      validate_fuzzy(ww)
      ww_g <- gm(ww)
      o <- keep[ord(ww_g[keep])]
      b <- keep[ord(gm(w)[keep])]
      same <- o[1:3] == b[1:3]
      checks[j, ] <- c(same, all(same), identical(o, b))
      append_table(if (level == "criterion") 12 else 14,
                   data.frame(group = group, excluded = ids[j], perjashtuar = name_of(ids[j]), position = 1:3,
                              id = S[o[1:3]], emertimi = sub_names[o[1:3]], global_weight = ww_g[o[1:3]]))
      exclusion_full <- rbind(exclusion_full, data.frame(group = group, level = level, excluded = ids[j],
                              id = S[o], emertimi = sub_names[o], rank = seq_along(o),
                              base_relative_rank = match(o, b), global_weight = ww_g[o]))
      tr <- topsis(p$r, ww, keep)$table
      oo <- ord(tr$CC)
      checks_alt[j, ] <- c(oo[1] == base_alt_order[1], identical(oo, base_alt_order))
      append_table(if (level == "criterion") 13 else 16,
                   data.frame(group = group, excluded = ids[j], perjashtuar = name_of(ids[j]),
                              ranking = paste(A[oo], collapse = " - "), first = A[oo[1]], CC_first = tr$CC[oo[1]],
                              same_first = checks_alt[j, 1], same_ranking = checks_alt[j, 2],
                              CC_TB = tr$CC[1], CC_AM = tr$CC[2], CC_KE = tr$CC[3], CC_EA = tr$CC[4]))
    }
    if (level == "subcriterion") append_table(15, data.frame(group = group, measure = c("first", "second", "third", "top3_order"),
                                                n_same = colSums(checks)[1:4], n = length(ids), pct = 100 * colMeans(checks)[1:4]))
    exclusion_summary <- rbind(exclusion_summary, data.frame(group = group, level = level,
                  same_sub_first = sum(checks[,1]), same_sub_second = sum(checks[,2]), same_sub_third = sum(checks[,3]),
                  same_sub_top3 = sum(checks[,4]), same_sub_full = sum(checks[,5]),
                  same_alt_first = sum(checks_alt[,1]), same_alt_full = sum(checks_alt[,2]), n = length(ids)))
  }
  models[[group]] <- list(data = d, ic = ic, ig = ig, base = base, r = p$r, CC = top$table$CC,
                          dp = top$dp, dm = top$dm, n = n)
}
write_result(consistency, "Tabela_B_1_1")
write_result(individual_diagnostics, "Diagnostika_konsistences_individuale")
write_result(performance_counts, "Numri_i_vleresimeve_sipas_tipologjise")
write_result(performance_cells, "Matrica_e_performances_fuzzy")
write_result(exclusion_full, "Renditjet_e_plota_LOCO_LOSO")
write_result(exclusion_summary, "Permbledhja_LOCO_LOSO")
message("Testet e pavarësisë dhe Mann–Whitney U")
set.seed(seed_fisher)
tests <- NULL
for (k in 1:8) for (what in c("best", "worst")) {
  ids <- blocks[[k]]
  obs <- t(vapply(models, function(x) tabulate(match(x$data[[key(k, what)]], ids), length(ids)), integer(length(ids))))
  obs <- obs[, colSums(obs) > 0, drop = FALSE]
  z <- suppressWarnings(chisq.test(obs, correct = FALSE))
  small <- any(z$expected < 5)
  p <- if (small) fisher.test(obs, simulate.p.value = TRUE, B = B_fisher)$p.value else z$p.value
  tests <- rbind(tests, data.frame(block = block_id[k], kriteri = block_name[k], choice = what,
                                   chi_square = unname(z$statistic), df = (nrow(obs)-1)*(ncol(obs)-1),
                                   min_expected = min(z$expected), method = if (small) "Fisher Monte Carlo" else "Pearson",
                                   p = p, cramer_v = sqrt(unname(z$statistic)/(sum(obs)*min(nrow(obs)-1,ncol(obs)-1)))))
}
tests$p_holm <- NA_real_
tests$p_holm[tests$block != "criteria"] <- p.adjust(tests$p[tests$block != "criteria"], method = "holm")
append_table(4, tests[tests$block != "criteria", ])
write_result(tests[tests$block == "criteria", ], "Testet_Best_Worst_kriteret")
write_result(tests, "Testet_Best_Worst_te_gjitha")
for (j in 1:2) {
  x <- models$it[[c("ic", "ig")[j]]]
  y <- models$de[[c("ic", "ig")[j]]]
  res <- NULL
  for (i in seq_len(ncol(x))) {
    z <- wilcox.test(x[,i], y[,i], alternative = "two.sided", exact = FALSE, correct = TRUE)
    U <- unname(z$statistic)
    res <- rbind(res, data.frame(id = colnames(x)[i], emertimi = name_of(colnames(x)[i]),
                      mean_it = mean(x[,i]), median_it = median(x[,i]), mean_de = mean(y[,i]), median_de = median(y[,i]),
                      U_IT = U, r_rb = 2*U/(nrow(x)*nrow(y))-1, p = z$p.value))
  }
  res$p_holm <- p.adjust(res$p, "holm")
  append_table(7+j, res)
}
mc_stats <- NULL
mc_cv <- NULL
mc_ranks <- NULL
mc_stability <- NULL
pilot <- NULL
mc_per_position <- NULL
mc_joint <- NULL
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(seed_mc)
for (group in groups) {
  M <- models[[group]]
  c0 <- gm(M$base$c)
  l0 <- gm(M$base$l)
  g0 <- gm(M$base$g)
  for (kappa in kappas) {
    message("Monte Carlo: ", group, "; kappa = ", kappa)
    sc <- gtools::rdirichlet(B, kappa * c0)
    sl <- do.call(cbind, lapply(1:7, function(k) gtools::rdirichlet(B, kappa * l0[parent == k])))
    fc <- sweep(sc[, parent, drop = FALSE], 2, c0[parent], "/")
    fl <- sweep(sl, 2, l0, "/")
    sg <- sweep(fc * fl, 2, g0, "*")
    sg <- sg / rowSums(sg)
    stopifnot(all(sc > 0), all(sl > 0), all(sg > 0), max(abs(rowSums(sc)-1)) < tolerance, max(abs(rowSums(sg)-1)) < tolerance)
    for (k in 1:7) stopifnot(max(abs(rowSums(sl[,parent == k,drop = FALSE])-1)) < tolerance)
    pilot <- rbind(pilot, cv_summary(sg, group, kappa, "global"))
    if (!(kappa %in% scenarios)) next
    scale_global <- sweep(sg, 2, g0, "/")
    dplus <- scale_global %*% t(M$dp)
    dminus <- scale_global %*% t(M$dm)
    CC <- dminus / (dplus + dminus)
    stopifnot(all(is.finite(CC)), all(CC >= 0 & CC <= 1))
    for (i in unique(c(1L, B %/% 2L, B))) {
      sampled_c <- sweep(M$base$c, 1, sc[i, ] / c0, "*")
      sampled_l <- sweep(M$base$l, 1, sl[i, ] / l0, "*")
      sampled_w <- global_weights(sampled_c, sampled_l)
      validate_fuzzy(sampled_c)
      for (k in 1:7) validate_fuzzy(sampled_l[parent == k, , drop = FALSE])
      validate_fuzzy(sampled_w)
      stopifnot(max(abs(gm(sampled_w) - sg[i, ])) < tolerance,
                max(abs(topsis(M$r, sampled_w)$table$CC - CC[i, ])) < tolerance)
    }
    sim <- list(criteria = sc, local = sl, global = sg, alternative = CC)
    bases <- list(criteria = c0, local = l0, global = g0, alternative = M$CC)
    ids <- list(criteria = C, local = S, global = S, alternative = A)
    for (level in names(sim)) {
      x <- sim[[level]]
      stat <- summary_mc(x, bases[[level]], ids[[level]], group, kappa, level)
      mc_stats <- rbind(mc_stats, stat)
      mc_cv <- rbind(mc_cv, cv_summary(x, group, kappa, level))
      if (level == "local") next
      ranks <- rank_matrix(x)
      probs <- rank_probabilities(ranks)
      series <- data.frame(group = group, kappa = kappa, level = level, id = ids[[level]], emertimi = name_of(ids[[level]]),
                           position = rep(seq_len(ncol(probs)), each = nrow(probs)),
                           frequency_pct = as.vector(probs), stringsAsFactors = FALSE)
      mc_ranks <- rbind(mc_ranks, series)
      s <- rank_summary(ranks, bases[[level]])
      mc_stability <- rbind(mc_stability, data.frame(group = group, kappa = kappa, level = level, s))
      ord0 <- ord(bases[[level]])
      same_position <- 100 * colMeans(ranks[, ord0, drop = FALSE] == matrix(rep(seq_along(ord0), each = B), B, length(ord0)))
      mc_per_position <- rbind(mc_per_position, data.frame(group = group, kappa = kappa, level = level, position = seq_along(ord0), baseline = ids[[level]][ord0], pct = same_position))
      if (level == "alternative") {
        rankings <- apply(ranks, 1, function(r) paste(A[order(r)], collapse = " - "))
        f <- sort(table(rankings), decreasing = TRUE)
        stopifnot(sum(f) == B)
        mc_joint <- rbind(mc_joint, data.frame(group = group, kappa = kappa, ranking = names(f), n = as.integer(f), pct = 100 * as.integer(f)/B))
      }
    }
  }
}
main_stats <- subset(mc_stats, kappa == 300)
main_cv <- subset(mc_cv, kappa == 300 & level != "alternative")
main_ranks <- subset(mc_ranks, kappa == 300)
main_stability <- subset(mc_stability, kappa == 300)
append_table(17, main_cv)
append_table(18, subset(main_stats, level == "criteria"))
append_table(19, subset(main_stats, level == "local"))
append_table(20, subset(main_stats, level == "global"))
wide_positions <- function(r, level, positions) {
  out <- NULL
  for (group in groups) {
    ids <- if (level == "criteria") C else if (level == "global") S else A
    q <- r[r$group == group & r$level == level, ]
    p <- vapply(positions, function(j) {
      z <- q[q$position == j, ]
      z$frequency_pct[match(ids, z$id)]
    }, numeric(length(ids)))
    colnames(p) <- paste0("rank_", positions)
    tmp <- data.frame(group = group, kappa = unique(q$kappa), id = ids, emertimi = name_of(ids), p, row.names = NULL)
    if (level == "global" && identical(as.integer(positions), 1:3)) tmp$top3_pct <- rowSums(p)
    out <- rbind(out, tmp)
  }
  out
}
append_table(21, wide_positions(main_ranks, "criteria", 1:7))
top3_positions <- function(r) {
  out <- NULL
  for (g in groups) for (j in 1:3) {
    z <- r[r$group == g & r$level == "global" & r$position == j, ]
    z <- z[order(-z$frequency_pct, match(z$id, S)), ][1:3, ]
    out <- rbind(out, z)
  }
  out
}
append_table(22, top3_positions(main_ranks))
append_table(23, subset(main_stability, level %in% c("criteria", "global")))
append_table(24, subset(main_stats, level == "alternative"))
append_table(25, wide_positions(main_ranks, "alternative", 1:4))
for (group in groups) {
  M <- models[[group]]
  cb <- gm(M$base$c)
  gb <- gm(M$base$g)
  oc <- ord(cb)[1:3]
  og <- ord(gb)[1:3]
  oa <- ord(M$CC)
  ex <- exclusion_summary[exclusion_summary$group == group, ]
  st <- main_stability[main_stability$group == group, ]
  cvg <- main_cv[main_cv$group == group, ]
  fmt <- function(values, labels) paste(sprintf("%s (%.3f)", labels, values), collapse = "; ")
  append_table(26, data.frame(group = group,
         treguesi = c("Modeli bazë – kriteret kryesuese", "Modeli bazë – nënkriteret kryesuese",
                      "Përjashtimi i kriterit – renditja relative e nënkritereve",
                      "Përjashtimi i nënkriterit – vendi i parë / tri vendet e para relative",
                      "Simulimi – pesha me Koef. var. < 20% (kritere; lokale; globale)",
                      "Simulimi – ruajtja e vendit të parë (kritere; nënkritere)",
                      "Modeli bazë – renditja e tipologjive",
                      "Përjashtimi – ruajtja e tipologjisë së parë (kriter; nënkriter)",
                      "Simulimi – ruajtja e tipologjisë së parë / renditjes së plotë"),
         value = c(fmt(cb[oc], criteria_names[oc]), fmt(gb[og], sub_names[og]),
                   sprintf("%d/%d", ex$same_sub_full[ex$level == "criterion"], 7L),
                   sprintf("%d/28; %d/28", ex$same_sub_first[ex$level == "subcriterion"], ex$same_sub_top3[ex$level == "subcriterion"]),
                   paste(sprintf("%d/%d", cvg$n_under20[match(c("criteria","local","global"),cvg$level)], c(7,28,28)), collapse = "; "),
                   sprintf("%.3f%%; %.3f%%", st$first_pct[st$level == "criteria"], st$first_pct[st$level == "global"]),
                   fmt(M$CC[oa], alternative_names[oa]),
                   sprintf("%d/7; %d/28", ex$same_alt_first[ex$level == "criterion"], ex$same_alt_first[ex$level == "subcriterion"]),
                   sprintf("%.3f%%; %.3f%%", st$first_pct[st$level == "alternative"], st$full_pct[st$level == "alternative"]))))
}
for (kappa in c(100, 500)) {
  prefix <- if (kappa == 100) "Tabela_B_2_" else "Tabela_B_3_"
  cvk <- mc_cv[mc_cv$kappa == kappa & mc_cv$level != "alternative", ]
  stats_k <- mc_stats[mc_stats$kappa == kappa, ]
  ranks_k <- mc_ranks[mc_ranks$kappa == kappa, ]
  stable_k <- mc_stability[mc_stability$kappa == kappa, ]
  write_result(cvk, paste0(prefix, 1))
  write_result(subset(stats_k, level == "criteria"), paste0(prefix, 2))
  write_result(subset(stats_k, level == "local"), paste0(prefix, 3))
  write_result(subset(stats_k, level == "global"), paste0(prefix, 4))
  write_result(wide_positions(ranks_k, "criteria", 1:7), paste0(prefix, 5))
  write_result(wide_positions(ranks_k, "global", 1:3), paste0(prefix, 6))
  write_result(subset(stats_k, level == "alternative"), paste0(prefix, 7))
  write_result(wide_positions(ranks_k, "alternative", 1:4), paste0(prefix, 8))
  write_result(stable_k, paste0(prefix, 9))
}
write_result(wide_positions(main_ranks, "global", 1:3), "Tabela_B_4_1")
write_result(pilot, "Tabela_B_5_1")
write_result(mc_stats, "Monte_Carlo_statistika")
write_result(mc_ranks, "Monte_Carlo_frekuencat_te_gjitha_pozicionet")
write_result(mc_stability, "Monte_Carlo_qendrueshmeria")
write_result(mc_per_position, "Monte_Carlo_ruajtja_e_secilit_pozicion")
write_result(mc_joint, "Monte_Carlo_renditjet_e_plota_TOPSIS")
write_result(mc_cv, "Monte_Carlo_permbledhja_CV")
for (i in seq_along(tables)) {
  stopifnot(!is.null(tables[[i]]))
  write_result(tables[[i]], sprintf("Tabela_5_%02d", i))
}
checks <- NULL
for (group in groups) {
  M <- models[[group]]
  co <- if (group == "it") c(.167,.079,.125,.152,.135,.167,.175) else c(.149,.088,.120,.141,.108,.174,.220)
  cc_ref <- if (group == "it") c(.374,.531,.462,.801) else c(.443,.447,.559,.423)
  cr_ref <- if (group == "it") 45 else 29
  cr_count <- consistency$n_pass[consistency$group == group & consistency$block == "all"]
  ex <- exclusion_summary[exclusion_summary$group == group, ]
  ex1 <- ex[ex$level == "criterion", ]
  ex2 <- ex[ex$level == "subcriterion", ]
  observed <- c(max(abs(gm(M$base$c)-co)), max(abs(M$CC-cc_ref)), cr_count, ex1$same_alt_first, ex1$same_alt_full,
                ex2$same_alt_first, ex2$same_alt_full, ex2$same_sub_first, ex2$same_sub_top3, M$n)
  expected <- c(0, 0, cr_ref, if(group=="it") 7 else 6, if(group=="it") 4 else 2, 28, if(group=="it") 28 else 15,
                if(group=="it") 19 else 24, if(group=="it") 8 else 14, if(group=="it") 132 else 133)
  tol <- c(.001, .001, rep(0,8))
  checks <- rbind(checks, data.frame(group = group, check = c("criteria_max_abs_error", "TOPSIS_CC_max_abs_error",
                    "CR_all", "LOCO_alt_first", "LOCO_alt_full", "LOSO_alt_first", "LOSO_alt_full", "LOSO_sub_first", "LOSO_sub_top3", "n"),
                    observed = observed, reference = expected, tolerance = tol, pass = abs(observed - expected) <= tol))
}
write_result(checks, "Kontrolli_kunder_Kapitullit_5")
mc_comparison <- NULL
for (group in groups) {
  cvg <- main_cv[main_cv$group == group, ]
  st <- main_stability[main_stability$group == group, ]
  actual <- c(cvg$mean_pct[cvg$level == "global"], cvg$n_under20[cvg$level == "global"],
              st$first_pct[st$level == "criteria"], st$full_pct[st$level == "criteria"],
              st$first_pct[st$level == "global"], st$full_pct[st$level == "global"],
              st$first_pct[st$level == "alternative"], st$full_pct[st$level == "alternative"])
  reference <- if (group == "it") c(17.880,24,38.940,2.570,57.240,0,100,95.750) else c(18.228,19,88.530,8.770,80.910,0,99.700,40.410)
  mc_comparison <- rbind(mc_comparison, data.frame(group = group,
      indicator = c("global_CV_mean_pct", "global_under20_n", "criteria_first_pct", "criteria_full_pct",
                    "global_first_pct", "global_full_pct", "alternative_first_pct", "alternative_full_pct"),
      simulated = actual, reference_printed = reference, difference = actual-reference))
}
write_result(mc_comparison, "Kontrolli_Monte_Carlo_kunder_Kapitullit_5")
write_result(data.frame(id = c(C,S,A), emertimi = c(criteria_names,sub_names,alternative_names)), "Fjalori")
write_result(data.frame(parameter = c("B", "B_Fisher", "seed_MC", "seed_Fisher", "delta", "CR_threshold", "CV_threshold_pct", "kappas", "scenarios"),
                        value = c(B, B_fisher, seed_mc, seed_fisher, delta, threshold_cr, threshold_cv, paste(kappas, collapse = ";"), paste(scenarios, collapse = ";"))),
             "Parametrat")
write_result(data.frame(file = basename(files), md5 = unname(tools::md5sum(files))), "Kontrolli_skedareve_burimore")
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
print(checks, row.names = FALSE)
if (!all(checks$pass)) warning("Disa rezultate deterministe ndryshojne nga versioni i dokumentit. Verifikojini perpara publikimit.", call. = FALSE)
message("Përfundoi. Rezultatet: ", normalizePath(out_dir, winslash = "/"))
