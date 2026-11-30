unit_rows <- function(x) {
  x / pmax(sqrt(rowSums(x^2)), .Machine$double.xmin)
}

assign_matches <- function(w, ok) {
  n <- max(dim(w))
  match <- rep(NA_integer_, nrow(w))
  if (!length(w)) return(match)
  padded <- matrix(0, n, n)
  padded[seq_len(nrow(w)), seq_len(ncol(w))] <- ifelse(ok, n + 1 + w, 0)
  k <- as.integer(clue::solve_LSAP(padded, maximum = TRUE))[seq_len(nrow(w))]
  j <- which(k <= ncol(w))
  j <- j[ok[cbind(j, k[j])]]
  match[j] <- k[j]
  match
}

scoreNMFBenchmark <- function(fit, window, cosine = .70, occurrence = .01) {
  if (!identical(fit$status, "ok")) stop("Supply a completed fit.")
  valid <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x) && x >= 0 && x <= 1
  if (!valid(cosine) || cosine == 0 || !valid(occurrence)) stop("Invalid scoring threshold.")
  tr <- window$truth; ed <- window$edges
  if (!is.null(names(tr$H)) && !is.null(names(fit$H)) &&
      !identical(names(tr$H), names(fit$H))) stop("Truth and fit sample order differs.")
  if (length(tr$H) != length(fit$H) || ncol(tr$S) != ncol(fit$S) ||
      any(vapply(tr$H, nrow, 0L) != vapply(fit$H, nrow, 0L))) stop("Truth and fit dimensions differ.")
  spectral <- tcrossprod(unit_rows(tr$S), unit_rows(fit$S))
  map <- assign_matches(spectral, spectral >= cosine)
  area <- function(h) do.call(rbind, lapply(h, colSums))
  truth <- area(tr$H); fitted <- area(fit$H)
  called <- fitted > 0
  if (ncol(fitted)) called <- sweep(fitted, 2L, apply(fitted, 2L, max) * occurrence, ">")
  matched <- which(!is.na(map))
  found <- est <- profile <- matrix(0, nrow(truth), ncol(truth))
  found[, matched] <- called[, map[matched], drop = FALSE]
  est[, matched] <- fitted[, map[matched], drop = FALSE]
  tail_calls <- 0L
  for (i in seq_along(fit$H)) {
    time <- tcrossprod(unit_rows(t(tr$H[[i]])), unit_rows(t(fit$H[[i]])))
    profile[i, matched] <- time[cbind(matched, map[matched])]
    extra <- setdiff(which(called[i, ]), stats::na.omit(map[truth[i, ] > 0]))
    if (!is.null(ed) && length(extra)) {
      j <- which(colSums(ed$H[[i]]) >= 1)
      sp <- tcrossprod(unit_rows(ed$S[j, , drop = FALSE]), unit_rows(fit$S[extra, , drop = FALSE]))
      tm <- tcrossprod(unit_rows(t(ed$H[[i]][, j, drop = FALSE])),
                       unit_rows(t(fit$H[[i]][, extra, drop = FALSE])))
      tail_calls <- tail_calls + sum(!is.na(assign_matches((sp + tm)/2, sp >= cosine & tm >= cosine)))
    }
  }
  ij <- which(truth > 0, arr.ind = TRUE)
  details <- data.frame(sample = if (is.null(rownames(truth))) ij[,1] else rownames(truth)[ij[,1]],
    compound = tr$id[ij[,2]], factor = map[ij[,2]], called = as.logical(found[ij]),
    true_area = truth[ij], fitted_area = est[ij], profile_cosine = profile[ij])
  ratio <- details$fitted_area / details$true_area
  error <- 100 * abs(ratio - 1)
  q <- stats::quantile(error[details$called], c(0, .25, .50, .75, 1), names = FALSE)
  tp <- sum(details$called)
  list(summary = data.frame(rank = fit$rank, true_interior = nrow(tr$S), TP = tp,
       FN = nrow(details) - tp, edge_calls = tail_calls, unassigned = sum(called) - tp - tail_calls,
       median_area_error_pct = stats::median(error),
       median_tp_area_error_pct = q[3L], q25_tp_area_error_pct = q[2L],
       q75_tp_area_error_pct = q[4L], min_tp_area_error_pct = q[1L],
       max_tp_area_error_pct = q[5L],
       acid_area_pct = 100 * stats::median(ratio[details$compound %in% window$acid]),
       median_profile_cosine = stats::median(details$profile_cosine)),
       occurrences = details, assignment = map)
}
