f.rots_a <- function() c(-1, 0, (1:9) / 1000, (1:20) / 100, (11:50) / 50, (6:25) / 5)
f.rots_k <- function() c((1:20) * 5, (11:50) * 10, (21:40) * 25, (11:1000) * 100)

f.rots_opt <- function(config, nom, default) {
  if(is.null(config[[nom]])) default else config[[nom]]
}

## NULL if distinct samples - rank < dfr; est: coefficients estimable in this pattern
f.rots_qr <- function(Xs, rows, cx) {
  p <- ncol(Xs)
  qx <- qr(Xs, tol=1e-07)
  r <- qx$rank
  if(r == 0 || length(unique(rows)) - r < cx$dfr) return(NULL)
  piv <- qx$pivot[seq_len(r)]
  xtxi <- matrix(NA_real_, p, p)
  xtxi[piv, piv] <- chol2inv(qx$qr[seq_len(r), seq_len(r), drop=FALSE])
  est <- seq_len(p) %in% piv
  if(r < p) {
    r12 <- backsolve(qx$qr[seq_len(r), seq_len(r), drop=FALSE],
      qx$qr[seq_len(r), (r + 1):p, drop=FALSE])
    est[piv] <- rowSums(abs(r12) > 1e-07) == 0
  }
  xtxi[!est, ] <- NA
  jt <- all(est[cx$tcol])
  cm <- xtxi[cx$tcol, cx$tcol, drop=FALSE]
  list(qx=qx, p=p, r=r, est=est, xd=diag(xtxi), jt=jt, cm=cm,
    sc=if(jt) det(cm)^(1 / (2 * cx$q)) else NA)
}

## yt: obs x features
f.rots_stats <- function(info, yt, cx) {
  g <- ncol(yt)
  b <- matrix(qr.coef(info$qx, yt), nrow=info$p)
  s2 <- colSums(matrix(qr.resid(info$qx, yt), ncol=g)^2) / (nrow(yt) - info$r)
  b[!info$est, ] <- NA
  num <- den <- rep(NA_real_, g)
  if(cx$joint) {
    if(info$jt) {
      bt <- b[cx$tcol, , drop=FALSE]
      num <- sqrt(colSums(bt * solve(info$cm, bt)) / cx$q) * info$sc
      den <- sqrt(s2) * info$sc
    }
  } else {
    num <- b[cx$tcol, ]
    den <- sqrt(s2 * info$xd[cx$tcol])
  }
  list(num=num, den=den, b=b)
}

f.rots_groups <- function(Ys) {
  miss <- is.na(Ys)
  key <- if(any(miss)) apply(miss, 1, function(r) paste(which(r), collapse=",")) else
    rep("", nrow(Ys))
  list(miss=miss, groups=split(seq_len(nrow(Ys)), key))
}

## rows: source sample of each row of Xs
f.rots_fit <- function(Xs, Ys, rows, cx) {
  num <- den <- rep(NA_real_, nrow(Ys))
  b <- matrix(NA_real_, ncol(Xs), nrow(Ys))
  pg <- f.rots_groups(Ys)
  for(g in pg$groups) {
    ok <- !pg$miss[g[1], ]
    if(!any(ok)) next
    info <- f.rots_qr(Xs[ok, , drop=FALSE], rows[ok], cx)
    if(is.null(info)) next
    s <- f.rots_stats(info, t(Ys[g, ok, drop=FALSE]), cx)
    num[g] <- s$num
    den[g] <- s$den
    b[, g] <- s$b
  }
  list(num=num, den=den, b=b)
}

## fl_wild: design fixed, so QR, full and reduced fits cached per missingness pattern
f.rots_cache <- function(cx) {
  pg <- f.rots_groups(cx$Y)
  lapply(pg$groups, function(g) {
    ok <- which(!pg$miss[g[1], ])
    if(!length(ok)) return(NULL)
    info <- f.rots_qr(cx$Xz[ok, , drop=FALSE], ok, cx)
    if(is.null(info) || !(if(cx$joint) info$jt else info$est[cx$tcol])) return(NULL)
    yt <- t(cx$Y[g, ok, drop=FALSE])
    fit <- qr.fitted(info$qx, yt)
    h <- rowSums(qr.Q(info$qx)[, seq_len(info$r), drop=FALSE]^2)
    adj <- (yt - fit) / sqrt(pmax(1 - h, 0))
    adj[h > 1 - 1e-10, ] <- 0
    Xr <- cx$Xz[ok, -cx$tcol, drop=FALSE]
    fr <- if(ncol(Xr)) qr.fitted(qr(Xr, tol=1e-07), yt) else 0 * yt
    list(g=g, ok=ok, info=info, fit=fit, adj=adj, fr=fr, res=yt - fr)
  })
}

f.rots_draw <- function(b, kind, cx) {
  if(kind %in% "free_boot") {
    i <- cx$boot[, b]
    return(f.rots_fit(cx$Xz[i, , drop=FALSE], cx$Y[, i, drop=FALSE], i, cx)[1:2])
  }
  if(kind %in% "free_null") {
    return(f.rots_fit(cx$Xz[cx$perm[, b], , drop=FALSE], cx$Y, seq_len(cx$n), cx)[1:2])
  }
  pv <- cx$perm[, b]
  num <- den <- rep(NA_real_, cx$m)
  for(gr in cx$groups) {
    if(is.null(gr)) next
    yt <- if(kind %in% "wild") {
      gr$fit + gr$adj * cx$signs[gr$ok, b]
    } else {
      gr$fr + gr$res[match(pv[pv %in% gr$ok], gr$ok), , drop=FALSE]
    }
    s <- f.rots_stats(gr$info, yt, cx)
    num[gr$g] <- s$num
    den[gr$g] <- s$den
  }
  list(num=num, den=den)
}

## in chunks of 2 * cores, for progress
f.rots_map <- function(X, FUN, label, cores, config, ...) {
  out <- vector("list", length(X))
  t_last <- Sys.time()
  for(ch in split(seq_along(X), ceiling(seq_along(X) / (2 * cores)))) {
    out[ch] <- if(cores > 1) {
      parallel::mclapply(X[ch], FUN, ..., mc.cores=cores)
    } else {
      lapply(X[ch], function(x) try(FUN(x, ...), silent=TRUE))
    }
    bad <- vapply(out[ch], function(o) is.null(o) || inherits(o, "try-error"), NA)
    if(any(bad)) {
      f.err("test_rots_turbo:", label, "failed or worker killed:",
        format(out[ch][[which(bad)[1]]]), config=config)
    }
    if(as.numeric(difftime(Sys.time(), t_last, units="secs")) > 15) {
      f.msg("test_rots_turbo:", label, max(ch), "of", length(X), config=config)
      t_last <- Sys.time()
    }
  }
  out
}

f.rots_resample <- function(kind, cx, config) {
  out <- f.rots_map(seq_len(cx$B), f.rots_draw, kind, cx$cores, config,
    kind=kind, cx=cx)
  list(num=sapply(out, `[[`, "num"), den=sapply(out, `[[`, "den"))
}

## a feature is in both top-k lists iff the larger of its two ranks is <= k
f.rots_ztable <- function(a, f0, rb, rn, k_test) {
  dd <- function(nu, de) if(a == -1) nu else nu / (a + de)
  ro <- rank(-abs(dd(f0$num, f0$den)))
  frac <- function(r) {
    matrix(sapply(seq_len(ncol(r$num)), function(b) {
      mx <- sort(pmax(ro, rank(-abs(dd(r$num[, b], r$den[, b])))))
      findInterval(k_test, mx) / k_test
    }), nrow=length(k_test))
  }
  fb <- frac(rb)
  fn <- frac(rn)
  (apply(fb, 1, mean) - apply(fn, 1, mean)) / apply(fb, 1, stats::sd)
}

## first maximum in column-major order, as ROTS; a = -1: numerator alone
f.rots_select <- function(zt, k_test) {
  zt[is.infinite(zt)] <- NA
  sel <- which(zt == max(zt[is.finite(zt)]), arr.ind=TRUE)
  if(length(sel) > 2) sel <- sel[1, ]
  a1 <- f.rots_a()[sel[1]]
  a2 <- 1
  if(a1 == -1) {
    a1 <- 1
    a2 <- 0
  }
  list(a1=a1, a2=a2, k=k_test[sel[2]])
}

f.rots_pval <- function(d, dnull) {
  nul <- sort(abs(dnull[!is.na(dnull)]))
  cnt <- length(nul) - findInterval(abs(d), nul, left.open=TRUE)
  list(pval=(cnt + 1) / (length(nul) + 1), nnull=length(nul))
}

## ROTS's FDR: median over null columns of (# |null| >= |d|) / rank, capped, monotone
f.rots_fdr <- function(d, dnull) {
  out <- rep(NA_real_, length(d))
  ok <- which(!is.na(d))
  o <- ok[order(abs(d[ok]), decreasing=TRUE)]
  a <- abs(d[o])
  fr <- apply(dnull, 2, function(x) {
    nul <- sort(abs(x[!is.na(x)]))
    (length(nul) - findInterval(a, nul, left.open=TRUE)) / seq_along(a)
  })
  f <- pmin(apply(matrix(fr, length(a)), 1, stats::median), 1)
  out[o] <- rev(cummin(rev(f)))
  out
}

f.lmROTSturbo <- function(Y, Xz, tcol, B, K, resample, cores, dfr, config) {

  m <- nrow(Y)
  n <- ncol(Y)
  if(is.na(K)) K <- floor(m / 4)
  if(K > m) {
    f.err("test_rots_turbo: config$test_rots_K", K, "exceeds the", m, "features",
      config=config)
  }
  k_test <- f.rots_k()[f.rots_k() < K]
  if(!length(k_test)) {
    f.err("test_rots_turbo: top list size K", K, "leaves no size to try below it;",
      "needs K >= 6, so at least 24 features when config$test_rots_K is NA; features:", m,
      config=config)
  }

  cx <- list(Y=Y, Xz=Xz, tcol=tcol, q=length(tcol), joint=length(tcol) > 1, dfr=dfr,
    n=n, m=m, B=B, cores=cores)
  cx$boot <- sapply(1:B, function(x) sample(1:n, n, replace=TRUE))
  cx$perm <- sapply(1:B, function(x) sample(1:n, n, replace=FALSE))
  cx$signs <- matrix(sample(c(-1, 1), n * B, replace=TRUE), n, B)

  f0 <- f.rots_fit(Xz, Y, seq_len(n), cx)
  if(resample %in% "free") {
    rb <- f.rots_resample("free_boot", cx, config)
    rn <- f.rots_resample("free_null", cx, config)
  } else {
    cx$groups <- f.rots_cache(cx)
    f.msg("test_rots_turbo: missingness patterns:", length(cx$groups), "; testable:",
      sum(!vapply(cx$groups, is.null, NA)), config=config)
    rb <- f.rots_resample("wild", cx, config)
    rn <- f.rots_resample("fl", cx, config)
  }

  zt <- do.call("rbind", f.rots_map(f.rots_a(), f.rots_ztable, "ztable", cx$cores,
    config,
    f0=f0, rb=rb, rn=rn, k_test=k_test))
  s <- f.rots_select(zt, k_test)

  d <- f0$num / (s$a1 + s$a2 * f0$den)
  dnull <- rn$num / (s$a1 + s$a2 * rn$den)
  ro <- rank(-abs(d))
  ov <- function(r) sapply(seq_len(B), function(b) {
    sum(pmax(ro, rank(-abs(r$num[, b] / (s$a1 + s$a2 * r$den[, b])))) <= s$k) / s$k
  })
  ob <- ov(rb)
  pv <- f.rots_pval(d, dnull)

  hits <- data.frame(feature=rownames(Y), num=f0$num, den=f0$den, d=d, pval=pv$pval,
    p.adj=stats::p.adjust(pv$pval, "BH"), fdr_rots=f.rots_fdr(d, dnull))
  fit <- list(resample=resample, B=B, K=K, a1=s$a1, a2=s$a2, k=s$k, R=mean(ob),
    Z=(mean(ob) - mean(ov(rn))) / stats::sd(ob), nnull=pv$nnull,
    ztable=data.frame(a=rep(f.rots_a(), times=ncol(zt)), k=rep(k_test, each=nrow(zt)),
      z=as.vector(zt)))
  list(hits=hits, fit=fit, b=f0$b)
}

#' Hypothesis testing using a reproducibility-optimized statistic
#' @description
#'   A fixed and faster version of the linear model ROTS (\code{ROTS::ROTS()} with a
#'     formula): the statistic \code{d = num / (a1 + a2 * den)}, with \code{a1}, \code{a2}
#'     and top list size \code{k} chosen, as in ROTS, to maximize the reproducibility
#'     \code{Z} of top lists across bootstrap versus null resamples.
#' @details
#'   Differences from \code{ROTS::ROTS()}, so results differ from it:
#'   \itemize{
#'     \item Resampling, \code{config$test_rots_resample}: \code{"fl_wild"} (default) draws
#'       the null by Freedman-Lane permutation of reduced model residuals and the
#'       bootstrap by wild bootstrap (Rademacher signs, leverage-adjusted residuals);
#'       \code{"free"} resamples samples, as ROTS does.
#'     \item Each feature is fit to its observed samples, with one QR decomposition per
#'       pattern of missing values; features with fewer than
#'       \code{max(2, config$df_resid_min)} residual df, or a non-estimable test, get NA.
#'     \item p-values are \code{(count + 1) / (nnull + 1)} against pooled null
#'       statistics; \code{p.adj} (BH) is primary, \code{fdr_rots} is ROTS's FDR.
#'     \item One test per run: one design column, a contrast, or a joint test of several
#'       columns, with \code{num = sqrt(b' C^-1 b / q) s}, \code{den = sigma s},
#'       \code{C} the unscaled covariance of the \code{q} tested coefficients \code{b}, and
#'       \code{s = det(C)^(1 / 2q)}; for one column \code{num} is the coefficient.
#'   }
#'   Draws use the session RNG, so call \code{set.seed()} first. Features near the
#'     significance cutoff can change with the seed. As for any permutation null, p-values
#'     are conservative when many features are strongly affected.
#'   Parallel over \code{h0testr::get_cores(config)} forked workers. With a multithreaded
#'     BLAS and \code{n_cores > 1}, set e.g. \code{OPENBLAS_NUM_THREADS=1}.
#' @param state List with \code{expression} (log-scale matrix), \code{features} and
#'   \code{samples}, as for \code{h0testr::test_lm()}.
#' @param config List as for \code{h0testr::test_lm()}, also using:
#'   \tabular{ll}{
#'     \code{test_rots_B} \tab Resamples, at least 2; default 1000. \cr
#'     \code{test_rots_K} \tab Largest top list size; \code{NA}: a quarter of features. \cr
#'     \code{test_rots_resample} \tab \code{"fl_wild"} (default) or \code{"free"}. \cr
#'     \code{n_cores} \tab Workers; see \code{h0testr::get_cores()}. \cr
#'   }
#' @return List with \code{$hits}, a data.frame with \code{feature}, \code{num},
#'   \code{den}, \code{d} (the statistic), \code{pval}, \code{p.adj}, \code{fdr_rots}, the
#'   coefficients under test (as for \code{h0testr::test_lm()}), then feature metadata; and
#'   \code{$fit}, a list with \code{resample}, \code{B}, \code{K}, selected \code{a1},
#'   \code{a2}, \code{k}, their reproducibility \code{R} and \code{Z}, null size
#'   \code{nnull}, and \code{ztable} (\code{Z} for every \code{a}, \code{k} tried;
#'   \code{a = -1} means \code{d = num}).
#' @references
#'   Suomi T, et al. (2017) ROTS: An R package for reproducibility-optimized statistical
#'     testing. PLoS Comput Biol 13:e1005562.
#'   Elo LL, et al. (2008) Reproducibility-optimized test statistic for ranking genes in
#'     microarray studies. IEEE/ACM Trans Comput Biol Bioinform 5:423-431.
#'   Freedman D, Lane D (1983) A nonstochastic interpretation of reported significance
#'     levels. J Bus Econ Stat 1:292-298.
#'   Mammen E (1993) Bootstrap and wild bootstrap for high dimensional linear models.
#'     Ann Stat 21:255-285.
#' @examples
#' set.seed(101)
#' samps <- h0testr::sim_samples(factors=list(condition=c("placebo", "drug")),
#'   n_per_cell=6)
#' sim <- h0testr::sim_design(samps, frm=~condition, test_term="condition", n_genes=100,
#'   n_genes_signif=10, effects=2)
#' state <- sim$state
#' state$expression <- log2(state$expression + 1)
#' config <- sim$config
#' config$is_log_transformed <- TRUE
#' config$test_rots_B <- 50
#' out <- h0testr::init_state(state, config, minimal=TRUE)
#' out$state <- h0testr::filter_features_by_formula(out$state, out$config)
#'
#' res <- h0testr::test_rots_turbo(out$state, out$config)
#' head(res$hits[order(res$hits$pval), ])
#' res$fit[c("a1", "a2", "k", "Z")]
#'
#' out$config$test_rots_resample <- "free"
#' res <- h0testr::test_rots_turbo(out$state, out$config)
#' @export

test_rots_turbo <- function(state, config) {

  check_config(config)
  f.check_state(state, config)
  state <- f.relevel_state_covariates(state, config, caller="test_rots_turbo")
  design <- f.design_test_cols(state, config)
  X <- design$X
  ct <- design$cols_test

  ## contrast: reparameterize so one column of Xz carries it
  Ai <- diag(ncol(X))
  tcol <- ct
  if(!is.null(design$contrast)) {
    tcol <- which.max(abs(design$contrast))
    A <- Ai
    A[tcol, ] <- design$contrast
    Ai <- solve(A)
  }
  Xz <- X %*% Ai

  B <- f.rots_opt(config, "test_rots_B", 1000)
  K <- f.rots_opt(config, "test_rots_K", NA)
  resample <- f.rots_opt(config, "test_rots_resample", "fl_wild")
  dfr <- max(2, f.rots_opt(config, "df_resid_min", 2))
  cores <- get_cores(config)

  f.msg("test_rots_turbo:", f.test_label(design, config), "; resample:", resample,
    "; B:", B, "; K:", if(is.na(K)) "NA" else K, "; cores:", cores, "; features:",
    nrow(state$expression), config=config)

  res <- f.lmROTSturbo(state$expression, Xz, tcol, B, K, resample, cores, dfr, config)

  coefs <- t(Ai[ct, ct, drop=FALSE] %*% res$b[ct, , drop=FALSE])
  dimnames(coefs) <- list(rownames(state$expression), colnames(X)[ct])
  nom <- ifelse(colnames(coefs) %in% "(Intercept)", "Intercept", make.names(colnames(coefs)))
  hits <- cbind(res$hits, stats::setNames(as.data.frame(coefs), nom))

  tmp <- state$features
  rownames(tmp) <- tmp[[config$feat_col]]
  hits <- cbind(hits, tmp[hits$feature, , drop=FALSE])
  rownames(hits) <- NULL

  list(hits=hits, fit=res$fit, coefs=coefs)
}
