## Tests h0testr::test_rots_turbo(), get_cores() and their config fields; optionally checks
##   an exact match with the pilot script it was ported from.

usage <- function(msg=NULL) {
  if(!is.null(msg)) cat("ERROR:", msg, "\n\n", file=stderr())
  cat(
    "Test test_method \"rots_turbo\": config checks, get_cores(), engine edge cases, a",
    "typical run through test_h0() against test_lm(), tune() survival, and optionally an",
    "exact match with the pilot script.",
    "",
    "Usage: Rscript test_rots_turbo.R <r_dir> [--seed=<int>] [--pilot=<R>] [--prep=<rds>]",
    "",
    "Required positional arguments:",
    "  <r_dir>  h0testr R/ source directory; all .R files there are sourced.",
    "",
    "Optional named arguments:",
    "  --seed=<int>   seed for simulated fixtures; default 101.",
    "  --pilot=<R>    pilot script (claude.rots_pilot.*.R); with --prep, runs the match.",
    "  --prep=<rds>   pilot prep file with expr, samples, frm, term, refs.",
    "",
    "Output: 'PASS: <what>' or 'FAIL: <what>' per assertion on stdout, section headers",
    "  with elapsed seconds, and a final count. Exit 0 all passed, 1 any failed, 2 usage.",
    "",
    "Examples:",
    "  Rscript test_rots_turbo.R ../../R",
    "  Rscript test_rots_turbo.R C:/path/to/h0testr/R --seed=7",
    "  Rscript test_rots_turbo.R ../../R --pilot=rots/claude.rots_pilot.20261104.R \\",
    "    --prep=rots/prep/pr.log2.none.term.rds",
    "",
    sep="\n", file=stderr()
  )
  quit(save="no", status=2)
}

args <- commandArgs(trailingOnly=TRUE)
if(length(args) < 1 || length(args) > 4) usage("wrong number of arguments")
r_dir <- args[1]
if(!dir.exists(r_dir)) usage(paste("r_dir not a directory:", r_dir))
opt <- list(seed="101", pilot="", prep="")
for(a in args[-1]) {
  key <- sub("^--([a-z]+)=.*$", "\\1", a)
  if(!grepl("^--[a-z]+=", a) || !(key %in% names(opt))) usage(paste("unrecognized:", a))
  opt[[key]] <- sub("^--[a-z]+=", "", a)
}
seed <- suppressWarnings(as.integer(opt$seed))
if(is.na(seed)) usage(paste("--seed not an integer:", opt$seed))
if(xor(nzchar(opt$pilot), nzchar(opt$prep))) usage("--pilot and --prep go together")
for(f in c(opt$pilot, opt$prep)) if(nzchar(f) && !file.exists(f)) usage(paste("no file:", f))

for(f in list.files(r_dir, pattern="[.]R$", full.names=TRUE)) source(f)

log_file <- tempfile(fileext=".log")
n_pass <- 0
n_fail <- 0
t0 <- Sys.time()

report <- function(ok, msg) {
  if(isTRUE(ok)) {
    n_pass <<- n_pass + 1
    cat("PASS:", msg, "\n")
  } else {
    n_fail <<- n_fail + 1
    cat("FAIL:", msg, "\n")
  }
  utils::flush.console()
}
section <- function(msg) {
  cat("\n##", msg, "; elapsed:",
    round(as.numeric(difftime(Sys.time(), t0, units="secs"))), "s\n")
  utils::flush.console()
}
threw <- function(expr) inherits(try(expr, silent=TRUE), "try-error")
near <- function(a, b, tol=1e-8) isTRUE(all.equal(as.numeric(a), as.numeric(b),
  tolerance=tol))

###############################################################################
section("get_cores")

report(get_cores() %in% 1L, "no n_cores: 1")
report(get_cores(list(n_cores=3)) %in% 3L, "n_cores=3: 3")
nc <- get_cores(list(n_cores=NA))
report(is.integer(nc) && nc >= 1, paste("n_cores=NA: detects", nc))
old <- Sys.getenv("SLURM_CPUS_PER_TASK", unset=NA)
Sys.setenv(SLURM_CPUS_PER_TASK="1")
report(get_cores(list(n_cores=NA)) %in% 1L, "n_cores=NA honors SLURM_CPUS_PER_TASK=1")
if(is.na(old)) Sys.unsetenv("SLURM_CPUS_PER_TASK") else Sys.setenv(SLURM_CPUS_PER_TASK=old)

###############################################################################
section("check_config fields")

cc <- function(...) !threw(suppressMessages(check_config(c(list(log_file=log_file),
  list(...)))))
report(cc(test_method="rots_turbo"), "test_method rots_turbo accepted")
report(cc(n_cores=NA) && cc(n_cores=1) && cc(n_cores=8), "n_cores NA, 1, 8 accepted")
report(!cc(n_cores=0) && !cc(n_cores=1.5) && !cc(n_cores="2") && !cc(n_cores=c(1, 2)) &&
  !cc(n_cores=Inf), "n_cores 0, 1.5, '2', c(1,2), Inf refused")
report(cc(test_rots_B=2) && cc(test_rots_B=1000), "test_rots_B 2, 1000 accepted")
report(!cc(test_rots_B=1) && !cc(test_rots_B=2.5) && !cc(test_rots_B=NA) &&
  !cc(test_rots_B="10"), "test_rots_B 1, 2.5, NA, '10' refused")
report(cc(test_rots_K=NA) && cc(test_rots_K=6), "test_rots_K NA, 6 accepted")
report(!cc(test_rots_K=5) && !cc(test_rots_K=10.5) && !cc(test_rots_K=-1),
  "test_rots_K 5, 10.5, -1 refused")
report(cc(test_rots_resample="free") && cc(test_rots_resample="fl_wild"),
  "test_rots_resample free, fl_wild accepted")
report(!cc(test_rots_resample="wild") && !cc(test_rots_resample=NA_character_),
  "test_rots_resample wild, NA refused")
report(all(c("test_rots_B", "test_rots_K", "test_rots_resample", "n_cores") %in%
  names(new_config())), "new_config() has the new fields")
report(!threw(suppressMessages(check_config(new_config()))), "new_config() passes")

###############################################################################
section("fixture")

set.seed(seed)
samps <- sim_samples(factors=list(condition=c("a", "b", "c")), n_per_cell=5)
sim <- sim_design(samps, frm=~condition, test_term="condition", n_genes=80,
  n_genes_signif=15, effects=2)
state <- sim$state
state$expression <- log2(state$expression + 1)
config <- sim$config
config$is_log_transformed <- TRUE
config$log_file <- log_file
config$test_rots_B <- 30
out <- suppressMessages(init_state(state, config, minimal=TRUE))
st <- out$state
cf <- out$config
m <- nrow(st$expression)
report(m >= 24, paste("fixture has", m, "features"))
ids <- rownames(st$expression)
cond <- st$samples$condition

rt <- function(st, cf, s=seed) {
  set.seed(s)
  try(suppressMessages(test_rots_turbo(st, cf)), silent=TRUE)
}

###############################################################################
section("engine edge cases")

r1 <- rt(st, cf)
report(!inherits(r1, "try-error"), "default run returns")
nom <- c("feature", "num", "den", "d", "pval", "p.adj", "fdr_rots")
report(!inherits(r1, "try-error") && all(nom %in% names(r1$hits)) &&
  nrow(r1$hits) %in% m, "hits has expected columns and one row per feature")
report(!inherits(r1, "try-error") && all(c("resample", "B", "K", "a1", "a2", "k", "R", "Z",
  "nnull", "ztable") %in% names(r1$fit)) && r1$fit$K %in% floor(m / 4),
  "fit has expected elements; K defaults to floor(m / 4)")
report(!inherits(r1, "try-error") && all(r1$hits$pval > 0 & r1$hits$pval <= 1, na.rm=TRUE) &&
  near(r1$hits$p.adj, stats::p.adjust(r1$hits$pval, "BH")), "pval in (0,1]; p.adj is BH")
r1b <- rt(st, cf)
report(!inherits(r1b, "try-error") && identical(r1$hits$d, r1b$hits$d) &&
  identical(r1$hits$pval, r1b$hits$pval), "same seed, same result")

c2 <- cf
c2$test_rots_B <- 2
report(!inherits(rt(st, c2), "try-error"), "B=2 runs")
c2 <- cf
c2$test_rots_K <- m + 1
report(inherits(rt(st, c2), "try-error"), "K > features refused")
c2$test_rots_K <- 6
r6 <- rt(st, c2)
report(!inherits(r6, "try-error") && r6$fit$k %in% 5, "K=6 runs with k=5")

s2 <- st
s2$expression <- s2$expression[1:20, ]
s2$features <- s2$features[s2$features[[cf$feat_col]] %in% rownames(s2$expression), ,
  drop=FALSE]
report(inherits(rt(s2, cf), "try-error"), "20 features with K=NA refused")

s3 <- st
s3$expression[1, ] <- NA
s3$expression[2, -(1:3)] <- NA
s3$expression[3, cond %in% "c"] <- NA
r3 <- rt(s3, cf)
report(!inherits(r3, "try-error"), "runs with NA features")
if(!inherits(r3, "try-error")) {
  h <- r3$hits[match(ids[1:3], r3$hits$feature), ]
  report(all(is.na(h$d[1:2])) && all(is.na(h$pval[1:2])),
    "all-NA feature and too-few-df feature give NA")
  report(is.na(h$d[3]) && is.na(h$pval[3]), "joint test missing a level gives NA")
  na0 <- sum(is.na(r1$hits$pval[!(r1$hits$feature %in% ids[1:3])]))
  report(sum(!is.na(r3$hits$pval)) %in% (m - 3L - na0) &&
    near(r3$hits$p.adj, stats::p.adjust(r3$hits$pval, "BH")), "others tested; BH over them")
}

cc3 <- cf
cc3$test_term <- ""
cc3$contrast <- "conditionb"
r4 <- rt(s3, cc3)
report(!inherits(r4, "try-error") && !is.na(r4$hits$d[match(ids[3], r4$hits$feature)]),
  "contrast b vs a estimable without level c")
cc3$contrast <- "conditionb - conditionc"
r4 <- rt(s3, cc3)
report(!inherits(r4, "try-error") && is.na(r4$hits$d[match(ids[3], r4$hits$feature)]),
  "contrast b vs c not estimable without level c: NA")

c2 <- cf
c2$test_rots_resample <- "free"
r5 <- rt(s3, c2)
report(!inherits(r5, "try-error") && r5$fit$resample %in% "free" &&
  identical(is.na(r5$hits$pval), is.na(r3$hits$pval)), "free runs, same NA features")

if(.Platform$OS.type != "windows") {
  c2 <- cf
  c2$n_cores <- 2
  r7 <- rt(s3, c2)
  report(!inherits(r7, "try-error") && identical(r7$hits$d, r3$hits$d) &&
    identical(r7$hits$pval, r3$hits$pval) && identical(r7$fit$ztable, r3$fit$ztable),
    "n_cores=2 identical to n_cores=1")
  c2$test_rots_resample <- "free"
  r8 <- rt(s3, c2)
  report(!inherits(r8, "try-error") && identical(r8$hits$pval, r5$hits$pval),
    "free: n_cores=2 identical to n_cores=1")
}

###############################################################################
section("typical case via test_h0, against test_lm")

cmp <- function(sx, cfx, what) {
  set.seed(seed)
  a <- try(suppressMessages(test_h0(sx, cfx, method="rots_turbo")), silent=TRUE)
  b <- try(suppressMessages(test_h0(sx, cfx, method="lm")), silent=TRUE)
  ok <- !inherits(a, "try-error") && !inherits(b, "try-error")
  report(ok, paste(what, ": test_h0 runs both"))
  if(!ok) return(NULL)
  sa <- a$standard
  sb <- b$standard[match(sa$feature, b$standard$feature), ]
  report(all(c("feature", "expr", "logfc", "stat", "pval", "adj_pval") %in% names(sa)) &&
    !is.unsorted(sa$pval, na.rm=TRUE), paste(what, ": standard table, sorted by pval"))
  i <- !is.na(sa$pval)
  report(near(sa$logfc[i], sb$logfc[i]) && near(sa$expr, sb$expr),
    paste(what, ": logfc and expr match lm"))
  report(stats::cor(-log10(sa$pval[i]), -log10(sb$pval[i]), method="spearman") > 0.7,
    paste(what, ": p-values rank like lm's"))
  a
}
a1 <- cmp(s3, cf, "joint term")
cc3$contrast <- "conditionb - conditionc"
a2 <- cmp(s3, cc3, "contrast")
j <- !(cond %in% "c")
s4 <- s3
s4$expression <- s3$expression[, j]
s4$samples <- s3$samples[j, , drop=FALSE]
s4$samples$condition <- droplevels(s4$samples$condition)
c1 <- cf
if(!is.null(c1$factor_levels)) c1$factor_levels$condition <- c("a", "b")
a3 <- cmp(s4, c1, "single column")
report(!is.null(a1) && !is.null(a1$fit$ztable), "test_h0 passes the fit through")

###############################################################################
section("tune() survives a failing rots_turbo")

extdata <- file.path(dirname(r_dir), "inst", "extdata")
cfg <- new_config()
cfg$log_file <- log_file
cfg$dir_out <- tempdir()
cfg$dir_in <- extdata
cfg$feature_file_in <- "features.tsv"
cfg$sample_file_in <- "samples.tsv"
cfg$data_file_in <- "expression.tsv"
cfg$feat_id_col <- cfg$gene_id_col <- "feature_id"
cfg$obs_id_col <- cfg$sample_id_col <- "observation_id"
cfg$frm <- ~condition
cfg$test_term <- "condition"
cfg$reference_levels <- c(condition="placebo")
cfg$n_features_min <- 10
cfg$test_rots_B <- 10
cfg$test_rots_K <- 1000
tu <- try(suppressWarnings(suppressMessages(tune(cfg, normalization_methods="log2",
  impute_methods="none", test_methods=c("lm", "rots_turbo")))), silent=TRUE)
if(inherits(tu, "try-error")) cat(tu)
report(!inherits(tu, "try-error") && is.data.frame(tu) &&
  is.na(tu$nhits[tu$test %in% "rots_turbo"][1]) && !is.na(tu$nhits[tu$test %in% "lm"][1]),
  "tune() gives an NA row when rots_turbo fails")
cfg$test_rots_K <- NA
tu <- try(suppressWarnings(suppressMessages(tune(cfg, normalization_methods="log2",
  impute_methods="none", test_methods="rots_turbo"))), silent=TRUE)
if(inherits(tu, "try-error")) cat(tu)
report(!inherits(tu, "try-error") && is.data.frame(tu) && !is.na(tu$nhits[1]),
  "tune() runs rots_turbo on demo data")

###############################################################################
if(nzchar(opt$pilot)) {
  section("exact match with the pilot")
  prep <- readRDS(opt$prep)
  nf <- 400
  ps <- prep$samples
  ps$obs <- colnames(prep$expr)
  pst <- list(expression=prep$expr[1:nf, ], samples=ps,
    features=data.frame(feature=rownames(prep$expr)[1:nf]))
  pcf <- list(frm=prep$frm, test_term=prep$term, contrast="", feat_col="feature",
    feat_id_col="feature", gene_id_col="feature", obs_col="obs", obs_id_col="obs",
    sample_id_col="obs", reference_levels=prep$refs, is_log_transformed=TRUE, log_file=log_file,
    test_rots_B=20)
  pout <- suppressMessages(init_state(pst, pcf, minimal=TRUE))
  report(identical(dim(pout$state$expression), dim(pst$expression)) &&
    identical(colnames(pout$state$expression), ps$obs), "init_state keeps prep layout")
  X <- stats::model.matrix(prep$frm, prep$samples)
  tc <- colnames(X)[attr(X, "assign") %in% match(prep$term,
    attr(stats::terms(prep$frm), "term.labels"))]
  runs <- list(joint=list(con="", tg=paste0(prep$term, "(joint)")),
    contrast=list(con=paste(tc[1], "-", tc[2]), tg=paste(tc[1], "-", tc[2])))
  for(nm in names(runs)) {
    pre <- file.path(tempdir(), paste0("pilot.", nm))
    pargs <- c("--vanilla", opt$pilot, opt$prep, pre, "--B=20", "--seed=3", "--cores=1",
      paste0("--features=", nf), if(nzchar(runs[[nm]]$con)) paste0("--contrast=",
      runs[[nm]]$con))
    rc <- system2(file.path(R.home("bin"), "Rscript"), shQuote(pargs), stdout=FALSE)
    report(rc %in% 0, paste(nm, ": pilot runs"))
    if(!(rc %in% 0)) next
    pf <- utils::read.delim(paste0(pre, ".features.tsv"))
    pf <- pf[pf$target %in% runs[[nm]]$tg, ]
    po <- utils::read.delim(paste0(pre, ".opt.tsv"))
    po <- po[po$target %in% runs[[nm]]$tg, ]
    ec <- pout$config
    if(nzchar(runs[[nm]]$con)) {
      ec$test_term <- ""
      ec$contrast <- runs[[nm]]$con
    }
    set.seed(3)
    r <- try(suppressMessages(test_rots_turbo(pout$state, ec)), silent=TRUE)
    report(!inherits(r, "try-error"), paste(nm, ": engine runs"))
    if(inherits(r, "try-error")) next
    h <- r$hits[match(pf$feature, r$hits$feature), ]
    report(near(h$d, pf$d) && near(h$pval, pf$pval) && near(h$fdr_rots, pf$fdr_rots) &&
      near(h$p.adj, pf$adj_pval), paste(nm, ": d, pval, p.adj, fdr_rots match pilot"))
    report(near(c(r$fit$a1, r$fit$a2, r$fit$k, r$fit$Z, r$fit$R),
      c(po$a1, po$a2, po$k, po$Z, po$R)), paste(nm, ": a1, a2, k, Z, R match pilot"))
    unlink(Sys.glob(paste0(pre, ".*")))
  }
}

unlink(log_file)
cat("\nDONE: pass", n_pass, "; fail", n_fail, "; elapsed",
  round(as.numeric(difftime(Sys.time(), t0, units="secs"))), "s\n")
quit(save="no", status=if(n_fail > 0) 1 else 0)
