#!/usr/bin/env Rscript
# fgsea of every LV against every term file, p and leading-edge size as binary LV x term matrices (PLAN 2.3).
# Rankings: raw_p1 (PhenoPLIER's: raw loadings, gseaParam 1), log1p_p1, rank0 (gseaParam 0, ties in random order;
# zero loadings left in gene-name order make every shuffled LV 'significant').
suppressPackageStartupMessages({
  library(fgsea)
  library(parallel)
})
`%||%` <- function(x, y) if (is.null(x)) y else x
argv <- commandArgs(trailingOnly = TRUE)
keys <- sub("^--", "", argv[seq(1, length(argv), 2)])
args <- setNames(as.list(argv[seq(2, length(argv), 2)]), gsub("-", "_", keys))
need <- function(k) if (is.null(args[[k]])) stop("Missing --", k) else args[[k]]
ranking <- need("ranking")
seed <- as.integer(need("seed"))
cores <- as.integer(need("cores"))
groups <- strsplit(args$groups %||% "all", ",", fixed = TRUE)[[1]]
out <- need("out_dir")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

genes <- readLines(need("genes"))
lvs <- read.csv(need("lvs"), stringsAsFactors = FALSE)
rows <- if (identical(groups, "all")) seq_len(nrow(lvs)) else which(lvs$group %in% groups | (("seed" %in% groups) & lvs$seed_rep == 1))
con <- file(need("matrix"), "rb")
X <- matrix(readBin(con, "double", n = nrow(lvs) * length(genes), size = 4, endian = "little"), nrow = length(genes))
close(con)
stopifnot(length(X) == nrow(lvs) * length(genes), length(rows) > 0)

read_terms <- function(path) {
  rec <- strsplit(readLines(path), "\t", fixed = TRUE)
  setNames(lapply(rec, `[`, -1L), vapply(rec, `[[`, "", 1L))
}

stat <- function(i) {
  v <- X[, i]
  switch(ranking,
    raw_p1 = v,
    log1p_p1 = log1p(v),
    rank0 = {
      o <- sample(length(v))
      r <- numeric(length(v))
      r[o] <- rank(v[o], ties.method = "first")
      r
    },
    stop("Unknown ranking ", ranking)
  )
}
param <- if (ranking == "rank0") 0 else 1

stats_by_db <- list()
for (arg in grep("^terms_", names(args), value = TRUE)) {
  db <- sub("^terms_", "", arg)
  terms <- read_terms(args[[arg]])
  one <- function(i) {
    t0 <- proc.time()[["elapsed"]]
    set.seed(seed * 100003L + i)
    st <- setNames(stat(i), genes)
    set.seed(seed * 100003L + i + 1L)
    r <- suppressWarnings(fgseaMultilevel(terms, st, scoreType = "pos", eps = 1e-10, gseaParam = param,
                                          nproc = 1, BPPARAM = BiocParallel::SerialParam()))
    r <- r[match(names(terms), r$pathway)]
    list(p = r$pval, le = lengths(r$leadingEdge), el = proc.time()[["elapsed"]] - t0)
  }
  # A worker can die inside fgsea's native code (heap corruption, seen once in ~3,000 fits, not reproducible on
  # the LV that died). Failed LVs are redone serially with the same seed, so a retry gives the same numbers as a
  # worker that had not died; a random 10% of the LVs is also computed twice and must match bit for bit.
  failed <- function(r) is.null(r) || inherits(r, "try-error")
  # mclapply runs a single job in-process, where a crash would kill the parent: fork it explicitly
  pass <- function(idx, n_cores) suppressWarnings(if (length(idx) > 1L) {
    mclapply(idx, one, mc.cores = n_cores, mc.preschedule = FALSE)
  } else {
    list(mccollect(mcparallel(one(idx)))[[1L]])
  })
  res <- pass(rows, cores)
  n_failed <- sum(vapply(res, failed, TRUE))
  for (attempt in 1:3) {
    bad <- which(vapply(res, failed, TRUE))
    if (!length(bad)) break
    message(db, " ", ranking, ": retrying ", length(bad), " LVs that a worker did not return: ", paste(lvs$lv[rows[bad]], collapse = ","))
    res[bad] <- pass(rows[bad], 2L)
  }
  if (any(vapply(res, failed, TRUE))) stop("LVs still failing after 3 retries: ", paste(lvs$lv[rows[vapply(res, failed, TRUE)]], collapse = ","))
  set.seed(seed)
  chk <- sort(sample(seq_along(rows), min(length(rows), max(20L, length(rows) %/% 10L))))
  again <- pass(rows[chk], cores)
  if (any(vapply(again, failed, TRUE))) stop("verification pass did not return all LVs")
  differ <- mapply(function(a, b) !identical(a$p, b$p) || !identical(a$le, b$le), res[chk], again)
  if (any(differ)) stop(sum(differ), " of ", length(chk), " LVs differ between two runs of the same seed: ", paste(lvs$lv[rows[chk[differ]]], collapse = ","))
  stats_by_db[[db]] <- list(failed_first_pass = n_failed, verified = length(chk))
  p <- vapply(res, `[[`, numeric(length(terms)), "p")
  le <- vapply(res, function(x) as.integer(x$le), integer(length(terms)))
  writeBin(as.double(p), file.path(out, paste0(db, "_p.f64")), size = 8, endian = "little")
  writeBin(as.integer(le), file.path(out, paste0(db, "_le.i32")), size = 4, endian = "little")
  message(db, " ", ranking, ": ", length(rows), " LVs x ", length(terms), " terms, median ",
          round(median(vapply(res, `[[`, 0, "el")), 2), " s/LV, NA p ", round(mean(is.na(p)), 5))
  write.csv(data.frame(lv = lvs$lv[rows], elapsed = vapply(res, `[[`, 0, "el")),
            file.path(out, paste0(db, "_time.csv")), row.names = FALSE)
}
jsonlite::write_json(list(fgsea = as.character(packageVersion("fgsea")), R = as.character(getRversion()),
                          ranking = ranking, gseaParam = param, robust = stats_by_db, seed = seed, groups = groups, eps = 1e-10),
                     file.path(out, "meta.json"), auto_unbox = TRUE)
