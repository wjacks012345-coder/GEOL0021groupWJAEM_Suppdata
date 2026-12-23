## GEOL0021 Biodiversity and Macroevolutionary Patterns A - Group Project
## Part 4: BioGeoBEARS to determine the historical biogeography of bats  

## ===
## NOTE: Finished fits are saved and never repeated, so a stopped run can simply be started again.
## ===

## SETTINGS, PACKAGES, and SHARED FUNCTIONS
ALL_PARTS <- c("1", "TS1", "T1", "2", "2c", "T2", "2d", "2e", "TS6", "3", "3b", "3c", "3d", "TS5", "3e",
               "4", "4b", "5", "6", "6b", "6c")
ARGS <- commandArgs(trailingOnly = TRUE)
opt  <- function(name, default) {                    
  # Value of "name=value" on the command line
  v <- sub(paste0("^", name, "="), "", grep(paste0("^", name, "="), ARGS, value = TRUE))
  if (length(v)) strsplit(v[1], ",")[[1]] else default
}
stopifnot(all(grepl("^(parts|tree|model|mode|trees|chunk|maps|cores)=", ARGS) | ARGS == "dry"))
if (!exists("PARTS") || any(grepl("^parts=", ARGS))) PARTS <- opt("parts", ALL_PARTS)
stopifnot(all(PARTS %in% ALL_PARTS))
run <- function(part) part %in% PARTS
TREE_KEYS <- opt("tree", c("tree1", "tree3"));  stopifnot(all(TREE_KEYS %in% c("tree1", "tree3")))
# To try to optimise worker processes per fit (speed only)
NUM_CORES <- as.integer(opt("cores", "4"))           
DRY       <- "dry" %in% ARGS

for (pkg in c("ape", "paleotree", "readxl", "GenSA", "FD", "snow", "rexpokit", "cladoRcpp"))
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
if (!requireNamespace("BioGeoBEARS", quietly = TRUE))
  stop("Install BioGeoBEARS first: devtools::install_github(\"nmatzke/BioGeoBEARS\")")
suppressMessages({ library(ape); library(GenSA); library(FD); library(snow); library(parallel)
                   library(rexpokit); library(cladoRcpp); library(BioGeoBEARS) })

# Create input and output folders to write files into
IN_DIR   <- "BioGeoBEARS_input"
OUT_DIR  <- "BioGeoBEARS_output"
DIST_DIR <- "paleodistances_run_2026-12-09"
TAB_DIR  <- "report_tables"; FIG_DIR <- "report_figures"
SUM_DIR  <- file.path(OUT_DIR, "step3_summaries")
for (d in c(IN_DIR, OUT_DIR, TAB_DIR, FIG_DIR, SUM_DIR)) dir.create(d, showWarnings = FALSE)

# Area code: N = North America, C = Central America & the Caribbean, S = South America, 
# E = Europe, F = Africa, M = Madagascar, A = Asia, I = India, U = Australia (incl. New Guinea), 
# Z = New Zealand
AREAS <- c("N", "C", "S", "E", "F", "M", "A", "I", "U", "Z")
# Paul Tol's "muted" colours for N-U, black for New Zealand 
COLS  <- c(N = "#117733", C = "#44AA99", S = "#DDCC77", E = "#332288", F = "#CC6677",
           M = "#999933", A = "#88CCEE", I = "#AA4499", U = "#882255", Z = "#000000")
AREA_NAMES <- c(N = "North America", C = "Central America & Caribbean", S = "South America",
                E = "Europe", F = "Africa", M = "Madagascar", A = "Asia", I = "India",
                U = "Australia (incl. New Guinea)", Z = "New Zealand")
TREE_NAMES <- c(tree1 = "Tree 1 (P1a+P2a)", tree3 = "Tree 3 (P1c+P2a)")
TREES  <- c(tree1 = file.path(IN_DIR, "tree1_P1a_P2a_representative.newick"),
            tree3 = file.path(IN_DIR, "tree3_P1c_P2a_representative.newick"))
GEOGFN <- file.path(IN_DIR, "geography_10areas.data")
N_TIPS <- 81; N_LIVING <- 20
# Designate BAYAREALIKE+J+x as the best model on both trees 
BEST   <- "BAYAREALIKE+J"     # Note that x is on TRUE by default (+x is added by make_run() (x_free = TRUE))                      

## Fit the 8 models to each representative tree: name -> saved fit (%s = tree1 / tree3)
MODEL_FILES <- c("DEC+x"                 = "%s_DEC+x.Rdata",
                 "DEC+J+x"               = "%s_DEC+J+x.Rdata",
                 "DIVALIKE+x"            = "%s_DIVALIKE+x.Rdata",
                 "DIVALIKE+J+x"          = "%s_DIVALIKE+J+x.Rdata",
                 "BAYAREALIKE+x"         = "%s_BAYAREALIKE+x.Rdata",
                 "BAYAREALIKE+J+x"       = "%s_BAYAREALIKE+J+x.Rdata",
                 "BAYAREALIKE (x = 0)"   = "step2c_no_x/%s_BAYAREALIKE_x0.Rdata",
                 "BAYAREALIKE+J (x = 0)" = "step2c_no_x/%s_BAYAREALIKE+J_x0.Rdata")

## Printed names: open nomenclature and the subgenus, as on the chronograms
DISPLAY <- c(Archaeonycteris_praecursor = "Archaeonycteris? praecursor", Archaeonycteris_storchi = "Archaeonycteris? storchi",
             Hipposideros_Pseudorhinolophus_africanum = "Hipposideros (Pseudorhinolophus) africanum",
             Hipposideros_Pseudorhinolophus_schlosseri = "Hipposideros (Pseudorhinolophus) schlosseri",
             Icaronycteris_menui = "Icaronycteris? menui", Icaronycteris_sigei = "Icaronycteris? sigei",
             Necromantis_fragmentum = "Necromantis? fragmentum", Palaeophyllophora_tunisiensis = "Palaeophyllophora? tunisiensis",
             Vespertiliavus_aenigma = "Vespertiliavus? aenigma")
show_name <- function(x) unname(ifelse(x %in% names(DISPLAY), DISPLAY[x], gsub("_", " ", x)))

## Reading saved fits
load_res  <- function(fn) { stopifnot(file.exists(fn)); e <- new.env(); load(fn, envir = e); e$res }
model_res <- function(tk, model) load_res(file.path(OUT_DIR, sprintf(MODEL_FILES[[model]], tk)))
get_pars  <- function(res) { pt <- res$outputs@params_table; setNames(pt[c("d", "e", "j", "x"), "est"], c("d", "e", "j", "x")) }
get_lnL   <- function(res) get_LnL_from_BioGeoBEARS_results_object(res)
n_free    <- function(res) sum(res$inputs$BioGeoBEARS_model_object@params_table$type == "free")
aicc      <- function(LnL, k, n = N_TIPS) -2 * LnL + 2 * k + 2 * k * (k + 1) / (n - k - 1)

## Names of the 386 ranges, in the column order of the probability matrices
range_labels <- function(res) {
  areas <- getareas_from_tipranges_object(getranges_from_LagrangePHYLIP(np(res$inputs$geogfn)))
  stopifnot(identical(areas, AREAS))
  sl <- rcpp_areas_list_to_states_list(areas = areas, maxareas = res$inputs$max_range_size,
                                       include_null_range = res$inputs$include_null_range)
  sapply(sl, function(s) if (length(s) == 1 && is.na(s)) "_" else paste(areas[s + 1], collapse = ""))
}
# Node ages, the root and the crown (MRCA of the 20 living bats) of a fit's tree
tree_info <- function(res) {
  tr <- read.tree(res$inputs$trfn); nt <- length(tr$tip.label)
  h <- node.depth.edgelength(tr); age <- max(h) - h
  living <- abs(age[1:nt]) < 1e-6; stopifnot(sum(living) == N_LIVING)
  list(tr = tr, nt = nt, age = age, living = living, root = nt + 1, crown = getMRCA(tr, tr$tip.label[living]))
}
# To get the exact probabilities
node_probs <- function(res) {                         
  P <- exact_fix(res)$ML_marginal_prob_each_state_at_branch_top_AT_node
  stopifnot(all(abs(rowSums(P) - 1) < 1e-6)); P
}
# One row per node (Root, Crown): the three most probable ranges and P(range includes area X)
summarise_res <- function(res) {
  rng <- range_labels(res); z <- tree_info(res); P <- node_probs(res)
  stopifnot(nrow(P) == z$nt + z$tr$Nnode, ncol(P) == length(rng))
  nodes <- c(ROOT = z$root, CROWN = z$crown)
  do.call(rbind, lapply(names(nodes), function(nm) {
    p <- P[nodes[[nm]], ]; o <- order(p, decreasing = TRUE)
    inc <- sapply(AREAS, function(a) sum(p[sapply(strsplit(rng, ""), function(s) a %in% s)]))
    data.frame(node = nm, node_number = nodes[[nm]], age_Ma = z$age[nodes[[nm]]], LnL = res$total_loglikelihood,
               best_range = rng[o[1]], p_best = p[o[1]], second_range = rng[o[2]], p_second = p[o[2]],
               third_range = rng[o[3]], p_third = p[o[3]],
               t(setNames(inc, paste0("P_incl_", AREAS))), check.names = FALSE)
  }))
}
# Root and crown: P(X) = probability that the range is area X alone, P(several) = any 2-4 areas
node_summ <- function(res) {
  z <- tree_info(res); P <- node_probs(res); rng <- range_labels(res)
  do.call(rbind, lapply(c(ROOT = z$root, CROWN = z$crown), function(v) {
    p <- P[v, ]
    data.frame(age = z$age[v], best = rng[which.max(p)], p_best = max(p),
               P_F = p[rng == "F"], P_E = p[rng == "E"], P_I = p[rng == "I"], P_A = p[rng == "A"],
               P_multi = sum(p[nchar(rng) > 1 & rng != "_"]), LnL = res$total_loglikelihood)
  }))
}

## Distance files: list of 10 x 10 matrices, with youngest slice first
read_dists <- function(fn) {
  L <- readLines(fn); starts <- which(L == paste(AREAS, collapse = "\t"))
  lapply(starts, function(s) {
    m <- do.call(rbind, lapply(strsplit(trimws(L[(s + 1):(s + 10)]), "\\s+"), as.numeric))
    dimnames(m) <- list(AREAS, AREAS); m })
}
DIST_HEADER <- paste(AREAS, collapse = "\t")
fmt_dists   <- function(m) unname(apply(m, 1, function(r) paste(sprintf("%7.3f", r), collapse = "\t")))
dists_lines <- function(mats) c(unlist(lapply(mats, function(m) c(DIST_HEADER, fmt_dists(m), ""))), "END")

f2   <- function(x, d = 2) formatC(x, format = "f", digits = d)
sig  <- function(x, s = 3) sprintf(paste0("%.", s, "g"), x)
pfmt <- function(p) ifelse(p < 1e-4, formatC(p, format = "e", digits = 1), formatC(p, format = "f", digits = 4))
# Report tables, with one CSV per table
write_table <- function(df, file) {
  out <- character(0); tc <- textConnection("out", "w", local = TRUE, encoding = "UTF-8"); write.csv(df, tc, row.names = FALSE); close(tc)
  con <- file(file.path(TAB_DIR, paste0(file, ".csv")), "wb"); on.exit(close(con))
  writeBin(as.raw(c(0xEF, 0xBB, 0xBF)), con); writeLines(enc2utf8(out), con, useBytes = TRUE)
  cat("Wrote", file.path(TAB_DIR, paste0(file, ".csv")), "\n")
}

## One function for every fit in this file. A finished fit is loaded, not repeated.
## A lock folder stops two processes from fitting the same model.
fit_or_load <- function(resfn, build, label, fit = bears_optim_run) {
  if (DRY) { build(); cat(label, ": run object OK; would be saved to", resfn, "\n"); return(invisible(NULL)) }
  if (file.exists(resfn)) return(load_res(resfn))
  dir.create(dirname(resfn), recursive = TRUE, showWarnings = FALSE)
  lock <- file.path(dirname(resfn), paste0(".lock_", sub("[.]Rdata$", "", basename(resfn))))
  if (!dir.create(lock, showWarnings = FALSE)) { cat(label, ": being fitted by another process, skipped\n"); return(NULL) }
  on.exit(unlink(lock, recursive = TRUE))
  cat(format(Sys.time()), "fitting", label, "...\n"); t0 <- Sys.time()
  res <- fit(build())
  elapsed_min <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  tmp <- paste0(resfn, ".tmp"); save(res, elapsed_min, file = tmp); stopifnot(file.rename(tmp, resfn))
  cat(format(Sys.time()), "done   ", label, "| LnL =", round(get_lnL(res), 3), "| d e j x =", signif(get_pars(res), 4),
      "|", round(elapsed_min, 1), "minutes\n")
  res
}

## Exact probabilities of the ancestral ranges at every node and corner
EX_A <- c("N", "C", "S", "E", "F", "M", "A", "I", "U", "Z")
EX_ST <- list(integer(0)); for (.k in 1:4) EX_ST <- c(EX_ST, combn(10, .k, simplify = FALSE))
# In BioGeoBEARS order
EX_LAB <- sapply(EX_ST, function(s) if (length(s)) paste(EX_A[s], collapse = "") else "_")  
EX_KEY <- setNames(seq_along(EX_LAB), EX_LAB); EX_N <- length(EX_LAB)
EX_CACHE <- file.path("BioGeoBEARS_output", "step7_exact_cache")
ex_id <- function(s) unname(EX_KEY[paste(EX_A[sort(s)], collapse = "")])

## Ordered splits (do not depend on distance): ancestor i -> left L, right R, weight w
ex_base_events <- function(model, j) {
  y <- switch(model, DEC = (3 - j) / 3, DIVALIKE = (2 - j) / 2, BAYAREALIKE = 1 - j); ev <- list(); n <- 0
  add <- function(i, L, R, w) { n <<- n + 1; ev[[n]] <<- c(i, L, R, w) }
  for (i in 2:EX_N) { r <- EX_ST[[i]]; m <- length(r)
    if (model == "BAYAREALIKE" || m == 1) add(i, i, i, y)
    if (model == "DEC" && m > 1) for (a in r) { s <- ex_id(a); add(i, i, s, y); add(i, s, i, y) }
    if (model != "BAYAREALIKE" && m > 1) for (k in 1:(m - 1)) {
      small <- min(k, m - k); if (model == "DEC" && small > 1) next
      w <- if (model == "DIVALIKE") y / floor(m / 2) else y
      for (sub in combn(m, k, simplify = FALSE)) add(i, ex_id(r[sub]), ex_id(r[-sub]), w) } }
  do.call(rbind, ev)
}
## exp(Q t) v, or v exp(Q t) if left = TRUE, by uniformisation
ex_expv <- function(q, t, v, left = FALSE) {
  mu <- max(-diag(q)) * 1.01; a <- mu * t; if (a == 0) return(v)
  u <- v; o <- dpois(0, a) * v
  for (k in 1:ceiling(a + 10 * sqrt(a) + 25)) { u <- u + (if (left) as.vector(u %*% q) else as.vector(q %*% u)) / mu; o <- o + dpois(k, a) * u }
  o
}
ex_has <- function(z) length(z) > 0 && !is.na(z[1]) && nzchar(z[1])

## fix = list(v = node, s = range): likelihood with that node forced to that range
exact_calc <- function(res, fix = NULL) {
  pt <- res$outputs@params_table; d <- pt["d", "est"]; ex <- pt["e", "est"]; j <- pt["j", "est"]; x <- pt["x", "est"]
  model <- if (pt["s", "type"] == "fixed" && pt["v", "type"] == "fixed") "BAYAREALIKE" else if (pt["s", "type"] == "fixed") "DIVALIKE" else "DEC"
  if (pt["j", "type"] != "free") j <- 0
  stopifnot(res$inputs$max_range_size == 4, isTRUE(res$inputs$include_null_range))
  tr <- ape::read.tree(res$inputs$trfn); nt <- length(tr$tip.label); nn <- nt + tr$Nnode
  h <- ape::node.depth.edgelength(tr); age <- max(h) - h
  tp <- if (ex_has(res$inputs$timesfn)) as.numeric(readLines(res$inputs$timesfn)) else 1e4; tp <- tp[!is.na(tp)]
  B <- c(0, tp); B[length(B)] <- 1e4
  if (ex_has(res$inputs$distsfn)) {
    L <- readLines(res$inputs$distsfn); s0 <- which(L == paste(EX_A, collapse = "\t"))
    DM <- lapply(s0, function(s) do.call(rbind, lapply(strsplit(L[(s + 1):(s + 10)], "\t"), as.numeric)))
  } else { stopifnot(x == 0); DM <- rep(list(matrix(1, 10, 10)), length(tp)) }
  stopifnot(length(DM) == length(tp)); M <- lapply(DM, function(m) m^x)
  g <- read.table(res$inputs$geogfn, skip = 1, colClasses = "character")
  tipst <- EX_KEY[sapply(g$V2[match(tr$tip.label, g$V1)], function(z) paste(EX_A[strsplit(z, "")[[1]] == "1"], collapse = ""))]; stopifnot(!anyNA(tipst))
  Q <- lapply(M, function(m) { q <- matrix(0, EX_N, EX_N)
    for (i in 2:EX_N) { r <- EX_ST[[i]]
      for (a in r) { z <- if (length(r) > 1) ex_id(setdiff(r, a)) else 1; q[i, z] <- q[i, z] + ex }
      if (length(r) < 4) for (b in setdiff(1:10, r)) q[i, ex_id(c(r, b))] <- d * sum(m[r, b]) }
    diag(q) <- -rowSums(q); q })
  base <- ex_base_events(model, j)
  EVT <- lapply(M, function(m) { e <- base
    if (j > 0) e <- rbind(e, do.call(rbind, lapply(2:EX_N, function(i) 
      { r <- EX_ST[[i]]; b <- setdiff(1:10, r); w <- j * colMeans(m[r, b, drop = FALSE]); s <- b + 1
      rbind(cbind(i, i, s, w), cbind(i, s, i, w)) })))
    tot <- rowsum(e[, 4], e[, 1]); w <- e[, 4] / tot[as.character(e[, 1]), 1]
    list(i = factor(e[, 1], levels = 1:EX_N), a = e[, 1], L = e[, 2], 
         Lf = factor(e[, 2], levels = 1:EX_N), R = e[, 3], Rf = factor(e[, 3], levels = 1:EX_N), w = unname(w)) })
  add <- function(v, f) { o <- numeric(EX_N); z <- rowsum(v, as.integer(f)); o[as.integer(rownames(z))] <- z; o }
  sl <- function(t) findInterval(t, B)
  walk <- function(v, top, bot, down) { cuts <- sort(unique(c(top, bot, B[B > top & B < bot]))); k <- length(cuts) - 1
    for (i in if (down) 1:k else k:1) v <- ex_expv(Q[[sl((cuts[i] + cuts[i + 1]) / 2)]], cuts[i + 1] - cuts[i], v, left = !down); v }
  kids <- lapply(seq_len(nn), function(v) tr$edge[tr$edge[, 1] == v, 2]); par <- tr$edge[match(seq_len(nn), tr$edge[, 2]), 1]
  D <- Db <- U <- Pm <- Pc <- matrix(0, nn, EX_N); lnL <- 0; ord <- order(age)
  for (v in ord) {                                                                     
    if (v <= nt) D[v, tipst[v]] <- 1 else { k <- kids[[v]]; E <- EVT[[sl(age[v])]]
      z <- add(E$w * Db[k[1], E$L] * Db[k[2], E$R], E$i); z[1] <- 0
      if (!is.null(fix) && fix$v == v) z[-EX_KEY[fix$s]] <- 0
      lnL <- lnL + log(sum(z)); D[v, ] <- z / sum(z) }
    if (v != nt + 1) Db[v, ] <- walk(D[v, ], age[v], age[par[v]], TRUE) }
  if (!is.null(fix)) return(lnL)
  U[nt + 1, -1] <- 1; Pm[nt + 1, ] <- D[nt + 1, ]; for (v in seq_len(nt)) Pm[v, tipst[v]] <- 1
  for (v in rev(ord)) if (v > nt) { k <- kids[[v]]; E <- EVT[[sl(age[v])]]               
    S <- list(add(E$w * U[v, E$a] * Db[k[2], E$R], E$Lf), add(E$w * U[v, E$a] * Db[k[1], E$L], E$Rf))
    for (q in 1:2) { me <- k[q]; s <- S[[q]]; pc <- s * Db[me, ]; Pc[me, ] <- pc / sum(pc)
      if (me > nt) { t <- walk(s / sum(s), age[me], age[v], FALSE); t[1] <- 0; U[me, ] <- t / sum(t); pm <- t * D[me, ]; Pm[me, ] <- pm / sum(pm) } } }
  list(node = Pm, corner = Pc, lnL = lnL, model = model)
}
brute_force <- function(res, v, range) exp(exact_calc(res, fix = list(v = v, s = range)) - exact_calc(res)$lnL)

## Return res with the node and corner tables replaced by the exact ones
exact_fix <- function(res) {
  pt <- res$outputs@params_table
  tag <- paste(res$inputs$trfn, res$inputs$distsfn, res$inputs$timesfn, paste(sprintf("%.12g", pt[c("d", "e", "j", "x"), "est"]), collapse = " "),
               pt["s", "type"], pt["v", "type"], sprintf("%.9f", res$total_loglikelihood), sep = "|")
  tf <- tempfile(); writeLines(tag, tf); f <- file.path(EX_CACHE, paste0(tools::md5sum(tf), ".rds")); unlink(tf)
  z <- if (file.exists(f)) readRDS(f) else NULL
  if (is.null(z) || z$tag != tag) {
    z <- exact_calc(res); z$tag <- tag; old <- res$ML_marginal_prob_each_state_at_branch_top_AT_node; nt <- length(ape::read.tree(res$inputs$trfn)$tip.label)
    if (abs(z$lnL - res$total_loglikelihood) > 1e-3) 
      stop("exact log-likelihood ", z$lnL, " differs from BioGeoBEARS's ", res$total_loglikelihood, " (", z$model, ", ", res$inputs$trfn, ")")
    if (max(abs(z$node[nt + 1, ] - old[nt + 1, ])) > 1e-4) 
      stop("root probabilities differ from BioGeoBEARS's (", z$model, ", ", res$inputs$trfn, ")")
    dir.create(EX_CACHE, showWarnings = FALSE, recursive = TRUE); tmp <- paste0(f, ".", Sys.getpid()); saveRDS(z, tmp); file.rename(tmp, f)
  }
  stopifnot(identical(dim(z$node), dim(res$ML_marginal_prob_each_state_at_branch_top_AT_node)))
  # Keep for comparison
  attr(res, "bgb_nodes") <- res$ML_marginal_prob_each_state_at_branch_top_AT_node       
  res$ML_marginal_prob_each_state_at_branch_top_AT_node <- z$node
  res$ML_marginal_prob_each_state_at_branch_bottom_below_node <- z$corner
  res
}

## INPUT FILES (geography, trees, time slices, distances)
if (run("1")) local({
  # Minimum branch length
  MBL      <- 0.1
  # Resample 100 trees per topology for the best model
  N_SAMPLE <- 100                          

  # Geography
  ta <- as.data.frame(readxl::read_excel("Jones2024_Cal3_sGLA_ages.xlsx", sheet = "Taxon_ages"))
  stopifnot(nrow(ta) == 81, !anyDuplicated(ta[[1]]))
  taxon  <- ta[[1]]; status <- ta[[2]]; areaD <- ta[[4]]; mdd <- ta[[16]]

  # Country lists of the 10 areas, read from the palaeodistances file
  src <- readLines("Palaeodistances and Seaway Gaps.R")
  i0 <- grep("^area_of <- list\\(", src); i1 <- grep("^  Z = ", src); stopifnot(length(i0) == 1, length(i1) == 1)
  eval(parse(text = src[i0:i1]))
  # Mammal Diversity Database spellings that differ from the R 'maps' names used in area_of:
  alias <- c("United States" = "USA", "United Kingdom" = "UK", "Cote d'Ivoire" = "Ivory Coast",
             "Eswatini" = "Swaziland", "Republic of the Congo" = "Republic of Congo",
             "Antigua and Barbuda" = "Antigua", "Saint Kitts and Nevis" = "Saint Kitts",
             "Saint Vincent and the Grenadines" = "Saint Vincent", "Trinidad and Tobago" = "Trinidad",
             "British Virgin Islands" = "Virgin Islands, British",
             "United States Virgin Islands" = "Virgin Islands, US", "Saint Barthélemy" = "Saint Barthelemy")
  country_area <- setNames(rep(names(area_of), lengths(area_of)), unlist(area_of))

  fossil_area <- c("North America" = "N", "Europe" = "E", "Africa" = "F", "Asia" = "A",
                   "India" = "I", "Australia" = "U")
  geo <- matrix(0L, length(taxon), length(AREAS), dimnames = list(taxon, AREAS))
  basis <- character(length(taxon))
  for (k in seq_along(taxon)) {
    if (status[k] == "Fossil") {
      a <- fossil_area[areaD[k]]
      if (is.na(a)) stop("Unknown fossil area for ", taxon[k], ": ", areaD[k])
      geo[k, a] <- 1L; basis[k] <- paste("fossil locality:", areaD[k])
    } else if (status[k] == "Extant") {
      cl <- sub(" \\(Mammal Diversity.*$", "", sub("^.*Countries: ", "", mdd[k]))
      cn <- trimws(strsplit(cl, " · ", fixed = TRUE)[[1]])
      # Consider dropping "?" countries
      unsure <- grepl("\\?$", cn); cn <- cn[!unsure]                  
      cn <- ifelse(cn %in% names(alias), alias[cn], cn)
      ru <- cn == "Russia"; cn <- cn[!ru]
      bad <- cn[!cn %in% names(country_area)]
      if (length(bad)) stop("Country not in area_of for ", taxon[k], ": ", paste(bad, collapse = ", "))
      a <- unique(country_area[cn]); geo[k, a] <- 1L
      if (any(ru) && !all(c("E", "A") %in% a)) stop("Russia needs a decision for ", taxon[k])
      basis[k] <- paste0("MDD countries", if (any(unsure)) paste0(" (left out as uncertain: ",
                         paste(sub("\\?$", "", trimws(strsplit(cl, " · ", fixed = TRUE)[[1]])[unsure]), collapse = ", "), ")") else "")
    } else stop("Unknown status for ", taxon[k])
  }
  stopifnot(all(rowSums(geo) >= 1))
  tips <- data.frame(taxon = taxon, status = status, areas = apply(geo, 1, function(r) paste(AREAS[r == 1], collapse = "")),
                     range_size = rowSums(geo), basis = basis, geo, check.names = FALSE)
  write.csv(tips, file.path(IN_DIR, "tip_areas_check.csv"), row.names = FALSE)
  geogfn <- file.path(IN_DIR, "geography_10areas.data")
  writeLines(c(sprintf("%d\t%d (%s)", nrow(geo), ncol(geo), paste(AREAS, collapse = " ")),
               paste(taxon, apply(geo, 1, paste, collapse = ""), sep = "\t")), geogfn)
  cat("Geography file written:", geogfn, "\n")
  print(table(range_size = rowSums(geo)))
  print(tips[tips$status == "Extant", c("taxon", "areas")], row.names = FALSE)
  cat("Tips per area:\n"); print(colSums(geo))
  MAX_RANGE_SIZE <- max(rowSums(geo))      
  cat("max_range_size for BioGeoBEARS =", MAX_RANGE_SIZE, "\n")

  ## Trees
  clade_ages <- function(phy) {             
    # Age of every internal node, named by its tip set
    keys <- sapply(prop.part(phy), function(x) paste(sort(phy$tip.label[x]), collapse = "|"))
    setNames(phy$root.time - node.depth.edgelength(phy)[Ntip(phy) + seq_len(Nnode(phy))], keys)
  }
  tip_ages <- function(phy) setNames(phy$root.time - node.depth.edgelength(phy)[seq_len(Ntip(phy))], phy$tip.label)

  prep_tree <- function(phy) {              
    # Minimum branch length and checks
    out <- paleotree::minBranchLength(phy, mbl = MBL)
    stopifnot(is.binary(out), min(out$edge.length) >= MBL - 1e-9, setequal(out$tip.label, taxon))
    liv <- taxon[status == "Extant"]
    # Set living species to end at 0 Ma
    stopifnot(all(abs(tip_ages(out)[liv]) < 1e-6))          
    out
  }

  set.seed(20261208)
  summary_rows <- list()
  for (k in c("tree1_P1a_P2a", "tree3_P1c_P2a")) {
    trs <- readRDS(file.path("Cal3_output", paste0(k, "_main.rds")))
    A <- sapply(trs, clade_ages); med <- apply(A, 1, median)
    ss <- colSums((A - med)^2); rep_i <- which.min(ss)
    rep_raw <- trs[[rep_i]]; rep_tr <- prep_tree(rep_raw)
    write.tree(rep_tr, file.path(IN_DIR, paste0(k, "_representative.newick")))
    # How much minBranchLength moved things (for both root and fossil tips)
    move_tip <- max(abs(tip_ages(rep_tr) - tip_ages(rep_raw)[names(tip_ages(rep_tr))]))
    summary_rows[[k]] <- data.frame(tree = k, representative_index = rep_i,
      root_before = rep_raw$root.time, root_after = rep_tr$root.time,
      max_tip_age_shift = move_tip, zero_branches_before = sum(rep_raw$edge.length < 1e-6))
    # Resample 100 trees for the best model
    idx <- sort(sample(seq_along(trs), N_SAMPLE))
    sdir <- file.path(IN_DIR, paste0(k, "_100trees")); dir.create(sdir, showWarnings = FALSE)
    shift <- numeric(0)
    for (n in seq_along(idx)) {
      p <- prep_tree(trs[[idx[n]]])
      shift <- c(shift, p$root.time - trs[[idx[n]]]$root.time)
      write.tree(p, file.path(sdir, sprintf("tree_%03d_cal3index_%04d.newick", n, idx[n])))
    }
    writeLines(as.character(idx), file.path(sdir, "cal3_indices_used.txt"))
    summary_rows[[k]]$root_shift_100trees_mean <- mean(shift)
    summary_rows[[k]]$root_shift_100trees_max  <- max(shift)
  }
  tree_summary <- do.call(rbind, summary_rows); rownames(tree_summary) <- NULL
  print(tree_summary, digits = 4)
  write.csv(tree_summary, file.path(IN_DIR, "tree_preparation_summary.csv"), row.names = FALSE)

  ## Time slices and distances
  invisible(file.remove(list.files(IN_DIR, pattern = "^(timeperiods|distances)_[0-9]+(_adj[0-9]+)?[.]txt$", full.names = TRUE)))
  tp <- scan(file.path(DIST_DIR, "timeperiods.txt"), quiet = TRUE)
  dl <- readLines(file.path(DIST_DIR, "distances_matrix_coastlines.txt"))
  stopifnot(tail(dl, 1) == "END")
  # Set one block per slice
  blocks <- split(dl[-length(dl)], cumsum(c(TRUE, head(dl[-length(dl)] == "", -1))))   
  blocks <- lapply(blocks, function(b) b[b != ""])
  stopifnot(length(blocks) == length(tp), all(lengths(blocks) == length(AREAS) + 1))
  for (n in seq_along(tp)) {
    writeLines(as.character(tp[1:n]), file.path(IN_DIR, sprintf("timeperiods_%d.txt", n)))
    writeLines(c(unlist(lapply(blocks[1:n], function(b) c(b, ""))), "END"),
               file.path(IN_DIR, sprintf("distances_%d.txt", n)))
  }
  
  tree_files <- unlist(lapply(c("tree1_P1a_P2a", "tree3_P1c_P2a"), function(k) c(
    file.path(IN_DIR, paste0(k, "_representative.newick")),
    list.files(file.path(IN_DIR, paste0(k, "_100trees")), pattern = "^tree_[0-9]{3}_cal3index_[0-9]{4}[.]newick$",
               full.names = TRUE))))
  stopifnot(all(file.exists(tree_files)), length(tree_files) == 2 * (N_SAMPLE + 1))
  index <- do.call(rbind, lapply(tree_files, function(f) {
    p <- read.tree(f); h <- node.depth.edgelength(p); root <- max(h); ages <- root - h   
    n <- which(tp > root)[1]; stopifnot(!is.na(n))
    b <- tp[1:n]; moved <- character(0)
    for (i in seq_len(n - 1)) while (any(abs(ages - b[i]) < 1e-4)) {          
      b[i] <- b[i] + 0.001; moved <- c(moved, as.character(tp[i]))
    }
    data.frame(tree_file = f, root_age = root, n_slices = n, boundaries = paste(as.character(b), collapse = " "),
               moved_boundary = paste(unique(moved), collapse = " "))
  }))
  adj_sets <- unique(index$boundaries[index$moved_boundary != ""])
  index$timesfn <- ifelse(index$moved_boundary == "",
    file.path(IN_DIR, sprintf("timeperiods_%d.txt", index$n_slices)),
    file.path(IN_DIR, sprintf("timeperiods_%d_adj%d.txt", index$n_slices, match(index$boundaries, adj_sets))))
  for (k in seq_along(adj_sets)) {
    r <- index[match(adj_sets[k], index$boundaries), ]
    writeLines(strsplit(adj_sets[k], " ")[[1]], r$timesfn)
  }
  index$distsfn <- file.path(IN_DIR, sprintf("distances_%d.txt", index$n_slices))
  write.csv(index, file.path(IN_DIR, "tree_index.csv"), row.names = FALSE)
  print(table(n_slices = index$n_slices))
  cat("Trees with a boundary moved by 0.001 Myr:", sum(index$moved_boundary != ""), "\n")
  print(table(moved_boundary = index$moved_boundary[index$moved_boundary != ""]))
  writeLines(as.character(MAX_RANGE_SIZE), file.path(IN_DIR, "max_range_size.txt"))
  cat("Done. Inputs in", IN_DIR, "\n")
})

## TABLE S1. The 81 taxa: areas, ages and sources (from the taxon-age workbook)
if (run("TS1")) local({
  # Midpoint ages, as used in Strap
  ages <- read.csv("sGLA_ages.csv", fileEncoding = "UTF-8-BOM")
  # Age windows, as used in Cal3
  win  <- read.csv("Cal3_age_windows.csv")     
  # Coded tip ranges
  geo  <- read.table(GEOGFN, skip = 1, colClasses = "character")                     
  area_of <- function(tx) AREAS[strsplit(geo$V2[geo$V1 == tx], "")[[1]] == "1"]
  stopifnot(setequal(ages$taxon, win$taxon), setequal(ages$taxon, geo$V1), nrow(ages) == 81, all(names(DISPLAY) %in% ages$taxon))
  t <- as.data.frame(readxl::read_excel("Jones2024_Cal3_sGLA_ages.xlsx", sheet = "Taxon_ages")); tx <- t[[1]]
  stopifnot(nrow(t) == 81, setequal(tx, ages$taxon)); a <- ages[match(tx, ages$taxon), ]; w <- win[match(tx, win$taxon), ]
  stopifnot(all(abs(t[[9]] - a$FAD) < 1e-9), all(abs(t[[10]] - a$LAD) < 1e-9))       
  src <- t[[13]]; loc <- t[[5]]; living <- t[[2]] == "Extant"
  # Complete the collection names that PBDB exports cut short, and write country codes out
  tidy <- function(x) {
    for (z in list(c("Vastan Lignite Mine (HNB Garhwal University collec (IN Gujarat", "Vastan Lignite Mine, HNB Garhwal University collection (IN Gujarat"),
                   c("Vastan Lignite Mine (HNB Garhwal University c,", "Vastan Lignite Mine, HNB Garhwal University collection,"), 
                   c("Boat Mountain deposi,", "Boat Mountain deposit,"),
                   c(" - from title of original description", ""), c("; Legendre & Sigé 1982 not obtained (not needed)", ""), c(" (Tong 1997 not obtained)", ""),
                   c("Ypresian; Smith 2007)", "Ypresian; Smith et al. 2007)"), c("MP 13 to MP 13:", "MP 13:"), 
                   c("MP 17b to MP 17b:", "MP 17b:"), c("1997).;", "1997);"), c("(...from", "(from"), c("\"...from", "\"from"),
                   c(" - Quercy", ", Quercy"), c("Commune de Saint-Mary, Char,", "Commune de Saint-Mary, Charente,")))
      x <- gsub(z[1], z[2], x, fixed = TRUE)
    CC <- c(FR = "France", DE = "Germany", PT = "Portugal", IN = "India", AU = "Australia", UK = "United Kingdom", 
            US = "USA", TN = "Tunisia", DZ = "Algeria", EG = "Egypt", CN = "China", ES = "Spain", BR = "Brazil", 
            CU = "Cuba", BS = "Bahamas", KY = "Cayman Islands", MG = "Madagascar", NZ = "New Zealand", AG = "Antigua",
            VE = "Venezuela", ZA = "South Africa")
    for (k in names(CC)) { x <- gsub(sprintf("([(,] ?)%s ([^;)]+)", k), paste0("\\1\\2, ", CC[[k]]), x, perl = TRUE)   
      x <- gsub(sprintf("([(,] ?)%s(?=[;)]|$)", k), paste0("\\1", CC[[k]]), x, perl = TRUE) }
    trimws(x)
  }
  # Living species: the PBDB collections of the oldest accepted fossil horizon (FAD)
  LIVING_FAD <- list(Furipterus_horrens = 212250, Macronycteris_commersonii = c(205190, 205193, 92733), Macrotus_waterhousii = c(78640, 144663, 209851),
    Lyroderma_lyra = 92787, Miniopterus_schreibersii = 34870, Myotis_lucifugus = c(74473, 84195, 103991), Mystacina_tuberculata = c(182103, 182104),
    Natalus_stramineus = 94615, Noctilio_leporinus = c(21686, 212250), Nycteris_thebaica = 21949, Rhinolophus_ferrumequinum = 34128,
    Saccopteryx_bilineata = 21686, Tadarida_brasiliensis = c(20491, 195112))
  stopifnot(setequal(names(LIVING_FAD), tx[living & a$FAD > 0]))
  rec <- function(i) { id <- LIVING_FAD[[tx[i]]]                                  
    s <- sapply(id, function(k) { j <- regexpr(sprintf("(?<![0-9])%d \\(", k), src[i], perl = TRUE); stopifnot(j > 0); z <- substring(src[i], j)
      d <- cumsum((strsplit(z, "")[[1]] == "(") - (strsplit(z, "")[[1]] == ")")); e <- which(d == 0 & seq_along(d) > nchar(k) + 1)[1]; substr(z, 1, e) }); s }
  place <- function(s) { b <- sub("^[0-9]+ \\((.*)\\)$", "\\1", s); sub("; [^;]*; [^;]*$", "", b) }
  loc[living] <- sapply(which(living), function(i) if (a$FAD[i] == 0) "No accepted fossil" else paste(place(rec(i)), collapse = "; "))
  # Split the source text into the record and the age
  has <- grepl("AGE: ", src); record <- trimws(sub("[;.]? ?AGE: .*$", "", src)); agesrc <- ifelse(has, sub("^.*?AGE: ", "", src, perl = TRUE), "")
  for (i in which(living)) { mdd <- sub("^.*(Mammal Diversity Database v2[.]5, mammaldiversity[.]org/taxon/[0-9]+).*$", "\\1", src[i]); stopifnot(grepl("^Mammal", mdd))
    record[i] <- paste0(if (a$FAD[i] == 0) "PBDB (searched 26 Nov 2026)" else paste("PBDB collection(s):", paste(rec(i), collapse = "; ")), 
                        "; range: ", sub("Mammal Diversity Database", "MDD", mdd, fixed = TRUE))
    agesrc[i] <- paste0(if (a$FAD[i] == 0) "Extant" else paste0(sub("[:;] .*$", "", t[[17]][i]), " (ICS)"), 
                        if (nzchar(agesrc[i])) paste0(". ", toupper(substr(agesrc[i], 1, 1)), substring(agesrc[i], 2)) else "") }
  agesrc <- sub("Rancholabrean NALMA (PBDB bounds) (ICS). ", "", agesrc, fixed = TRUE)
  # Shorter sources: no locality names (they are in the Locality column, in the same order as the PBDB numbers) and
  # no text that the age column also has. Where a taxon has more localities than collections, the locality is kept.
  short_source <- function(x, place, is_living) {
    for (z in list(c("^Messel bat: ", ""), c("[.] Messel = MP 11", "; MP 11"), c("; age refined from Ravel et al[.] 2014", ""),
                   c("; age refined from Czaplewski et al[.] 2022 [(]also Emry 1990[)]", "; also Emry 1990"),
                   c("; Re-dated from Gunnell, Simons & Seiffert 2008 [(][^)]*[)]", ""), c("Maitre, Sigé & Escarguel 2008 [(].*[)]$", "Maitre et al. 2008"),
                   c("^Maitre 2014 [(].*[)]$", "Maitre 2014"), c("^Gunnell, Simmons & Seiffert 2014 [(].*[)]$", "Gunnell et al. 2014"),
                   c("^Ravel et al[.] 2014 [(].*[)]$", "Ravel et al. 2014"), c("^(Hand.* 201[568]) [(]\".*\"[)]$", "\\1"))) x <- sub(z[1], z[2], x)
    head <- sub("; range: MDD.*$", "", x); range_txt <- substring(x, nchar(head) + 1)
    m <- gregexpr("(?<![0-9])[0-9]{5,6} [(](?:[^()]|[(][^()]*[)])*[)]", head, perl = TRUE)[[1]]; if (m[1] < 0) return(x)
    end <- m + attr(m, "match.length") - 1; rec <- substring(head, m, end); id <- sub(" .*$", "", rec); body <- sub("^[0-9]+ [(](.*)[)]$", "\\1", rec)
    where <- sub("; [^;]*; [^;]*$", "", body); note <- substring(body, nchar(where) + 3)        
    plain <- function(v) gsub("[^[:alnum:]]+", " ", v); name <- sub(",.*$", "", where)
    for (w in unlist(strsplit(where, ", "))) stopifnot(grepl(plain(w), plain(place), fixed = TRUE))        
    at <- sapply(name, function(v) regexpr(plain(v), plain(place), fixed = TRUE)); stopifnot(!is.unsorted(at))
    n_loc <- if (is_living) length(id) else length(strsplit(gsub("[(](?:[^()]|[(][^()]*[)])*[)]", "", place, perl = TRUE), "[;,]")[[1]])
    if (n_loc > length(id) && !grepl("HNB Garhwal|UCMP", place)) note <- paste0(name, "; ", note)
    g <- cumsum(c(TRUE, note[-1] != note[-length(note)]))                                       
    paste0("PBDB ", paste(tapply(seq_along(id), g, function(k) sprintf("%s (%s)", paste(id[k], collapse = ", "), note[k[1]])), collapse = "; "),
           substring(head, max(end) + 1), range_txt)
  }
  agesrc <- sub("; Hand, Sigé & Maitre 2012 (Necromantis revision): Perrière and Rosières-5 (MP 17b)", 
                "; both localities are MP 17b (Hand et al. 2012)", agesrc, fixed = TRUE)
  agesrc <- sub("; Maitre 2014 (Swiss J. Palaeontol. 133:141-242): reference population Perrière (MP 17b), other locality Célarié standard (MP 19)", "; Perrière is MP 17b (Maitre 2014)", agesrc, fixed = TRUE)
  stopifnot(all(nzchar(agesrc)), all(nzchar(record)), !anyNA(loc))
  one <- function(x) sapply(x, function(v) format(v, drop0trailing = TRUE, digits = 6, scientific = FALSE))
  rng <- function(hi, lo) ifelse(hi == lo, one(hi), paste0(one(hi), "–", one(lo)))
  out <- data.frame(Taxon = paste0(ifelse(living, "", "†"), show_name(tx)),                   
    `Family or clade` = sub("[?]([A-Z].*)", "\\1?", gsub("sensu lato", "s.l.", gsub("_", " ", t[[3]]))),
    Area = sapply(tx, function(z) paste(area_of(z), collapse = ", ")), `Locality (extant species: oldest accepted fossil)` = tidy(loc),
    `FAD window (Ma)` = rng(w$FAD_max, w$FAD_min), `LAD window (Ma)` = rng(w$LAD_max, w$LAD_min), `FAD midpoint (Ma)` = one(a$FAD), `LAD midpoint (Ma)` = one(a$LAD),
    `Occurrence source` = unname(mapply(short_source, tidy(record), tidy(loc), living)), `Basis and source of the age` = tidy(agesrc), check.names = FALSE, row.names = NULL)
  # Order: fossils first, then extant species
  out <- out[order(living, show_name(tx)), ]                                    
  write_table(out, "table_S1_taxa")
})

## TABLE 1. The 8 time slices, oldest first: ages, maps averaged, events, contacts
if (run("T1")) local({
  D8 <- read_dists(file.path(IN_DIR, "distances_8.txt"))
  D_all <- read_dists(file.path(DIST_DIR, "distances_matrix_coastlines.txt"))
  stopifnot(length(D8) == 8, length(D_all) == 8, all(mapply(function(a, b) max(abs(a - b)), D8, D_all) < 1e-9))
  TOPS <- c(0, 2.8, 19, 33.9, 41.03, 48.07, 56, 63.8); BOTS <- c(2.8, 19, 33.9, 41.03, 48.07, 56, 63.8, NA)
  max_root <- max(read.csv(file.path(IN_DIR, "tree_index.csv"))$root_age)
  map_ages <- as.numeric(names(readRDS(file.path(DIST_DIR, "coastline_distances_km_by_age.rds"))))
  age_label <- function(x) ifelse(abs(x - round(x, 1)) < 1e-9, sprintf("%.1f", x), sprintf("%.2f", x))  
  EVENTS <- c(
    "Isthmus of Panama closes (O'Dea et al., 2016)",
    "Afro-Arabia–Eurasia land bridge, 'Gomphotherium Landbridge', forms (Harzhauser et al., 2007; Su & Zhou, 2020)",
    "Eocene–Oligocene boundary: West Siberian sea and Turgai Strait become land (Akhmetiev & Beniamovski, 2009; Akhmetiev et al., 2012; Rögl, 1999); Grande Coupure (Hooker et al., 2004)", 
    "Lutetian–Bartonian boundary: West Siberian sea cut off from the Arctic (Akhmetiev & Beniamovski, 2009; Akhmetiev et al., 2012)", "Ypresian–Lutetian boundary: Tethys seaway between India and Asia ends; West Siberian seaway starts to close (Akhmetiev et al., 2012)", "Thulean land bridge between North America and Europe ends: last of its two known connections, c. 57 and c. 56 Ma (Brikiatis, 2014)",
    "Middle Danian: West Siberian seaway opens (Akhmetiev & Beniamovski, 2009); De Geer route ends c. 63 Ma (Brikiatis, 2014)",
    "Root of each tree (oldest root analysed 85.0 Ma)")
  contacts <- function(m) { ij <- which(upper.tri(m) & m == 1, arr.ind = TRUE)
    sort(paste0(AREAS[ij[, 1]], "-", AREAS[ij[, 2]])) }
  none <- function(x) if (length(x)) paste(x, collapse = ", ") else "\u2013"                  
  t2 <- do.call(rbind, lapply(8:1, function(s) {   
    # Oldest slice first
    ages_in <- map_ages[map_ages >= TOPS[s] & (s == 8 | map_ages < BOTS[s])]
    cs <- contacts(D8[[s]])
    older <- if (s < 8) contacts(D8[[s + 1]]) else cs                                       
    data.frame(`Slice (panel in Figs 2 and S1)` = LETTERS[9 - s],
               `Ages (Ma)` = if (s == 8) sprintf("%.1f–%s", max_root, age_label(TOPS[s])) else paste0(age_label(BOTS[s]), "–", age_label(TOPS[s])),
               `Map ages averaged (Ma)` = paste(rev(ifelse(ages_in == 55, "55*", ages_in)), collapse = ", "),
               `Event at the start of the slice (source)` = EVENTS[s],
               `Areas in contact` = none(cs),
               `Contact gained` = none(setdiff(cs, older)), `Contact lost` = none(setdiff(older, cs)), check.names = FALSE)
  }))
  write_table(t2, "table_1_time_slices")
})

## MODEL COMPARISON ON THE TWO REPRESENTATIVE TREES
make_run <- function(trfn, model, start = NULL, distsfn = NULL, x_free = TRUE) {
  # Time/distance files are cut at each tree's root
  index <- read.csv(file.path(IN_DIR, "tree_index.csv"))   
  ix <- index[index$tree_file == trfn, ]; stopifnot(nrow(ix) == 1)
  ro <- define_BioGeoBEARS_run()
  ro$trfn <- trfn
  ro$geogfn <- GEOGFN
  ro$max_range_size <- as.integer(readLines(file.path(IN_DIR, "max_range_size.txt")))
  # Restrict the tips on shorter branches from becoming direct ancestors
  ro$min_branchlength <- 0.000001          
  ro$include_null_range <- TRUE
  # For time slices
  ro$timesfn <- ix$timesfn                 
  # Distances, with one dispersal distance matrix per slice
  ro$distsfn <- if (is.null(distsfn)) ix$distsfn else distsfn   
  ro$on_NaN_error <- -1e50
  ro$speedup <- TRUE
  ro$use_optimx <- "GenSA"
  ro$num_cores_to_use <- NUM_CORES
  ro$force_sparse <- FALSE
  ro <- readfiles_BioGeoBEARS_run(ro)
  ro <- section_the_tree(inputs = ro, make_master_table = TRUE, cut_fossils = FALSE, plot_pieces = FALSE)
  ro$return_condlikes_table <- TRUE
  ro$calc_TTL_loglike_from_condlikes_table <- TRUE
  ro$calc_ancprobs <- TRUE
  pt <- ro$BioGeoBEARS_model_object@params_table

  ## Distance exponent x: free (+x), or fixed at 0 (distance^0 = 1 for every pair i.e. distance has no effect)
  pt["x", c("type", "init", "est")] <- list(if (x_free) "free" else "fixed", 0, 0)

  base <- sub("\\+J$", "", model)
  if (base == "DIVALIKE") {
    pt["s", c("type", "init", "est")] <- list("fixed", 0, 0)
    pt["ysv", "type"] <- "2-j"; pt["ys", "type"] <- "ysv*1/2"
    pt["y", "type"] <- "ysv*1/2"; pt["v", "type"] <- "ysv*1/2"
    pt["mx01v", c("type", "init", "est")] <- list("fixed", 0.5, 0.5)
  }
  if (base == "BAYAREALIKE") {
    pt["s", c("type", "init", "est")] <- list("fixed", 0, 0)
    pt["v", c("type", "init", "est")] <- list("fixed", 0, 0)
    pt["ysv", "type"] <- "1-j"; pt["ys", "type"] <- "ysv*1/1"; pt["y", "type"] <- "1-j"
    pt["mx01y", c("type", "init", "est")] <- list("fixed", 0.9999, 0.9999)
  }
  if (grepl("\\+J$", model)) {
    # Start d, e, and x at the non-J estimates, with j close to 0, as in the example code 
    # provided by Professor Upchurch
    for (p in c("d", "e", if (x_free) "x")) { pt[p, "init"] <- start[[p]]; pt[p, "est"] <- start[[p]] }
    pt["j", c("type", "init", "est")] <- list("free", 0.0001, 0.0001)
    if (base == "DIVALIKE")    { pt["j", "min"] <- 0.00001; pt["j", "max"] <- 1.99999 }
    if (base == "BAYAREALIKE") {
      pt["j", "min"] <- 0.00001; pt["j", "max"] <- 0.99999
      pt["d", "min"] <- 0.0000001; pt["d", "max"] <- 4.9999999
      pt["e", "min"] <- 0.0000001; pt["e", "max"] <- 4.9999999
    }
  }
  ro$BioGeoBEARS_model_object@params_table <- pt
  check_BioGeoBEARS_run(ro)
  # Check that the free parameters are exactly the ones intended
  free <- rownames(pt)[pt$type == "free"]
  stopifnot(setequal(free, c("d", "e", if (x_free) "x", if (grepl("\\+J$", model)) "j")))
  ro
}
# Fitting a model without +J, then the same model with +J started from its estimates
fit_pair <- function(tk, base, file_of, label = "", ...) {
  res0 <- fit_or_load(file_of(tk, base), function() make_run(TREES[[tk]], base, ...), paste(tk, base, label))
  start <- if (DRY) c(d = 0.01, e = 0.01, j = 0, x = 0) else if (is.null(res0)) return(invisible(NULL)) else get_pars(res0)
  fit_or_load(file_of(tk, paste0(base, "+J")), function() make_run(TREES[[tk]], paste0(base, "+J"), as.list(start), ...),
              paste(tk, paste0(base, "+J"), label))
  invisible(NULL)
}

if (run("2")) for (tk in TREE_KEYS) for (base in opt("model", c("DEC", "DIVALIKE", "BAYAREALIKE")))
  fit_pair(tk, base, function(tk, model) file.path(OUT_DIR, sprintf("%s_%s+x.Rdata", tk, model)), "+x")

## DOES DISPERSAL DEPEND ON DISTANCE?
if (run("2c")) for (tk in TREE_KEYS)
  fit_pair(tk, "BAYAREALIKE", function(tk, model) file.path(OUT_DIR, "step2c_no_x", sprintf("%s_%s_x0.Rdata", tk, model)),
           "(x = 0)", x_free = FALSE)

## TABLE 2. MODEL COMPARISON AND LIKELIHOOD-RATIO TESTS
if (run("T2")) local({
  LRT <- rbind(c("DEC+J+x", "DEC+x"), c("DIVALIKE+J+x", "DIVALIKE+x"), c("BAYAREALIKE+J+x", "BAYAREALIKE+x"),
               c("BAYAREALIKE+J (x = 0)", "BAYAREALIKE (x = 0)"),
               c("BAYAREALIKE+x", "BAYAREALIKE (x = 0)"), c("BAYAREALIKE+J+x", "BAYAREALIKE+J (x = 0)"))
  comp <- tests <- NULL
  for (tk in names(TREES)) {
    r <- lapply(setNames(names(MODEL_FILES), names(MODEL_FILES)), function(m) model_res(tk, m))
    LnL <- sapply(r, get_lnL); k <- sapply(r, n_free)
    z <- data.frame(tree = tk, model = names(r), LnL = LnL, n_params = k, AICc = aicc(LnL, k))
    z$delta_AICc <- z$AICc - min(z$AICc)
    z$AICc_weight <- exp(-z$delta_AICc / 2) / sum(exp(-z$delta_AICc / 2))
    z <- cbind(z, t(sapply(r, get_pars))); z <- z[order(z$AICc), ]; rownames(z) <- NULL
    write.csv(z[-1], file.path(OUT_DIR, sprintf("%s_model_comparison_AICc.csv", tk)), row.names = FALSE)
    cat(tk, ": best model =", z$model[1], "\n")
    tt <- do.call(rbind, lapply(seq_len(nrow(LRT)), function(i) {
      a <- LRT[i, 1]; n <- LRT[i, 2]; D <- 2 * (LnL[[a]] - LnL[[n]]); df <- k[[a]] - k[[n]]; stopifnot(df == 1, D > 0)
      p <- as.numeric(AICstats_2models(LnL[[a]], LnL[[n]], k[[a]], k[[n]])$pval)
      stopifnot(abs(p / pchisq(D, df, lower.tail = FALSE) - 1) < 1e-6)
      data.frame(tree = tk, alternative = a, null = n, LnL_alternative = LnL[[a]], LnL_null = LnL[[n]],
                 LRT_statistic = D, df = df, p = p) }))
    write.csv(tt[-1], file.path(OUT_DIR, sprintf("%s_LRT_tests.csv", tk)), row.names = FALSE)
    comp <- rbind(comp, z); tests <- rbind(tests, tt)
  }
  out <- data.frame(Tree = TREE_NAMES[comp$tree], Model = comp$model, k = comp$n_params, LnL = f2(comp$LnL), AICc = f2(comp$AICc),
    `ΔAICc` = f2(comp$delta_AICc),
    `Akaike weight` = ifelse(comp$AICc_weight > 0.999, ">0.999", formatC(comp$AICc_weight, format = "e", digits = 1)),
    d = sig(comp$d), e = ifelse(comp$e < 1e-9, "<1e-9", sig(comp$e)), j = ifelse(comp$j == 0, "0 (fixed)", sig(comp$j)),
    x = ifelse(comp$x == 0, "0 (fixed)", f2(comp$x, 3)), check.names = FALSE)
  stopifnot(all(comp$AICc_weight > 0.999 | comp$AICc_weight < 0.001))
  # Each test is written in the row of its more complex model: "statistic (p)"
  test_col <- function(m, sel) { t <- tests[sel, ]; i <- match(paste(m$tree, m$model), paste(t$tree, t$alternative)); ifelse(is.na(i), "–", sprintf("%s (%s)", f2(t$LRT_statistic), pfmt(t$p))[i]) }
  # Compare +J against no J, and the rest with +x free against no x (x = 0)
  is_J <- sub("[+]J", "", tests$alternative) == tests$null              
  stopifnot(sum(is_J) == 8, sum(!is_J) == 4)
  out$`LRT: effect of J (p)` <- test_col(comp, is_J); out$`LRT: effect of distance (p)` <- test_col(comp, !is_J)
  stopifnot(sum(out$`LRT: effect of J (p)` != "–") == 8, sum(out$`LRT: effect of distance (p)` != "–") == 4)
  print(out, row.names = FALSE)
  write_table(out, "table_2_model_comparison")
})

## SENSITIVITY: TEST EUROPE AND ASIA IN CONTACT AT 60-50 Ma (TO TEST THE EFFECT OF 
## DRAWING THE WEST SIBERIAN SEA)
ORIG_DISTS <- file.path(IN_DIR, "distances_7.txt")             
EA_DISTS   <- file.path(IN_DIR, "distances_7_EA_contact.txt")
F100_DISTS <- file.path(IN_DIR, "distances_7_floor100.txt")

## Writes a modified distances file 
write_new_dists <- function(new, fn) {
  index <- read.csv(file.path(IN_DIR, "tree_index.csv")); r <- index[match(TREES, index$tree_file), ]
  stopifnot(all(r$distsfn == ORIG_DISTS), all(r$timesfn == file.path(IN_DIR, "timeperiods_7_adj1.txt")))
  times <- as.numeric(readLines(r$timesfn[1])); stopifnot(isTRUE(all.equal(times, c(2.8, 19, 33.901, 41.03, 48.07, 56, 63.8))))
  stopifnot(identical(dists_lines(read_dists(ORIG_DISTS)), readLines(ORIG_DISTS)))   
  # Reproduces the original
  lines <- dists_lines(new)
  if (file.exists(fn)) stopifnot(identical(readLines(fn), lines)) else writeLines(lines, fn)
  stopifnot(all(mapply(function(a, b) max(abs(a - b)) < 1e-9, read_dists(fn), new)))
}

if (run("2d")) local({
  old <- new <- read_dists(ORIG_DISTS)
  # For slices 56-48.07 Ma and 63.8-56 Ma
  stopifnot(old[[6]]["E", "A"] == 6.149, old[[7]]["E", "A"] == 4.400)       
  for (s in 6:7) new[[s]]["E", "A"] <- new[[s]]["A", "E"] <- 1
  stopifnot(sum(unlist(Map(`!=`, old, new))) == 4)
  # Nothing else changed
  write_new_dists(new, EA_DISTS)
  for (tk in TREE_KEYS) fit_pair(tk, "BAYAREALIKE", function(tk, model)
    file.path(OUT_DIR, "step2d_EA_contact", sprintf("%s_%s_EAcontact.Rdata", tk, model)), "+x, Europe-Asia contact", distsfn = EA_DISTS)
})

if (run("2e")) local({
  old <- read_dists(ORIG_DISTS)
  new <- lapply(old, function(m) { n <- round(pmax(m, 2) / 2, 3); diag(n) <- 1; n })
  # Compare the pairs that become contact and their old distances
  gained <- do.call(rbind, lapply(seq_along(old), function(s) { w <- which(upper.tri(old[[s]]) & old[[s]] > 1 & new[[s]] == 1, arr.ind = TRUE)
    if (nrow(w)) data.frame(slice = s, pair = paste0(AREAS[w[, 1]], AREAS[w[, 2]]), old = old[[s]][w]) }))
  stopifnot(identical(gained$slice, c(1L, 3L, 6L)), identical(gained$pair, c("EF", "NA", "NA")), all(gained$old == c(1.779, 1.063, 1.981)))
  write_new_dists(new, F100_DISTS)
  for (tk in TREE_KEYS) fit_pair(tk, "BAYAREALIKE", function(tk, model)
    file.path(OUT_DIR, "step2e_floor100", sprintf("%s_%s_floor100.Rdata", tk, model)), "+x, 100 km floor", distsfn = F100_DISTS)
})

## TABLE S6. TESTS OF THE DISTANCE ASSUMPTIONS (SENSITIVITY: 100 km CONTACT FLOOR INSTEAD OF 50 km)
if (run("TS6")) local({
  RUNS <- list(
    list(lab = "Main: x estimated, 50 km floor, Europe-Asia seaway gap",   f = "%s_BAYAREALIKE+J+x.Rdata", d = ORIG_DISTS),
    list(lab = "x = 0 (distance has no effect)",                           f = "step2c_no_x/%s_BAYAREALIKE+J_x0.Rdata", d = ORIG_DISTS),
    list(lab = "Europe-Asia in contact (no seaway gap at 50-60 Ma)",       f = "step2d_EA_contact/%s_BAYAREALIKE+J_EAcontact.Rdata", d = EA_DISTS),
    list(lab = "100 km contact floor",                                     f = "step2e_floor100/%s_BAYAREALIKE+J_floor100.Rdata", d = F100_DISTS))
  t5 <- do.call(rbind, lapply(names(TREES), function(tk) {
    main <- NA
    do.call(rbind, lapply(RUNS, function(r) {
      res <- load_res(file.path(OUT_DIR, sprintf(r$f, tk))); stopifnot(res$inputs$distsfn == r$d)
      pr <- get_pars(res); k <- n_free(res); a <- aicc(res$total_loglikelihood, k); ns <- node_summ(res)
      if (is.na(main)) main <<- a
      data.frame(Tree = TREE_NAMES[[tk]], Analysis = r$lab, k = k, LnL = f2(res$total_loglikelihood), AICc = f2(a),
                 `ΔAICc vs main` = f2(a - main), d = sig(pr[["d"]]), e = sig(pr[["e"]]), j = sig(pr[["j"]]),
                 x = ifelse(pr[["x"]] == 0, "0 (fixed)", f2(pr[["x"]], 3)),
                 `Root: best (p)` = sprintf("%s (%s)", ns["ROOT", "best"], f2(ns["ROOT", "p_best"])),
                 `Root P(F)` = f2(ns["ROOT", "P_F"]), `Root P(E)` = f2(ns["ROOT", "P_E"]),
                 `Crown: best (p)` = sprintf("%s (%s)", ns["CROWN", "best"], f2(ns["CROWN", "p_best"])), check.names = FALSE)
    }))
  }))
  write_table(t5, "table_S6_distance_tests")
})

## THE BEST MODEL ON OTHER DATINGS OF THE SAME TREES (dating uncertainty)
if (run("3")) for (mode in opt("mode", c("fixed", "gensa"))) for (tk in TREE_KEYS) local({
  stopifnot(mode %in% c("fixed", "gensa"))
  START <- as.list(get_pars(model_res(tk, "BAYAREALIKE+J+x")))
  files <- sort(grep(sprintf("/%s_P1[ac]_P2a_100trees/tree_[0-9]{3}_", tk), read.csv(file.path(IN_DIR, "tree_index.csv"))$tree_file, value = TRUE))
  stopifnot(length(files) == 100, identical(as.integer(sub(".*/tree_([0-9]{3})_.*", "\\1", files)), 1:100))
  ids <- as.integer(strsplit(opt("trees", if (mode == "fixed") "1-100" else "1-10"), "-")[[1]]); if (length(ids) == 2) ids <- ids[1]:ids[2]
  build <- function(trfn) { ro <- make_run(trfn, BEST, START)
    ro$BioGeoBEARS_model_object@params_table["j", c("init", "est")] <- START$j; check_BioGeoBEARS_run(ro); ro }
  for (i in ids) fit_or_load(file.path(OUT_DIR, "step3_BAYAREALIKE+J+x", mode, sprintf("%s_tree_%03d.Rdata", tk, i)),
    function() build(files[i]), sprintf("%s %s+x %s, dated tree %d", tk, BEST, mode, i),
    fit = if (mode == "fixed") function(ro) bears_optim_run(ro, skip_optim = TRUE, skip_optim_option = "return_all") else bears_optim_run)
})

## RANGES AT THE ROOT AND AT THE CROWN OF LIVING BATS
if (run("3b")) local({
  s2 <- do.call(rbind, lapply(names(TREES), function(tk) do.call(rbind, lapply(sort(grep("[+]x$", names(MODEL_FILES), value = TRUE)),
    function(m) cbind(tree = tk, model = m, summarise_res(model_res(tk, m)))))))
  write.csv(s2, file.path(SUM_DIR, "step2_root_crown_all_models.csv"), row.names = FALSE)
  print(s2[, c("tree", "model", "node", "LnL", "best_range", "p_best", "second_range", "p_second", "P_incl_E", "P_incl_F")],
        digits = 3, row.names = FALSE)
  for (mode in c("fixed", "gensa")) {
    fs <- list.files(file.path(OUT_DIR, "step3_BAYAREALIKE+J+x", mode), pattern = "^tree[13]_tree_[0-9]{3}\\.Rdata$", full.names = TRUE)
    if (!length(fs)) next
    s3 <- do.call(rbind, lapply(fs, function(f) { res <- load_res(f)
      cbind(tree = sub("_.*", "", basename(f)), sample = sub("^tree[13]_(tree_[0-9]{3}).*", "\\1", basename(f)),
            t(get_pars(res)), summarise_res(res)) }))
    rownames(s3) <- NULL
    write.csv(s3, file.path(SUM_DIR, sprintf("step3_%s_per_tree.csv", mode)), row.names = FALSE)
    sink(file.path(SUM_DIR, sprintf("step3_%s_summary.txt", mode)), split = TRUE)
    cat(sprintf("\n================ '%s': BAYAREALIKE+J+x ================\n", mode))
    for (tk in names(TREES)) for (nm in c("ROOT", "CROWN")) {
      z <- s3[s3$tree == tk & s3$node == nm, ]; if (!nrow(z)) next
      cat(sprintf("\n%s %s: %d trees; age %.2f-%.2f Ma (median %.2f); LnL %.2f to %.2f (median %.2f)\n",
                  tk, nm, nrow(z), min(z$age_Ma), max(z$age_Ma), median(z$age_Ma), min(z$LnL), max(z$LnL), median(z$LnL)))
      tb <- table(z$best_range); cat("  most probable range, number of trees:", paste(names(tb), as.integer(tb), collapse = " | "), "\n")
      pc <- grep("^P_incl_", names(z), value = TRUE); q <- sapply(z[pc], quantile, c(0.025, 0.5, 0.975)); colnames(q) <- sub("P_incl_", "", colnames(q))
      cat("  P(range includes area): 2.5% / median / 97.5% across trees\n"); print(round(q, 3))
    }
    if (mode == "gensa") for (tk in names(TREES)) { cat("\nParameter estimates across trees,", tk, "\n")
      print(sapply(s3[s3$node == "ROOT" & s3$tree == tk, c("d", "e", "j", "x", "LnL")], summary), digits = 4) }
    sink()
  }
})

## FIXED PARAMETERS vs RE-ESTIMATION on the same 20 dated trees (001-010 per topology)
if (run("3c")) local({
  OUT <- SUM_DIR
  fx <- read.csv(file.path(OUT, "step3_fixed_per_tree.csv"))
  gs <- read.csv(file.path(OUT, "step3_gensa_per_tree.csv"))
  stopifnot(nrow(gs) == 40)
  key <- c("tree", "sample", "node")
  m <- merge(fx, gs, by = key, suffixes = c("_fixed", "_gensa"))
  stopifnot(nrow(m) == 40, all(abs(m$age_Ma_fixed - m$age_Ma_gensa) < 1e-9))  
  pc <- grep("^P_incl_[A-Z]_fixed$", names(m), value = TRUE)
  dP <- abs(as.matrix(m[pc]) - as.matrix(m[sub("_fixed$", "_gensa", pc)]))
  same_pars <- with(m, abs(d_fixed - d_gensa) < 1e-12 & abs(e_fixed - e_gensa) < 1e-12 &
                       abs(j_fixed - j_gensa) < 1e-12 & abs(x_fixed - x_gensa) < 1e-12)
  out <- data.frame(m[key], age_Ma = m$age_Ma_fixed,
                    LnL_fixed = m$LnL_fixed, LnL_gensa = m$LnL_gensa, LnL_gain = m$LnL_gensa - m$LnL_fixed,
                    d_gensa = m$d_gensa, e_gensa = m$e_gensa, j_gensa = m$j_gensa, x_gensa = m$x_gensa,
                    best_fixed = m$best_range_fixed, p_best_fixed = m$p_best_fixed,
                    best_gensa = m$best_range_gensa, p_best_gensa = m$p_best_gensa,
                    same_best_range = m$best_range_fixed == m$best_range_gensa,
                    max_abs_change_P_incl = apply(dP, 1, max),
                    area_of_max_change = sub("P_incl_(.)_fixed", "\\1", pc)[apply(dP, 1, which.max)],
                    gensa_returned_start = same_pars)
  out <- out[order(out$tree, out$node, out$sample), ]
  write.csv(out, file.path(OUT, "step3_fixed_vs_gensa_paired.csv"), row.names = FALSE)
  print(out[, c("tree", "sample", "node", "LnL_gain", "best_fixed", "p_best_fixed", "best_gensa", "p_best_gensa",
                "max_abs_change_P_incl", "area_of_max_change", "gensa_returned_start")], digits = 3, row.names = FALSE)
  cat("\nSummary by tree and node (trees where GenSA moved from its start only):\n")
  for (tk in unique(out$tree)) for (nd in c("ROOT", "CROWN")) {
    z <- out[out$tree == tk & out$node == nd & !out$gensa_returned_start, ]
    cat(sprintf("%s %s: %d trees; same most probable range in %d; LnL gain %.2f-%.2f; max change in P(incl.) %.3f\n",
                tk, nd, nrow(z), sum(z$same_best_range), min(z$LnL_gain), max(z$LnL_gain), max(z$max_abs_change_P_incl)))
  }
  cat("Wrote", file.path(OUT, "step3_fixed_vs_gensa_paired.csv"), "\n")
})

## PROBABILITY OF EACH SINGLE-AREA RANGE AT THE ROOT AND CROWN, all 200 dated trees
if (run("3d")) local({
  files <- list.files(file.path(OUT_DIR, "step3_BAYAREALIKE+J+x", "fixed"), pattern = "^tree[13]_tree_[0-9]{3}\\.Rdata$", full.names = TRUE)
  stopifnot(length(files) == 200)
  out <- do.call(rbind, lapply(files, function(f) {
    res <- load_res(f); rng <- range_labels(res); z <- tree_info(res); P <- node_probs(res); nodes <- c(ROOT = z$root, CROWN = z$crown)
    do.call(rbind, lapply(names(nodes), function(nm) { p <- P[nodes[[nm]], ]
      data.frame(tree = sub("_.*", "", basename(f)), sample = sub("^tree[13]_(tree_[0-9]{3})\\.Rdata$", "\\1", basename(f)),
                 node = nm, node_number = nodes[[nm]], age_Ma = z$age[nodes[[nm]]], t(setNames(p[match(AREAS, rng)], paste0("P_", AREAS))),
                 P_multi = sum(p[nchar(rng) > 1 & rng != "_"]), P_null = sum(p[rng == "_"])) })) }))
  rownames(out) <- NULL
  ## Checks that same trees and nodes as before; P(X alone) <= P(includes X); rows sum to 1
  k <- merge(out, read.csv(file.path(SUM_DIR, "step3_fixed_per_tree.csv")), by = c("tree", "sample", "node"))
  stopifnot(nrow(k) == 400, all(k$node_number.x == k$node_number.y), all(abs(k$age_Ma.x - k$age_Ma.y) < 1e-9))
  for (a in AREAS) stopifnot(all(k[[paste0("P_", a)]] <= k[[paste0("P_incl_", a)]] + 1e-12))
  stopifnot(all(abs(rowSums(out[, grep("^P_", names(out))]) - 1) < 1e-6))
  write.csv(out, file.path(SUM_DIR, "step3_fixed_single_area_probs.csv"), row.names = FALSE)
  for (tk in names(TREES)) for (nd in c("ROOT", "CROWN")) { z <- out[out$tree == tk & out$node == nd, ]
    cat("\n", tk, nd, "(2.5%, median, 97.5% over 100 trees)\n")
    print(round(sapply(c("F", "E", "I", "A", "multi"), function(a) quantile(z[[paste0("P_", a)]], c(0.025, 0.5, 0.975))), 3)) }
})

## TABLE S5. ANCESTRAL RANGE AT THE ROOT AND AT THE CROWN OF LIVING BATS
## 100 dated trees with parameters fixed and 10 re-estimated 
if (run("TS5")) local({
  q3 <- function(x) sprintf("%s [%s–%s]", f2(median(x)), f2(quantile(x, 0.025)), f2(quantile(x, 0.975)))
  qr <- function(x) sprintf("%s (%s–%s)", f2(median(x)), f2(min(x)), f2(max(x)))
  cnt <- function(b) { t <- sort(table(b), decreasing = TRUE); paste(sprintf("%s %d", names(t), as.integer(t)), collapse = ", ") }
  LAB <- c(ROOT = "Root", CROWN = "Crown of living bats"); t4 <- list()
  for (tk in names(TREES)) {
    rep_s <- node_summ(model_res(tk, "BAYAREALIKE+J+x"))
    many <- function(mode, n) lapply(1:n, function(i) node_summ(load_res(file.path(OUT_DIR, "step3_BAYAREALIKE+J+x", mode, sprintf("%s_tree_%03d.Rdata", tk, i)))))
    fx <- many("fixed", 100); gs <- many("gensa", 10)
    for (nd in names(LAB)) {
      one <- function(src, n, z, fun) data.frame(Topology = TREE_NAMES[[tk]], Node = LAB[[nd]], Source = src, n = n, `Node age (Ma)` = fun(z$age),
        `Most probable range (no. of trees)` = if (n == 1) z$best else cnt(z$best), `P(F)` = fun(z$P_F), `P(E)` = fun(z$P_E),
        `P(I)` = fun(z$P_I), `P(A)` = fun(z$P_A), `P(several areas)` = fun(z$P_multi), check.names = FALSE)
      pick <- function(l) do.call(rbind, lapply(l, function(z) z[nd, ]))
      t4[[length(t4) + 1]] <- rbind(one("Representative tree", 1, rep_s[nd, ], f2), one("Fixed parameters", 100, pick(fx), q3), one("Parameters re-estimated", 10, pick(gs), qr))
    }
  }
  t4 <- do.call(rbind, t4)
  ## Checks the fixed-parameter rows agree with earlier parts
  s3d <- read.csv(file.path(SUM_DIR, "step3_fixed_single_area_probs.csv")); s3b <- read.csv(file.path(SUM_DIR, "step3_fixed_per_tree.csv"))
  for (tk in names(TREES)) for (nd in names(LAB)) {
    z <- t4[t4$Topology == TREE_NAMES[[tk]] & t4$Node == LAB[[nd]] & t4$Source == "Fixed parameters", ]; w <- s3d$tree == tk & s3d$node == nd
    stopifnot(z$`P(F)` == q3(s3d$P_F[w]), z$`P(E)` == q3(s3d$P_E[w]), z$`Most probable range (no. of trees)` == cnt(s3b$best_range[s3b$tree == tk & s3b$node == nd]))
  }
  pg <- read.csv(file.path(SUM_DIR, "step3_fixed_vs_gensa_paired.csv")); pr <- pg[pg$node == "ROOT", ]; stopifnot(nrow(pr) == 20, all(pg$same_best_range))
  xr <- function(tk) sprintf("%.2f to %.2f", min(pr$x_gensa[pr$tree == tk]), max(pr$x_gensa[pr$tree == tk]))
  write_table(t4, "table_S5_root_and_crown_ranges")
  cat(sprintf("For the caption of Table S5: %d of the 20 re-estimated trees (%s) returned the starting values; 
              LnL rose by at most %s (median %s); x from %s (Tree 1) and %s (Tree 3)\n",
              sum(pr$gensa_returned_start), paste(paste(pr$tree, pr$sample)[pr$gensa_returned_start], collapse = "; "), 
              f2(max(pr$LnL_gain)), f2(median(pr$LnL_gain)), xr("tree1"), xr("tree3")))
})

## FIGURE S3. Root and crown ranges against the Root Age across the 200 dated trees
if (run("3e")) local({
  # Set grey to be the colour representing the other areas besides E and F
  COLS <- c(COLS, multi = "#777777")                                      
  AREA_NAMES <- c(E = "Europe", F = "Africa", I = "India", A = "Asia", multi = "")
  SERIES <- list(ROOT = c("F", "E", "multi"), CROWN = c("E", "F", "I", "A", "multi"))
  lab_of <- function(a) if (a == "multi") "P(several areas)" else sprintf("P(%s) %s", a, AREA_NAMES[[a]])
  SLICE_OLDEST <- 63.8

  # The 200 dated trees: P(X) at root and crown, with the root age of the same dated tree
  p <- read.csv(file.path(OUT_DIR, "step3_summaries", "step3_fixed_single_area_probs.csv"))
  stopifnot(nrow(p) == 400, all(abs(rowSums(p[, c(paste0("P_", AREAS), "P_multi", "P_null")]) - 1) < 1e-6))
  root_age <- p[p$node == "ROOT", c("tree", "sample", "age_Ma")]
  names(root_age)[3] <- "root_age"
  p <- merge(p, root_age, by = c("tree", "sample"))
  stopifnot(nrow(p) == 400, all(table(p$tree, p$node) == 100))

  # Representative trees: same quantities from the saved fits
  rep_vals <- list()
  for (tk in names(TREE_NAMES)) {
    res <- model_res(tk, "BAYAREALIKE+J+x"); z <- tree_info(res); P <- node_probs(res); rng <- range_labels(res)
    for (nd in names(SERIES)) {
      v <- if (nd == "ROOT") z$root else z$crown
      single <- setdiff(SERIES[[nd]], "multi")
      pv <- setNames(c(P[v, match(single, rng)], sum(P[v, nchar(rng) > 1 & rng != "_"])), c(single, "multi"))
      # Check that every plotted area reaches 0.05 on the representative tree
      stopifnot(all(pv[single] >= 0.05))         
      rep_vals[[paste(tk, nd)]] <- list(root_age = z$age[z$root], P = pv)
    }
  }

  # Spearman correlations (root age vs P(X)), per topology, node and area
  stats <- do.call(rbind, lapply(names(TREE_NAMES), function(tk) do.call(rbind, lapply(names(SERIES), function(nd)
    do.call(rbind, lapply(SERIES[[nd]], function(a) {
      z <- p[p$tree == tk & p$node == nd, ]
      ct <- suppressWarnings(cor.test(z$root_age, z[[paste0("P_", a)]], method = "spearman", exact = FALSE))
      data.frame(tree = tk, node = nd, area = a, n = nrow(z), rho = unname(ct$estimate), p_value = ct$p.value,
                 P_median = median(z[[paste0("P_", a)]]), P_q025 = unname(quantile(z[[paste0("P_", a)]], 0.025)),
                 P_q975 = unname(quantile(z[[paste0("P_", a)]], 0.975)))
    }))))))
  # Root: Africa's share of the two leading single areas
  share <- do.call(rbind, lapply(names(TREE_NAMES), function(tk) {
    z <- p[p$tree == tk & p$node == "ROOT", ]; y <- z$P_F / (z$P_F + z$P_E)
    ct <- suppressWarnings(cor.test(z$root_age, y, method = "spearman", exact = FALSE))
    data.frame(tree = tk, node = "ROOT", area = "F_share_of_F_plus_E", n = nrow(z), rho = unname(ct$estimate),
               p_value = ct$p.value, P_median = median(y), P_q025 = unname(quantile(y, 0.025)),
               P_q975 = unname(quantile(y, 0.975)))
  }))
  write.csv(rbind(stats, share), file.path(OUT_DIR, "step3_summaries", "figS3_spearman.csv"), row.names = FALSE)
  stats_print <- rbind(stats, share)
  print(within(stats_print, { rho <- round(rho, 2); p_value <- signif(p_value, 2); P_median <- round(P_median, 3)
                        P_q025 <- round(P_q025, 3); P_q975 <- round(P_q975, 3) }), row.names = FALSE)
  cat("trees with root older than", SLICE_OLDEST, "Ma:", sum(root_age$root_age > SLICE_OLDEST), "of", nrow(root_age),
      "| root age range", round(range(root_age$root_age), 2), "\n")

  # Figure: rows = root, crown; columns = Tree 1 and Tree 3
  fmt_p <- function(x) if (x < 0.001) "p < 0.001" else sprintf("p = %.3f", x)
  XLIM <- c(55.5, 86); YLIM <- c(0, 1)
  draw <- function() {
    par(mfrow = c(2, 2), mar = c(3.2, 3.6, 2.2, 0.8), oma = c(0, 0, 0, 0), mgp = c(2, 0.5, 0), tcl = -0.3,
        family = "Helvetica", las = 1)
    k <- 0
    for (nd in names(SERIES)) for (tk in names(TREE_NAMES)) {
      k <- k + 1
      z <- p[p$tree == tk & p$node == nd, ]
      plot(NA, xlim = XLIM, ylim = YLIM, xaxs = "i", yaxs = "i", xlab = "Root age (Ma)",
           ylab = "P(X)", cex.axis = 0.8, cex.lab = 0.9)
      abline(v = SLICE_OLDEST, lty = 2, col = "grey50", lwd = 0.8)
      for (a in SERIES[[nd]]) {
        y <- z[[paste0("P_", a)]]
        points(z$root_age, y, pch = 16, cex = 0.55, col = adjustcolor(COLS[[a]], alpha.f = 0.6))
        lw <- lowess(z$root_age, y, f = 2 / 3); lines(lw, col = COLS[[a]], lwd = 1.4)
        rv <- rep_vals[[paste(tk, nd)]]
        points(rv$root_age, rv$P[[a]], pch = 21, bg = COLS[[a]], col = "black", cex = 1.3, lwd = 1)
      }
      ttl <- sprintf("%s  %s, %s", LETTERS[k], if (nd == "ROOT") "Root" else "Crown of living bats", TREE_NAMES[[tk]])
      mtext(ttl, side = 3, line = 0.6, adj = 0, font = 2, cex = 0.75)
      s <- stats[stats$tree == tk & stats$node == nd, ]
      leg <- sapply(seq_len(nrow(s)), function(i)
        as.expression(bquote(.(paste0(lab_of(s$area[i]), ":")) ~ rho == .(sub("^-0.00$", "0.00", sprintf("%.2f", s$rho[i]))) *
                             "," ~ .(fmt_p(s$p_value[i])))))
      legend("topright", legend = leg, pch = 16, col = COLS[s$area], cex = 0.68, bty = "n", inset = c(0.01, 0.01))
      if (k == 1) text(SLICE_OLDEST + 0.4, 0.03, "63.8 Ma", adj = c(0, 0), cex = 0.6, col = "grey40")
    }
  }
  base <- file.path(FIG_DIR, "figure_S3_root_age")
  pdf(paste0(base, ".pdf"), width = 7.5, height = 6.2, family = "Helvetica"); draw(); dev.off()
  png(paste0(base, ".png"), width = 7.5, height = 6.2, units = "in", res = 300, type = if (capabilities("aqua")) "quartz" else "cairo"); draw(); dev.off()
  cat("Wrote", paste0(base, ".pdf"), "and .png\n")
})

## CHRONOGRAMS OF ANCESTRAL RANGES - Figure 3 (Tree 1), Figure S2 (Tree 3)
if (run("4")) local({
  MAIN_MODEL <- "BAYAREALIKE+J+x"
  MODELS <- list(
    "BAYAREALIKE+J+x"  = list(file = "%s_BAYAREALIKE+J+x.Rdata",          title = "BAYAREALIKE+J+x"),
    "BAYAREALIKE+x"    = list(file = "%s_BAYAREALIKE+x.Rdata",            title = "BAYAREALIKE+x"),
    "DEC+J+x"          = list(file = "%s_DEC+J+x.Rdata",                  title = "DEC+J+x"),
    "DEC+x"            = list(file = "%s_DEC+x.Rdata",                    title = "DEC+x"),
    "DIVALIKE+J+x"     = list(file = "%s_DIVALIKE+J+x.Rdata",             title = "DIVALIKE+J+x"),
    "DIVALIKE+x"       = list(file = "%s_DIVALIKE+x.Rdata",               title = "DIVALIKE+x"),
    "BAYAREALIKE+J_x0" = list(file = "step2c_no_x/%s_BAYAREALIKE+J_x0.Rdata", title = "BAYAREALIKE+J (x = 0)"),
    "BAYAREALIKE_x0"   = list(file = "step2c_no_x/%s_BAYAREALIKE_x0.Rdata",   title = "BAYAREALIKE (x = 0)"))
  DEFAULT_MODELS <- c("BAYAREALIKE+J+x", "BAYAREALIKE+x", "BAYAREALIKE+J_x0", "DEC+J+x", "DEC+x",
                      "DIVALIKE+J+x", "DIVALIKE+x")
  MODEL_KEYS <- opt("model", DEFAULT_MODELS); stopifnot(all(MODEL_KEYS %in% names(MODELS)))

  OTHER_COL  <- "#BBBBBB"
  EVENT_COL  <- "#CC3311"
  # Shade the expanded windows to indicate those time periods are not linearly scaled
  EXPAND_COL <- "#EAF1F7"  
  PIE_MIN    <- 0.05

  # Set the oldest age drawn to be just older than both roots (56.86 Ma and 56.95 Ma)
  AXIS_OLD  <- 58         
  # First expanded window to show the root, crown, and the early Eocene radiation
  EXPAND    <- c(57, 47)  
  # Drawn EXPAND_K times wider than the rest of the axis
  EXPAND_K  <- 8          
  # Young window holds every node of the Noctilionoid clade, with a scale factor making it 
  # 24 plot units wide in both trees  
  YOUNG_WIN <- list(tree1 = c(1, 0), tree3 = c(4, 0))
  YOUNG_K   <- c(tree1 = 24, tree3 = 6)

  # ICS intervals; the three Holocene agesare drawn as one "Holocene" box in the age row
  EPOCHS <- data.frame(name = c("Paleocene", "Eocene", "Oligocene", "Miocene", "Pliocene", "Pleistocene", "Holocene"),
                       short = c("Pal.", "Eoc.", "Olig.", "Mioc.", "Plio.", "Pleist.", "Hol."),
                       tiny = c("Pa", "Eo", "Ol", "Mi", "Pli", "Ple", "Ho"),
                       b = c(66, 56, 33.9, 23.04, 5.333, 2.58, 0.0117), t = c(56, 33.9, 23.04, 5.333, 2.58, 0.0117, 0),
                       col = c("#FDA75F", "#FDB46C", "#FDC07A", "#FFFF00", "#FFFF99", "#FFF2AE", "#FEF2E0"))
  AGES <- data.frame(name = c("Danian", "Selandian", "Thanetian", "Ypresian", "Lutetian", "Bartonian",
                              "Priabonian", "Rupelian", "Chattian", "Aquitanian", "Burdigalian", "Langhian",
                              "Serravallian", "Tortonian", "Messinian", "Zanclean", "Piacenzian", "Gelasian",
                              "Calabrian", "Chibanian", "Late Pleistocene", "Holocene"),
                     short = c("Dan.", "Sel.", "Than.", "Ypr.", "Lut.", "Bart.", "Pria.", "Rup.", "Chat.",
                               "Aquit.", "Burd.", "Lang.", "Serr.", "Tort.", "Mess.", "Zanc.", "Piac.", "Gel.", "Cal.",
                               "Chib.", "L. Pl.", "Hol."),
                     tiny = c("Da", "Se", "Th", "Yp", "Lu", "Ba", "Pr", "Ru", "Ct", "Aq", "Bu", "La", "Sr",
                              "To", "Me", "Za", "Pc", "Ge", "Ca", "Cb", "LP", "Ho"),
                     b = c(66, 61.66, 59.24, 56, 48.07, 41.03, 37.71, 33.9, 27.3, 23.04, 20.45, 15.98,
                           13.82, 11.63, 7.246, 5.333, 3.6, 2.58, 1.8, 0.774, 0.129, 0.0117),
                     t = c(61.66, 59.24, 56, 48.07, 41.03, 37.71, 33.9, 27.3, 23.04, 20.45, 15.98, 13.82,
                           11.63, 7.246, 5.333, 3.6, 2.58, 1.8, 0.774, 0.129, 0.0117, 0),
                     col = c("#FDB462", "#FEBF65", "#FDBF6F", "#FCA773", "#FCB482", "#FDC091",
                             "#FDCDA1", "#FED99A", "#FEE6AA", "#FFFF33", "#FFFF41", "#FFFF4D",
                             "#FFFF59", "#FFFF66", "#FFFF73", "#FFFFB3", "#FFFFBF", "#FFEDB3",
                             "#FFF2C7", "#FFF2C7", "#FFF2C7", "#FEF2E0"))
  stopifnot(all(head(AGES$t, -1) == AGES$b[-1]), all(head(EPOCHS$t, -1) == EPOCHS$b[-1]),
            !anyDuplicated(AGES$short), !anyDuplicated(AGES$tiny), !anyDuplicated(EPOCHS$tiny))

  ## Axis-aligned text boxes (x0, x1, y0, y1) must not overlap!!
  no_overlap <- function(b) {
    if (length(b) > 1) for (i in 1:(length(b) - 1)) for (j in (i + 1):length(b)) {
      p <- b[[i]]; q <- b[[j]]
      if (p[1] < q[2] && q[1] < p[2] && p[3] < q[4] && q[3] < p[4])
        stop("labels overlap: ", names(b)[i], " / ", names(b)[j])
    }
    invisible(TRUE)
  }

  draw_tree <- function(tk, mk) {
    YW <- YOUNG_WIN[[tk]]; YK <- YOUNG_K[[tk]]
    fn <- file.path(OUT_DIR, sprintf(MODELS[[mk]]$file, tk))
    e <- new.env(); load(fn, envir = e); res <- e$res
    tr <- read.tree(res$inputs$trfn); nt <- length(tr$tip.label); nn <- nt + tr$Nnode
    stopifnot(is.null(tr$root.edge))
    # Do the distances act in this fit? (x free; with x fixed at 0, distance^0 = 1 everywhere)
    pt <- res$inputs$BioGeoBEARS_model_object@params_table
    x_free <- pt["x", "type"] == "free"
    stopifnot(x_free || (pt["x", "type"] == "fixed" && pt["x", "est"] == 0))
    if (x_free) stopifnot(basename(np(res$inputs$distsfn)) == "distances_7.txt")
    rng <- range_labels(res)
    res <- exact_fix(res); P <- res$ML_marginal_prob_each_state_at_branch_top_AT_node
    stopifnot(nrow(P) == nn, ncol(P) == length(rng), all(abs(rowSums(P) - 1) < 1e-6))
    best <- rng[apply(P, 1, which.max)]; pbest <- apply(P, 1, max)
    ## Corners: range of each daughter just AFTER the split
    PB <- res$ML_marginal_prob_each_state_at_branch_bottom_below_node
    stopifnot(nrow(PB) == nn, ncol(PB) == length(rng))
    ed_c <- tr$edge[, 2]                                     
    stopifnot(all(abs(rowSums(PB[ed_c, , drop = FALSE]) - 1) < 1e-6))
    cbest <- rng[apply(PB[ed_c, , drop = FALSE], 1, which.max)]; cpbest <- apply(PB[ed_c, , drop = FALSE], 1, max)
    # Only applicable if the daughter's range differs from the node's
    corner_diff <- cbest != best[tr$edge[, 1]]              

    # Tip ranges from the geography file must equal the tip probabilities
    tipr <- getranges_from_LagrangePHYLIP(np(res$inputs$geogfn))@df
    tip_rng <- apply(tipr[tr$tip.label, AREAS], 1, function(r) paste(AREAS[r == 1], collapse = ""))
    stopifnot(all(tip_rng == best[1:nt]), all(abs(pbest[1:nt] - 1) < 1e-9))

    # Ages
    h <- node.depth.edgelength(tr); age <- max(h) - h
    living <- abs(age[1:nt]) < 1e-6
    stopifnot(sum(living) == N_LIVING)
    root <- nt + 1; crown <- getMRCA(tr, tr$tip.label[living])
    kids <- split(tr$edge[, 2], tr$edge[, 1])
    desc_tips <- function(v) if (v <= nt) v else unlist(lapply(kids[[as.character(v)]], desc_tips))
    sub_int <- function(v) if (v <= nt) integer(0) else c(v, unlist(lapply(kids[[as.character(v)]], sub_int)))
    noct <- getMRCA(tr, c("Mystacina_tuberculata", "Noctilio_leporinus"))
    noct_nodes <- sub_int(noct)
    stopifnot(AXIS_OLD > age[root], age[root] < EXPAND[1], age[crown] > EXPAND[2],   
              all(age[noct_nodes] < YW[1]), all(living[desc_tips(noct)]))          

    # x positions using piecewise-linear age
    segs <- data.frame(old = c(AXIS_OLD, EXPAND[1], EXPAND[2], YW[1]),
                       young = c(EXPAND[1], EXPAND[2], YW[1], 0), k = c(1, EXPAND_K, 1, YK))
    xage <- function(a) sapply(a, function(z) sum(segs$k * pmax(0, segs$old - pmax(segs$young, z))))
    X_END <- xage(0)
    X <- xage(age)
    # Ensure parents must never appear right of their child
    stopifnot(all(X[tr$edge[, 1]] < X[tr$edge[, 2]] + 1e-9))   

    # y: tips in ladderised order (children ordered by number of tips, smaller first), and node = mean
    ntips <- sapply(seq_len(nn), function(v) length(desc_tips(v)))
    Y <- numeric(nn); nexty <- 0
    place <- function(v) {
      if (v <= nt) { nexty <<- nexty + 1; Y[v] <<- nexty; return(invisible()) }
      ch <- kids[[as.character(v)]]; ch <- ch[order(ntips[ch], ch)]
      for (c in ch) place(c)
      Y[v] <<- mean(range(Y[ch]))
    }
    place(root)
    # Place the first-placed tips at the top
    Y <- nt + 1 - Y                                      

    # Pie contents
    tip_lab <- paste0(ifelse(living, "", "†"), gsub("_", " ", tr$tip.label))
    # Printed names with open nomenclature and the subgenus in parentheses
    stopifnot(all(names(DISPLAY) %in% tr$tip.label), !any(living[match(names(DISPLAY), tr$tip.label)]))
    j <- match(names(DISPLAY), tr$tip.label); tip_lab[j] <- paste0("†", DISPLAY)
    pie_data <- function(v, nm, title) {
      p <- P[v, ]; o <- order(p, decreasing = TRUE)
      keep <- o[p[o] >= PIE_MIN][1:min(4, sum(p >= PIE_MIN))]
      vals <- c(p[keep], 1 - sum(p[keep])); a <- rng[keep]
      stopifnot(!("_" %in% a), vals[length(vals)] > 0)
      key <- c(ifelse(nchar(a) == 1, sprintf("P(%s) %.2f  %s", a, vals[seq_along(a)], AREA_NAMES[a]),
                      sprintf("P(%s) %.2f", a, vals[seq_along(a)])),
               sprintf("%.2f  all other ranges", vals[length(vals)]))
      # Do NOT have notes under the pies because it made too many words in our previous iterations of Figure 3!
      note <- character(0)                               
      list(v = v, vals = vals, a = a, key = key, note = note, title = title)
    }
    PIES <- list(c(pie_data(root, "ROOT", sprintf("Root\n%.1f Ma", age[root])), py = Y[root] - 4),
                 c(pie_data(crown, "CROWN", sprintf("Crown (living bats)\n%.1f Ma", age[crown])), py = Y[crown] - 6))
    multi_in_pies <- any(unlist(lapply(PIES, function(pp) nchar(pp$a) > 1)))
    CEX_KEY <- 0.42; CEX_NOTE <- 0.38; CEX_PT <- 0.5; PIE_R <- 0.26; KEY_IN <- 0.12   # Use KEY_IN for wedge + gap
    SQ_NODE <- 0.075; SQ_TIP <- 0.065; OFF_IN <- 0.05; CEX_TIP <- 0.43
    SQ_CORNER <- 0.05; 
    # Set gaps for clearance between symbols to improve readability
    GAP_IN <- 0.008                     
    tick_log <- NULL; ts_log <- NULL; corner_log <- NULL; ts_choice <- list()   
    
    # Device and frame
    draw <- function() {
      par(mar = c(0.4, 0.4, 0.4, 0.4), xpd = NA, family = "Helvetica")
      plot.new()
      # Margins from the text they hold 
      sw <- function(s, cex, font = 1) if (length(s)) max(strwidth(s, units = "inches", cex = cex, font = font)) else 0
      COL_IN <- max(2 * PIE_R + 0.05, sapply(PIES, function(pp)
        max(KEY_IN + sw(pp$key, CEX_KEY), sw(pp$note, CEX_NOTE), sw(strsplit(pp$title, "\n")[[1]], CEX_PT, 2))))
      LEFT_IN  <- 0.05 + COL_IN + 0.15                   # Set 0.15 to be clear of the tree
      # Right margin is the smallest that keeps every tip name (living or fossil) inside the figure.
      lab_in <- SQ_TIP + OFF_IN + strwidth(tip_lab, units = "inches", cex = CEX_TIP, font = 3) + 0.04
      f_i <- X[1:nt] / X_END; W <- par("pin")[1]
      RIGHT_IN <- max((lab_in - (1 - f_i) * (W - LEFT_IN)) / f_i)
      u <- X_END / (W - LEFT_IN - RIGHT_IN)              
      XLIM <- c(-LEFT_IN * u, X_END + RIGHT_IN * u)
      # Remove the title for Figure 3
      YBOT <- -7.2; TITLE <- !(mk == MAIN_MODEL && tk == "tree1")                
      YTOP <- nt + if (TITLE) 6 else 4.7
      plot.window(xlim = XLIM, ylim = c(YBOT, YTOP), xaxs = "i", yaxs = "i")
      upi <- diff(par("usr")[1:2]) / par("pin")[1]       
      vpi <- diff(par("usr")[3:4]) / par("pin")[2]      
      # Add space to the top of the tree area
      TOP <- nt + 0.6                                    

      # Shaded windows to be drawn first, but under everything
      boxes <- list()
      band_label <- function(nm, xm, lab) {              
        ym <- nt + 1.6
        text(xm, ym, lab, cex = 0.55, font = 3, col = "grey30")
        w <- strwidth(lab, cex = 0.55, font = 3); hh <- strheight(lab, cex = 0.55, font = 3)
        boxes[[nm]] <<- c(xm - w / 2, xm + w / 2, ym - hh / 2, ym + hh / 2)
      }
      rect(xage(EXPAND[1]), 0.4, xage(EXPAND[2]), TOP, col = EXPAND_COL, border = NA)
      band_label("expanded", mean(xage(c(56, EXPAND[2]))), sprintf("%g–%g Ma: %g× wider", EXPAND[1], EXPAND[2], EXPAND_K))
      rect(xage(YW[1]), 0.4, xage(YW[2]), TOP, col = EXPAND_COL, border = NA)
      band_label("expanded young", mean(xage(YW)), sprintf("%g–%g Ma: %g× wider", YW[1], YW[2], YK))
      # Draw event lines (only when the distances are in play!!), each label on its own row, right of its line
      if (x_free) {
        EV <- data.frame(a = c(56, 48.07), y = c(nt + 3.9, nt + 2.75),
                         lab = c("56 Ma: North America loses contact with Europe and Asia",
                                 "48.07 Ma: Europe-Asia and India-Asia come into contact"))
        g <- 0.05 * upi
        for (k in seq_len(nrow(EV))) {
          x0 <- xage(EV$a[k])
          segments(x0, 0.4, x0, EV$y[k] - 0.35, col = EVENT_COL, lty = 2, lwd = 0.9)
          w <- strwidth(EV$lab[k], cex = 0.5); hh <- strheight(EV$lab[k], cex = 0.5)
          text(x0 + g, EV$y[k], EV$lab[k], col = EVENT_COL, cex = 0.5, adj = c(0, 0.5))
          bx <- c(x0 + g, x0 + g + w, EV$y[k] - hh / 2, EV$y[k] + hh / 2)
          # Keep it inside the figure
          stopifnot(bx[1] > XLIM[1], bx[2] < XLIM[2])   
          # End this before the next event line
          if (k < nrow(EV)) stopifnot(bx[2] < xage(EV$a[k + 1]) - g)   
          boxes[[paste("event", EV$a[k])]] <- bx
          boxes[[paste("event line", EV$a[k])]] <- c(x0 - 0.01 * upi, x0 + 0.01 * upi, TOP + 0.01, EV$y[k] - 0.35)
        }
      }
      if (TITLE) {
        ttl <- sprintf("BioGeoBEARS %s, %s", MODELS[[mk]]$title, TREE_NAMES[[tk]])
        ty <- YTOP - 0.3
        text(XLIM[1] + 0.3, ty, ttl, adj = c(0, 1), cex = 0.75, font = 2)
        boxes$title <- c(XLIM[1] + 0.3, XLIM[1] + 0.3 + strwidth(ttl, cex = 0.75, font = 2),
                         ty - strheight(ttl, cex = 0.75, font = 2), ty)
      }
      # Ensure nothing above will cut into the tree
      boxes$tree <- c(0, X_END, -Inf, TOP)               
      no_overlap(boxes)

      # Branches
      for (k in seq_len(nrow(tr$edge))) {
        p <- tr$edge[k, 1]; c <- tr$edge[k, 2]
        segments(X[p], Y[c], X[c], Y[c], lwd = 0.7, lend = 1)
      }
      for (v in (nt + 1):nn) { ch <- kids[[as.character(v)]]; segments(X[v], min(Y[ch]), X[v], max(Y[ch]), lwd = 0.7, lend = 1) }

      # Range squares (one range spanning several areas will be represented by stripes)
      sq <- function(x, y, r, size_in, dot = FALSE) {
        a <- strsplit(r, "")[[1]]; a <- AREAS[AREAS %in% a]
        w <- size_in * upi; hgt <- size_in * vpi
        xs <- x - w / 2 + (0:length(a)) * w / length(a)
        for (i in seq_along(a)) rect(xs[i], y - hgt / 2, xs[i + 1], y + hgt / 2, col = COLS[a[i]], border = NA)
        rect(x - w / 2, y - hgt / 2, x + w / 2, y + hgt / 2, border = "grey15", lwd = 0.4)
        if (dot) points(x, y, pch = 21, bg = "white", col = "grey15", cex = 0.32, lwd = 0.4)
      }
      # Pie-slice symbol (for several colours, they should appear as concentric bands within the pies for readability)
      wedge <- function(x, y, size_in, cols) {
        r <- size_in * 1.25; cx <- x + r / 2 * upi; cy <- y - r / 2 * vpi
        t <- seq(pi / 2, pi, length.out = 20); m <- length(cols)
        for (k in seq_len(m)) {
          ro <- 1 - (k - 1) / m; ri <- 1 - k / m
          polygon(c(cx + ro * r * upi * cos(t), rev(cx + ri * r * upi * cos(t))),
                  c(cy + ro * r * vpi * sin(t), rev(cy + ri * r * vpi * sin(t))), col = cols[k], border = NA)
        }
        polygon(c(cx, cx + r * upi * cos(t)), c(cy, cy + r * vpi * sin(t)), col = NA, border = "grey15", lwd = 0.4)
      }
      range_cols <- function(r) if (r == "other") OTHER_COL else unname(COLS[AREAS[AREAS %in% strsplit(r, "")[[1]]]])
      for (v in (nt + 1):nn) sq(X[v], Y[v], best[v], SQ_NODE, dot = pbest[v] < 0.5)

      # Tips: ensure square is joined to the end of its branch
      off <- OFF_IN * upi
      tip_end <- X[1:nt] + SQ_TIP * upi + off + strwidth(tip_lab, cex = CEX_TIP, font = 3)
      stopifnot(all(tip_end <= XLIM[2] + 1e-9))          
      for (i in seq_len(nt)) {
        sq(X[i] + SQ_TIP * upi / 2, Y[i], best[i], SQ_TIP)
        text(X[i] + SQ_TIP * upi + off, Y[i], tip_lab[i], adj = c(0, 0.5), cex = CEX_TIP, font = 3)
      }

      # Corners: a diamond = the most probable range of a daughter just AFTER the split.
      # The script stops if a diamond has no free spot.
      DW <- SQ_CORNER * 1.3                               
      rects <- list()
      add_rect <- function(x, y, s) rects[[length(rects) + 1]] <<- c(x - s / 2 * upi, x + s / 2 * upi, y - s / 2 * vpi, y + s / 2 * vpi)
      for (v in (nt + 1):nn) add_rect(X[v], Y[v], SQ_NODE)
      for (i in seq_len(nt)) {
        add_rect(X[i] + SQ_TIP * upi / 2, Y[i], SQ_TIP)
        hh <- strheight(tip_lab[i], cex = CEX_TIP, font = 3)
        rects[[length(rects) + 1]] <- c(X[i] + SQ_TIP * upi, tip_end[i], Y[i] - hh / 2, Y[i] + hh / 2)
      }
      hsegs <- cbind(X[tr$edge[, 1]], X[tr$edge[, 2]], Y[tr$edge[, 2]])   
      vsegs <- t(sapply((nt + 1):nn, function(v) { ch <- kids[[as.character(v)]]; c(X[v], min(Y[ch]), max(Y[ch]), v) }))
      gx <- GAP_IN * upi; gy <- GAP_IN * vpi
      free <- function(b, k) {
        g <- b + c(-gx, gx, -gy, gy)
        for (r in rects) if (g[1] < r[2] && r[1] < g[2] && g[3] < r[4] && r[3] < g[4]) return(FALSE)
        hit <- hsegs[, 3] > g[3] & hsegs[, 3] < g[4] & hsegs[, 1] < g[2] & hsegs[, 2] > g[1]; hit[k] <- FALSE
        if (any(hit)) return(FALSE)
        hitv <- vsegs[, 1] > g[1] & vsegs[, 1] < g[2] & vsegs[, 3] > g[3] & vsegs[, 2] < g[4] & vsegs[, 4] != tr$edge[k, 1]
        !any(hitv)
      }
      diamond <- function(x, y, r, size_in, dot = FALSE) {
        a <- strsplit(r, "")[[1]]; a <- AREAS[AREAS %in% a]
        hx <- size_in / 2 * upi; hy <- size_in / 2 * vpi
        xs <- x - hx + (0:length(a)) * 2 * hx / length(a)
        top <- function(xx) y + hy * (1 - abs(xx - x) / hx)
        for (i in seq_along(a)) {                         
          # Set vertical stripes to be clipped to the diamond
          xx <- sort(unique(c(xs[i], xs[i + 1], if (x > xs[i] && x < xs[i + 1]) x)))
          polygon(c(xx, rev(xx)), c(top(xx), rev(2 * y - top(xx))), col = COLS[a[i]], border = NA)
        }
        polygon(c(x - hx, x, x + hx, x), c(y, y + hy, y, y - hy), border = "grey15", lwd = 0.4)
        if (dot) points(x, y, pch = 21, bg = "white", col = "grey15", cex = 0.28, lwd = 0.4)
      }
      placed <- character(0)
      for (k in which(corner_diff)) {
        p <- tr$edge[k, 1]; c <- tr$edge[k, 2]; y <- Y[c]
        hx <- DW / 2 * upi; hy <- DW / 2 * vpi
        # At the left edge of the daughter's square
        x_end <- if (c <= nt) X[c] else X[c] - SQ_NODE / 2 * upi     
        cand <- if (x_end - gx - hx >= X[p] + gx + hx) seq(X[p] + gx + hx, x_end - gx - hx, by = DW / 4 * upi) else numeric(0)
        where <- c(rep("on branch", length(cand)), "left of node line")
        cand <- c(cand, X[p] - gx - hx)
        ok <- FALSE
        for (i in seq_along(cand)) {
          b <- c(cand[i] - hx, cand[i] + hx, y - hy, y + hy)
          if (free(b, k)) { ok <- TRUE; break }
        }
        yd <- y
        if (!ok) {
          # For very short branches, do not have diamonds (especially if the daughter's own square, 
          # right next to the split, already shows this range with (almost) the same probability)
          if (cbest[k] == best[c] && abs(cpbest[k] - pbest[c]) <= 0.02 && (X[c] - X[p]) / upi <= 0.15) {
            placed <- c(placed, "shown by the daughter's square"); next
          }
          # Otherwise: set diamond just above, then just below set the daughter's branch, next to the split
          xs <- c(seq(X[p] + gx + hx, X[p] + 0.15 * upi, by = DW / 4 * upi), X[p] - gx - hx)
          for (yy in c(y + hy + gy, y - hy - gy)) {
            for (x0 in xs) {
              b <- c(x0 - hx, x0 + hx, yy - hy, yy + hy)
              if (free(b, k)) { ok <- TRUE; cand <- x0; i <- 1; yd <- yy
                                where <- if (yy > y) "above the branch" else "below the branch"; break }
            }
            if (ok) break
          }
          if (!ok) stop(sprintf("no free spot for the corner of branch %d -> %d (%s)", p, c, cbest[k]))
        }
        diamond(cand[i], yd, cbest[k], DW, dot = cpbest[k] < 0.5)
        rects[[length(rects) + 1]] <- b
        placed <- c(placed, where[i])
      }
      corner_log <<- c(n = sum(corner_diff), table(placed))

      # Pies at root and crown in the left margin, with a leader line; key (and dating note) below
      L0 <- XLIM[1] + 0.05 * upi                          
      # Centre the pie
      px <- L0 + COL_IN / 2 * upi                         
      for (pp in PIES) {
        v <- pp$v; py <- pp$py; vals <- pp$vals; rr <- c(pp$a, "other")
        R <- PIE_R * upi
        segments(px + R, py, X[v], Y[v], col = "grey40", lwd = 0.5)
        # One slice per range, anticlockwise from 12 o'clock; a range of several areas is drawn
        ## as concentric bands of its areas' colours
        yr <- R * vpi / upi
        ends <- pi / 2 + 2 * pi * cumsum(c(0, vals))
        for (i in seq_along(rr)) {
          cl <- range_cols(rr[i]); m <- length(cl)
          t <- seq(ends[i], ends[i + 1], length.out = max(3, ceiling(200 * vals[i])))
          for (k in seq_len(m)) {
            # The outer and inner radii (as fractions of R)
            ro <- 1 - (k - 1) / m; ri <- 1 - k / m          
            polygon(c(px + ro * R * cos(t), rev(px + ri * R * cos(t))),
                    c(py + ro * yr * sin(t), rev(py + ri * yr * sin(t))), col = cl[k], border = NA)
          }
        }
        for (b in ends[-length(ends)]) segments(px, py, px + R * cos(b), py + yr * sin(b), col = "white", lwd = 1.2)
        text(px, py + 1.2 * yr, pp$title, cex = CEX_PT, font = 2, adj = c(0.5, 0))
        # Key: one row per slice, with a slice of its colour
        dy <- 0.82; y <- py - 1.45 * yr
        for (i in seq_along(pp$key)) {
          wedge(L0, y, 0.06, range_cols(rr[i]))
          text(L0 + KEY_IN * upi, y, pp$key[i], adj = c(0, 0.5), cex = CEX_KEY)
          y <- y - dy
        }
        if (length(pp$note)) text(L0, y - 0.2 * dy, paste(pp$note, collapse = "\n"), cex = CEX_NOTE, adj = c(0, 1))
      }

      # Time axis and timescale
      ya <- 0; tl <- 0.5; CEX_TICK <- 0.5
      segments(0, ya, X_END, ya, lwd = 0.6)
      lab_box <- function(a) { x <- xage(a); w <- strwidth(as.character(a), cex = CEX_TICK); cbind(x - w / 2, x + w / 2) }
      # Sorted increasing in age = decreasing in x
      touches <- function(a) { b <- lab_box(sort(a)); n <- nrow(b); n > 1 && any(b[-n, 1] < b[-1, 2] + 0.03 * upi) }
      must <- EXPAND[1]:EXPAND[2]
      for (st in c(0.25, 0.5, 1)) {
        yt <- seq(YW[1], YW[2], by = -st)
        if (!touches(c(must, yt))) break
      }
      must <- c(must, yt)
      stopifnot(!touches(must))
      ticks <- must
      for (a in seq(45, 5, -5)) if (a < EXPAND[2] && a > YW[1] && !touches(c(ticks, a))) ticks <- c(ticks, a)
      ticks <- sort(ticks, decreasing = TRUE)
      stopifnot(!touches(ticks))
      segments(xage(ticks), ya, xage(ticks), ya - tl, lwd = 0.6)
      text(xage(ticks), ya - 1.25, as.character(ticks), cex = CEX_TICK)
      tick_log <<- as.character(ticks)
      text(X_END / 2, ya - 2.3, "Age (Ma)", cex = 0.55)

      ## Timescale rows at the bottom (age, epoch)
      rowh_in <- (1.4) / vpi
      out_labels <- character(0)
      row <- function(df, y0, y1, outside) {
        for (k in seq_len(nrow(df))) {
          b <- min(df$b[k], AXIS_OLD); t <- max(df$t[k], 0)
          if (b <= t) next
          rect(xage(b), y0, xage(t), y1, col = df$col[k], border = "grey30", lwd = 0.4)
          wid_in <- (xage(t) - xage(b)) / upi; xm <- (xage(b) + xage(t)) / 2; ym <- (y0 + y1) / 2
          tries <- rbind(data.frame(lab = df$name[k], cex = 0.45, srt = 0),
                         data.frame(lab = df$short[k], cex = c(0.45, 0.38, 0.32), srt = 0),
                         data.frame(lab = df$tiny[k], cex = c(0.32, 0.27, 0.23), srt = 0),
                         data.frame(lab = df$tiny[k], cex = c(0.32, 0.27, 0.23), srt = 90))
          done <- FALSE; key <- paste(outside, df$name[k]); set <- ts_choice[[key]]        
          for (i in if (is.null(set)) seq_len(nrow(tries)) else if (set > 0) set else integer(0)) {
            w <- strwidth(tries$lab[i], units = "inches", cex = tries$cex[i])
            h <- strheight(tries$lab[i], units = "inches", cex = tries$cex[i])
            along <- if (tries$srt[i] == 0) w else h; across <- if (tries$srt[i] == 0) h else w
            if (!is.null(set)) stopifnot(along <= wid_in)
            if (!is.null(set) || along <= 0.9 * wid_in && across <= 0.85 * (y1 - y0) / vpi) {
              text(xm, ym, tries$lab[i], cex = tries$cex[i], srt = tries$srt[i])
              out_labels <- c(out_labels, sprintf("%s=%s%s", df$name[k], tries$lab[i], if (tries$srt[i]) " (rotated)" else ""))
              done <- TRUE; ts_choice[[key]] <<- i; break
            }
          }
          if (!done) ts_choice[[key]] <<- 0
          if (!done && t == 0) {                         
            xl <- X_END + 0.04 * upi
            segments(xm, ym, xl, ym, lwd = 0.4, col = "grey30")
            text(xl + 0.02 * upi, ym, df$name[k], adj = c(0, 0.5), cex = 0.38)
            out_labels <- c(out_labels, sprintf("%s=outside, right", df$name[k]))
          } else if (!done) {                            # If too narrow, site the code just outside the row
            yo <- if (outside == "above") y1 + 0.45 else y0 - 0.45
            text(xm, yo, df$tiny[k], cex = 0.3)
            out_labels <- c(out_labels, sprintf("%s=%s (%s the row)", df$name[k], df$tiny[k], outside))
          }
        }
        out_labels
      }
      yA <- c(-4.6, -3.2); yE <- c(-6.0, -4.6)
      ts_log <<- c(row(AGES, yA[1], yA[2], "above"), row(EPOCHS, yE[1], yE[2], "below"))
      text(-0.05 * upi, mean(yA), "Age", adj = c(1, 0.5), cex = 0.45)
      text(-0.05 * upi, mean(yE), "Epoch", adj = c(1, 0.5), cex = 0.45)

      # Legend (put in top right)
      CEX_LEG <- 0.48
      lh <- strheight("X\nX", cex = CEX_LEG) - strheight("X", cex = CEX_LEG)   
      sx <- function(lx) lx + 0.05 * upi; tx <- function(lx) lx + 0.13 * upi
      LEG_AREA <- c(N = "North America", C = "Central America\n& Caribbean", S = "South America",
                    E = "Europe", F = "Africa", M = "Madagascar", A = "Asia", I = "India",
                    U = "Australia (incl.\nNew Guinea)", Z = "New Zealand")
      stopifnot(identical(unname(gsub("\n", " ", LEG_AREA[AREAS])), unname(AREA_NAMES[AREAS])))
      p_def <- if (multi_in_pies) "P(X) = probability that\nthe range is exactly X" else "P(X) = probability that\nthe range is X alone"
      ents <- c(lapply(AREAS, function(a) list(f = function(x, y) sq(x, y, a, 0.07), t = sprintf("%s  %s", a, LEG_AREA[[a]]))),
                list(list(f = NULL, t = ""),
                     list(f = function(x, y) sq(x, y, "", 0.09), t = "most probable range\n(stripes: several areas)"),
                     if (any(corner_diff)) list(f = function(x, y) diamond(x, y, "", 0.09),
                          t = "range just after a split,\nwhere it differs"),
                     list(f = function(x, y) points(x, y, pch = 21, bg = "white", col = "grey15", cex = 0.32, lwd = 0.4),
                          t = "probability < 0.5"),
                     list(f = function(x, y) text(x, y, "†", cex = 0.6), t = "fossil taxon"),
                     list(f = NULL, t = ""),
                     list(f = NULL, t = p_def)))
      ents <- Filter(Negate(is.null), ents)
      nl <- sapply(ents, function(e) max(1, length(strsplit(e$t, "\n")[[1]])))
      LEG_W <- 0.13 * upi + max(strwidth(c("Areas", unlist(strsplit(sapply(ents, `[[`, "t"), "\n"))), cex = CEX_LEG))
      LEG_H <- 1.2 + sum(nl * lh + 0.25)                 
      lx <- XLIM[2] - LEG_W - 0.03 * upi
      ly <- NA
      for (top in seq(nt - 0.5, LEG_H, by = -0.5)) {     
        inwin <- Y[1:nt] <= top + 0.5 & Y[1:nt] >= top - LEG_H - 0.5
        if (all(tip_end[inwin] < lx - 0.06 * upi)) { ly <- top; break }
      }
      if (is.na(ly)) stop("no free space for the legend")
      text(lx, ly, "Areas", adj = c(0, 0.5), cex = 0.5)
      yy <- ly - 1.2
      for (k in seq_along(ents)) {
        e <- ents[[k]]
        if (nzchar(e$t)) {
          if (is.null(e$f)) text(lx, yy + lh / 2, e$t, adj = c(0, 1), cex = CEX_LEG)
          else { e$f(sx(lx), yy); text(tx(lx), yy + lh / 2, e$t, adj = c(0, 1), cex = CEX_LEG) }
        }
        yy <- yy - nl[k] * lh - 0.25
      }
    }

    ## Order of first mention in the Results (the two trees of each model side by side): Fig. S4/S5 DEC+J+x, Fig. S6/S7 DIVALIKE+J+x,
    ## Fig. S8/S9 BAYAREALIKE+J (x = 0), then the models without J: Fig. S10/S11 DEC+x, Fig. S12/S13 DIVALIKE+x, Fig. S14/S15 BAYAREALIKE+x
    others <- c("DEC+J+x", "DIVALIKE+J+x", "BAYAREALIKE+J_x0", "DEC+x", "DIVALIKE+x", "BAYAREALIKE+x"); stopifnot(setequal(others, setdiff(DEFAULT_MODELS, MAIN_MODEL)))
    name <- if (mk == MAIN_MODEL) c(tree1 = "figure_3_tree1_chronogram", tree3 = "figure_S2_tree3_chronogram")[[tk]] else
            sprintf("figure_%s_%s_%s_chronogram", if (mk %in% others) paste0("S", 2 * match(mk, others) + c(tree1 = 2, tree3 = 3)[[tk]]) else "extra", tk, mk)
    base <- file.path(FIG_DIR, name)
  
    png(paste0(base, ".png"), width = 8.27, height = 11.69, units = "in", res = 300, type = if (capabilities("aqua")) "quartz" else "cairo"); draw(); dev.off()
    ts_png <- ts_log
    pdf(paste0(base, ".pdf"), width = 8.27, height = 11.69, encoding = "WinAnsi.enc", family = "Helvetica"); draw(); dev.off()
    # Check that the same timescale labels are used in both files
    stopifnot(identical(ts_png, ts_log))                
    cat("Wrote", paste0(base, ".pdf/.png"), "|", tk, mk, "| root", round(age[root], 2), "Ma", best[root],
        round(pbest[root], 3), "| crown", round(age[crown], 2), "Ma", best[crown], round(pbest[crown], 3),
        "| nodes with p < 0.5:", sum(pbest[(nt + 1):nn] < 0.5), "of", tr$Nnode,
        "| event lines:", x_free, "\n  corners differing from their node:", paste(names(corner_log), corner_log, collapse = ", "),
        "\n  ticks:", tick_log, "\n  timescale labels (PNG and PDF):", paste(ts_log, collapse = "; "), "\n")
  }

  # Event-line labels must match the distances file used by the x-free fits
  D <- read_dists(file.path("BioGeoBEARS_input", "distances_7.txt"))   
  stopifnot(D[[7]]["N", "E"] == 1, D[[6]]["N", "E"] > 8, D[[7]]["N", "A"] == 1, D[[6]]["N", "A"] > 1,D[[6]]["E", "A"] > 6, D[[5]]["E", "A"] == 1,
            D[[6]]["A", "I"] > 9, D[[5]]["A", "I"] == 1)
  for (tk in TREE_KEYS) for (mk in MODEL_KEYS) draw_tree(tk, mk)
})

## DOES THE CHOICE OF MODEL DECIDE THE INFERRED ORIGIN?
if (run("5")) local({
  DEST <- file.path(OUT_DIR, "step5_model_origins"); dir.create(DEST, showWarnings = FALSE)
  out <- do.call(rbind, lapply(names(TREES), function(tk) do.call(rbind, lapply(names(MODEL_FILES), function(mk) {
    res <- model_res(tk, mk); rng <- range_labels(res); z <- tree_info(res); P <- node_probs(res); k <- n_free(res); pr <- get_pars(res)
    do.call(rbind, lapply(c("root", "crown"), function(nd) {
      p <- P[z[[nd]], ]; o <- order(p, decreasing = TRUE)
      single <- sapply(AREAS, function(a) sum(p[rng == a])); incl <- sapply(AREAS, function(a) sum(p[grepl(a, rng, fixed = TRUE)]))
      data.frame(tree = tk, model = mk, node = nd, age_Ma = round(z$age[z[[nd]]], 2), LnL = res$total_loglikelihood, k = k, AICc = aicc(res$total_loglikelihood, k),
        best1 = rng[o[1]], p1 = p[o[1]], best2 = rng[o[2]], p2 = p[o[2]], best3 = rng[o[3]], p3 = p[o[3]],
        P_E = single[["E"]], P_F = single[["F"]], P_A = single[["A"]], P_N = single[["N"]], P_I = single[["I"]], P_multi = sum(p[nchar(rng) > 1 & rng != "_"]),
        P_EF_only = sum(p[rng %in% c("E", "F", "EF")]),              
        ## Root range lies within Europe and/or Africa
        Pincl_E = incl[["E"]], Pincl_F = incl[["F"]], Pincl_A = incl[["A"]], Pincl_N = incl[["N"]], Pincl_I = incl[["I"]],
        d = pr[["d"]], e = pr[["e"]], j = pr[["j"]], x = pr[["x"]]) })) }))))
  out$dAICc <- ave(out$AICc, out$tree, out$node, FUN = function(z) z - min(z))
  # Check that LnL and AICc equal those of Table S2
  for (tk in names(TREES)) { tab <- read.csv(file.path(OUT_DIR, sprintf("%s_model_comparison_AICc.csv", tk))); o <- out[out$tree == tk, ]; m <- match(o$model, tab$model)
    stopifnot(!anyNA(m), all(abs(o$LnL - tab$LnL[m]) < 1e-6), all(abs(o$AICc - tab$AICc[m]) < 1e-6), all(o$k == tab$n_params[m])) }
  num <- sapply(out, is.numeric); out[num] <- lapply(out[num], function(z) signif(z, 4))
  write.csv(out, file.path(DEST, "model_origins_root_crown.csv"), row.names = FALSE)
  show <- out[order(out$tree, out$node, out$dAICc), c("tree", "node", "model", "dAICc", "best1", "p1", "best2", "p2", "P_E", "P_F", "P_EF_only", "P_multi")]
  print(show, row.names = FALSE)
})

## BIOGEOGRAPHIC STOCHASTIC MAPPING of the best model on each representative tree
correct_bsm_rounding <- function() {
  old <- quote(branch_length_subsection > branch_length_full_tree); new <- quote(branch_length_subsection > branch_length_full_tree + 1e-06); n <- 0
  fix <- function(z) {
    if (is.call(z) && identical(z, new)) { n <<- n + 1; return(z) }          
    if (is.call(z) && identical(z, old)) { n <<- n + 1; return(new) }
    if (is.call(z)) for (i in seq_along(z)) if (!identical(z[[i]], quote(expr = ))) if (is.call(z[[i]])) z[[i]] <- fix(z[[i]])
    z
  }
  f <- BioGeoBEARS::stochastic_mapping_on_stratified; body(f) <- fix(body(f)); stopifnot(n == 1)
  assignInNamespace("stochastic_mapping_on_stratified", f, ns = "BioGeoBEARS")
  ee <- as.environment("package:BioGeoBEARS"); unlockBinding("stochastic_mapping_on_stratified", ee)
  assign("stochastic_mapping_on_stratified", f, envir = ee)
}
if (run("6")) for (tk in TREE_KEYS) for (chunk in as.integer(opt("chunk", 1:10))) local({
  n_maps <- as.integer(opt("maps", 110))
  dir_out <- file.path(OUT_DIR, "step6_BSM", sprintf("%s_chunk%d", tk, chunk)); done <- file.path(dir_out, "bsm_chunk.Rdata")
  if (file.exists(done)) { cat("stochastic maps already made:", done, "\n"); return(invisible(NULL)) }
  dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)
  correct_bsm_rounding()
  res <- model_res(tk, "BAYAREALIKE+J+x"); seed <- 20261218 + 1000000 * as.integer(sub("tree", "", tk)) + 10000 * chunk; t0 <- Sys.time()
  bsm <- runBSM(res, stochastic_mapping_inputs_list = get_inputs_for_stochastic_mapping(res = res), maxnum_maps_to_try = 4 * n_maps,
                nummaps_goal = n_maps, maxtries_per_branch = 40000, save_after_every_try = TRUE, savedir = paste0(normalizePath(dir_out), "/"),
                seedval = seed, wait_before_save = 0.01, master_nodenum_toPrint = 0)
  stopifnot(length(bsm$RES_clado_events_tables) == n_maps, length(bsm$RES_ana_events_tables) == n_maps)
  elapsed <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  tmp <- paste0(done, ".tmp"); save(bsm, seed, n_maps, elapsed, file = tmp); invisible(file.rename(tmp, done))
  cat("Stochastic maps:", tk, "chunk", chunk, ":", n_maps, "maps in", round(elapsed, 1), "min\n")
})

## CHECKS AND EVENT COUNTS OF THE STOCHASTIC MAPS
if (run("6b")) local({
  DIR <- file.path("BioGeoBEARS_output", "step6_BSM"); CHUNKS <- 1:10; N_USE <- 1000
  BREAKS <- c(0, 2.8, 19, 33.9, 41.03, 48.07, 56, 63.8)
  SLICES <- c("2.8-0", "19-2.8", "33.9-19", "41.03-33.9", "48.07-41.03", "56-48.07", "63.8-56")
  slice_of <- function(t) findInterval(t, BREAKS, rightmost.closed = TRUE)
  DIST <- read_dists(ORIG_DISTS); stopifnot(length(DIST) == 7)
  chars <- function(r) strsplit(r, "")[[1]]
  norm  <- function(r) paste(AREAS[AREAS %in% chars(r)], collapse = "")
  ci <- function(v) sprintf("%.1f [%.0f-%.0f]", mean(v), quantile(v, 0.025), quantile(v, 0.975))

  EV <- TOT <- RATE <- NULL;
  # Use lists because it is fast for 2 x 1,000 maps
  EVL <- TOTL <- list()                                       
  for (tk in c("tree1", "tree3")) {
    res <- model_res(tk, "BAYAREALIKE+J+x")
    x <- res$outputs@params_table["x", "est"]
    tr <- read.tree(res$inputs$trfn); nt <- Ntip(tr); nn <- nt + tr$Nnode
    h <- node.depth.edgelength(tr); age <- max(h) - h; par <- tr$edge[match(seq_len(nn), tr$edge[, 2]), 1]
    tipr <- getranges_from_LagrangePHYLIP(np(res$inputs$geogfn))@df
    tiprng <- apply(tipr[tr$tip.label, AREAS], 1, function(r) paste(AREAS[r == 1], collapse = ""))
    sl <- rcpp_areas_list_to_states_list(areas = AREAS, maxareas = res$inputs$max_range_size, include_null_range = TRUE)
    lab <- sapply(sl, function(s) if (length(s) == 1 && is.na(s)) "_" else paste(AREAS[s + 1], collapse = ""))
    res <- exact_fix(res); P <- res$ML_marginal_prob_each_state_at_branch_top_AT_node; colnames(P) <- lab
    clado <- ana <- list()
    for (k in CHUNKS) { b <- new.env(); load(file.path(DIR, sprintf("%s_chunk%d", tk, k), "bsm_chunk.Rdata"), envir = b)
      clado <- c(clado, b$bsm$RES_clado_events_tables); ana <- c(ana, b$bsm$RES_ana_events_tables) }
    n_all <- length(clado); NODE <- matrix(NA_character_, n_all, nn); n_branch <- 0; valid <- 0; bad <- NULL
    stopifnot(!anyDuplicated(sapply(seq_len(n_all), function(m) paste(c(na.omit(clado[[m]]$clado_event_txt), if (is.data.frame(ana[[m]])) ana[[m]]$abs_event_time), collapse = ";"))))
    for (m in seq_len(n_all)) {
      if (valid == N_USE) break
      fail <- 0
      cl <- clado[[m]]; cl <- cl[!is.na(cl$clado_event_txt) & cl$clado_event_txt != "", ]
      stopifnot(nrow(cl) == tr$Nnode, !anyDuplicated(cl$node), all(abs(cl$time_bp - age[cl$node]) < 1e-4))   
      pp <- strsplit(cl$clado_event_txt, "->", fixed = TRUE); from <- sapply(pp, `[`, 1); to <- strsplit(sapply(pp, `[`, 2), ",", fixed = TRUE)
      start <- character(nn)
      for (i in seq_len(nrow(cl))) { NODE[m, cl$node[i]] <- norm(from[i])
        ## Daughters in full-tree numbering, left then right 
        kid <- tr$edge[tr$edge[, 1] == cl$node[i], 2]; stopifnot(length(kid) == 2)
        start[kid[1]] <- norm(to[[i]][1]); start[kid[2]] <- norm(to[[i]][2]) }
      NODE[m, 1:nt] <- tiprng
      a <- ana[[m]]; a <- if (is.data.frame(a) && nrow(a)) a[!is.na(a$event_type) & a$event_type %in% c("d", "e", "a"), ] else NULL
      for (v in setdiff(seq_len(nn), nt + 1)) {                                                              
        cur <- start[v]; s <- if (is.null(a)) NULL else a[a$node == v, ]
        if (!is.null(s) && nrow(s)) { s <- s[order(-s$abs_event_time), ]
          for (i in seq_len(nrow(s))) { stopifnot(norm(s$current_rangetxt[i]) == cur, s$abs_event_time[i] <= age[par[v]] + 1e-4, s$abs_event_time[i] >= age[v] - 1e-4)
            cur <- norm(s$new_rangetxt[i]) } }
        if (cur != NODE[m, v]) { fail <- fail + 1; bad <- rbind(bad, data.frame(map = m, branch_to = if (v <= nt) tr$tip.label[v] else v, replay = cur, should_be = NODE[m, v])) } else n_branch <- n_branch + 1 }
      if (fail > 0) { NODE[m, ] <- NA; next }
      valid <- valid + 1
      j <- which(cl$clado_event_type == "founder (j)")
      d <- if (is.null(a)) integer(0) else which(a$event_type == "d")
      EVL[[length(EVL) + 1]] <- rbind(data.frame(tree = tk, map = valid, type = "jump", node = cl$node[j], time = cl$time_bp[j], from = sapply(from[j], norm), to = cl$clado_dispersal_to[j], row.names = NULL),
                  if (length(d)) data.frame(tree = tk, map = valid, type = "expansion", node = a$node[d], time = a$abs_event_time[d], from = sapply(a$current_rangetxt[d], norm), to = a$dispersal_to[d], row.names = NULL))
      TOTL[[length(TOTL) + 1]] <- data.frame(tree = tk, map = valid, jumps = length(j), expansions = length(d), extinctions = if (is.null(a)) 0 else sum(a$event_type == "e"))
    }
    stopifnot(valid == N_USE); nm <- valid; tried <- sum(!is.na(NODE[, nt + 1])) + length(unique(bad$map)); NODE <- NODE[!is.na(NODE[, nt + 1]), ]
    cat("\n==", tk, ":", nm, "valid maps used |", length(unique(bad$map)), "of", tried, "maps rejected by the replay check\n"); if (!is.null(bad)) print(bad, row.names = FALSE)
    obs <- sapply(lab, function(r) colMeans(NODE[, (nt + 1):nn] == r)); dif <- obs - P[(nt + 1):nn, ]          
    cat("[C3] |share of maps - marginal P|: largest", round(max(abs(dif)), 3), "| mean over each node's best range", round(mean(abs(dif)[cbind(1:tr$Nnode, apply(P[(nt + 1):nn, ], 1, which.max))]), 3), "\n")
    stopifnot(max(abs(dif)) < 0.08)
    crown <- getMRCA(tr, tr$tip.label[abs(age[1:nt]) < 1e-6])
    for (z in c(root = nt + 1, crown = crown)) { tb <- sort(table(NODE[, z]), decreasing = TRUE); tb <- tb[seq_len(min(4, length(tb)))]
      cat("  node", z, round(age[z], 2), "Ma | maps:", paste(names(tb), round(tb / nm, 2), collapse = ", "), "| model:", paste(names(tb), round(P[z, names(tb)], 2), collapse = ", "), "\n") }
    top <- age[tr$edge[, 1]]; bot <- age[tr$edge[, 2]]
    RATE <- rbind(RATE, data.frame(tree = tk, slice = 1:7, lineage_Myr = sapply(1:7, function(s) sum(pmax(0, pmin(top, c(BREAKS[-1])[s]) - pmax(bot, BREAKS[s]))))))
    assign(paste0("x_", tk), x)
  }
  EV <- do.call(rbind, EVL); TOT <- do.call(rbind, TOTL)
  stopifnot(all(EV$to %in% AREAS), all(nchar(EV$from) >= 1))
  EV$slice <- slice_of(EV$time)
  # Share each event among its possible sources and weight distance^x
  f <- strsplit(EV$from, ""); k <- rep(seq_len(nrow(EV)), lengths(f)); f <- unlist(f); to <- EV$to[k]; sl_k <- EV$slice[k]; w <- numeric(length(k))
  for (q in seq_along(DIST)) { i <- sl_k == q; w[i] <- DIST[[q]][cbind(match(f[i], AREAS), match(to[i], AREAS))] }
  w <- w^c(tree1 = x_tree1, tree3 = x_tree3)[EV$tree[k]]; w <- w / as.vector(rowsum(w, k))[k]
  W <- data.frame(EV[k, c("tree", "map", "type", "time", "slice", "to")], source = f, w = w, row.names = NULL)
  stopifnot(abs(sum(W$w) - nrow(EV)) < 1e-6)
  cat("\nEvents with a single-area source:", round(100 * mean(nchar(EV$from) == 1)), "%\n")
  write.csv(EV, file.path(DIR, "BSM_events_all_maps.csv"), row.names = FALSE)
  write.csv(W, file.path(DIR, "BSM_events_by_source.csv"), row.names = FALSE)   

  totals <- do.call(rbind, lapply(split(TOT, TOT$tree), function(z) data.frame(tree = z$tree[1], maps = nrow(z), jumps = ci(z$jumps), 
                                                                               expansions = ci(z$expansions), dispersals = ci(z$jumps + z$expansions), extinctions = ci(z$extinctions))))
  cat("\nEvents per map, mean [95% of maps]\n"); print(totals, row.names = FALSE); write.csv(totals, file.path(DIR, "BSM_event_totals.csv"), row.names = FALSE)

  NM <- table(TOT$tree)
  per_map <- function(z, tk) { v <- tapply(z$w, factor(z$map, levels = seq_len(NM[[tk]])), sum); v[is.na(v)] <- 0; v }
  W$route <- paste0(W$source, ">", W$to)
  routes <- do.call(rbind, lapply(split(W, list(W$tree, W$route), drop = TRUE), function(z) { v <- per_map(z, z$tree[1])
    data.frame(tree = z$tree[1], route = z$route[1], mean = mean(v), lo = quantile(v, 0.025), hi = quantile(v, 0.975), median_time = median(rep(z$time, 1)[z$w > 0]), row.names = NULL) }))
  write.csv(routes[order(routes$tree, -routes$mean), ], file.path(DIR, "BSM_routes.csv"), row.names = FALSE)
  r1 <- routes[routes$tree == "tree1", ]; r3 <- routes[routes$tree == "tree3", ]; mm <- merge(r1, r3, by = "route", all = TRUE, suffixes = c("_T1", "_T3")); mm[is.na(mm)] <- 0
  mm <- mm[order(-(mm$mean_T1 + mm$mean_T3)), c("route", "mean_T1", "lo_T1", "hi_T1", "median_time_T1", "mean_T3", "lo_T3", "hi_T3", "median_time_T3")]
  cat("\nDispersals per map by route (top 16)\n"); pr <- head(mm, 16); pr[-1] <- round(pr[-1], 1); print(pr, row.names = FALSE)

  by_slice <- do.call(rbind, lapply(c("tree1", "tree3"), function(tk) do.call(rbind, lapply(1:7, function(s) { v <- per_map(W[W$tree == tk & W$slice == s, ], tk)
    lm <- RATE$lineage_Myr[RATE$tree == tk & RATE$slice == s]; data.frame(tree = tk, slice = SLICES[s], mean = round(mean(v), 1), lo = quantile(v, 0.025), hi = quantile(v, 0.975), 
                                                                          lineage_Myr = round(lm, 1), per_lineage_Myr = round(mean(v) / lm, 3), row.names = NULL) }))))
  cat("\nDispersals per map by time slice\n"); print(by_slice, row.names = FALSE); write.csv(by_slice, file.path(DIR, "BSM_by_slice.csv"), row.names = FALSE)

  rs <- aggregate(w ~ tree + slice + route, W, sum); rs$mean <- rs$w / as.numeric(NM[rs$tree]); rs$slice <- SLICES[rs$slice]; rs$w <- NULL
  write.csv(rs, file.path(DIR, "BSM_routes_by_slice.csv"), row.names = FALSE)
  cat("\nMain routes in the three oldest slices (mean per map >= 0.5 in either tree)\n")
  q <- reshape(rs[rs$slice %in% SLICES[5:7], ], idvar = c("slice", "route"), timevar = "tree", direction = "wide"); q[is.na(q)] <- 0
  q <- q[pmax(q$mean.tree1, q$mean.tree3) >= 0.5, ]; q <- q[order(match(q$slice, rev(SLICES)), -(q$mean.tree1 + q$mean.tree3)), ]; q[3:4] <- round(q[3:4], 1); print(q, row.names = FALSE)

  fa <- do.call(rbind, lapply(split(EV, list(EV$tree, EV$to), drop = TRUE), function(z) { f <- tapply(z$time, z$map, max)
    data.frame(tree = z$tree[1], area = z$to[1], maps_with_arrival = length(f), first_arrival_median = round(median(f), 1), lo = round(quantile(f, 0.025), 1), hi = round(quantile(f, 0.975), 1), row.names = NULL) }))
  cat("\nFirst arrival in each area (Ma)\n"); fa <- fa[order(fa$tree, -fa$first_arrival_median), ]; print(fa, row.names = FALSE); write.csv(fa, file.path(DIR, "BSM_first_arrivals.csv"), row.names = FALSE)
})

## DISPERSAL CHRONOLOGY (for Figure 4 (Tree 1) and Figure S16 (Tree 3))
if (run("6c")) local({
  DIR <- file.path("BioGeoBEARS_output", "step6_BSM"); 
  W <- read.csv(file.path(DIR, "BSM_events_by_source.csv")); N <- 1000; BW <- 2; EDGE <- seq(58, 0, -BW); MIN <- 1
  NAMES <- c(N = "North America", C = "Central America", S = "South America", E = "Europe", F = "Africa", M = "Madagascar", A = "Asia", I = "India", U = "Australia", Z = "New Zealand")
  TREES_HERE <- names(TREE_NAMES)
  stopifnot(all(W$time < 58), all(W$time > 0), all(table(unique(W[c("tree", "map")])$tree) == N))
  W$bin <- ceiling(W$time / BW); W$route <- paste0(W$source, W$to); NB <- 58 / BW
  mean_of <- function(z) sum(z$w) / N
  tot <- tapply(W$w, list(W$route, W$tree), sum) / N; tot[is.na(tot)] <- 0
  keep <- rownames(tot)[apply(tot, 1, max) >= MIN]; src <- substr(keep, 1, 1); st <- tapply(rowSums(tot[keep, ]), src, sum)
  keep <- keep[order(-st[src], -rowSums(tot[keep, ]))]; nr <- length(keep)
  RAMP <- colorRampPalette(c("#FFFFFF", "#cde2fb", "#86b6ef", "#3987e5", "#1c5cab", "#0d366b"))(101); INK <- "#0b0b0b"; INK2 <- "#52514e"; GRID <- "#e1e0d9"; EV <- "#CC3311"
  cell <- function(tk) sapply(seq_len(NB), function(b) sapply(keep, function(r) mean_of(W[W$tree == tk & W$bin == b & W$route == r, ])))
  Z <- list(tree1 = cell("tree1"), tree3 = cell("tree3")); ZMAX <- ceiling(max(unlist(Z)) * 2) / 2
  for (tk in TREES_HERE) {
    z <- W[W$tree == tk, ]
    by <- tapply(z$w, list(factor(z$map, levels = 1:N), factor(z$bin, levels = 1:NB)), sum); by[is.na(by)] <- 0
    mu <- colMeans(by); lo <- apply(by, 2, quantile, 0.025); hi <- apply(by, 2, quantile, 0.975); stopifnot(abs(sum(mu) - sum(z$w) / N) < 1e-9)
    lab <- sapply(keep, function(r) { v <- tapply(z$w[z$route == r], factor(z$map[z$route == r], levels = 1:N), sum); v[is.na(v)] <- 0; sprintf("%.1f [%.1f\u2013%.1f]", mean(v), quantile(v, 0.025), quantile(v, 0.975)) })
    draw <- function() {
      layout(matrix(1:2), heights = c(1, 1.9)); X <- function(t) 58 - t; L <- 10.6; R <- 6.2
      par(mar = c(0.6, L, 1.6, R), family = "Helvetica", las = 1, tcl = -0.25, mgp = c(2.2, 0.5, 0), col.axis = INK2, fg = INK2)
      top <- ceiling(max(hi) / 2) * 2
      plot(NA, xlim = c(0, 58), ylim = c(0, top * 1.22), xaxs = "i", yaxs = "i", axes = FALSE, xlab = "", ylab = "")
      tk2 <- pretty(c(0, top), 4); tk2 <- tk2[tk2 <= top]; segments(0, tk2, 58, tk2, col = GRID, lwd = 0.6); axis(2, at = tk2, cex.axis = 0.75, lwd = 0, lwd.ticks = 0.6)
      mtext("Dispersals per\nhistory (2-Myr bins)", side = 2, line = 2.2, las = 0, cex = 0.68, col = INK)
      c0 <- X((1:NB) * BW); rect(c0 + 0.12, 0, c0 + BW - 0.12, mu, col = "#3987e5", border = NA); ok <- hi > 0; segments((c0 + BW / 2)[ok], lo[ok], (c0 + BW / 2)[ok], hi[ok], col = INK, lwd = 0.8)
      segments(0, 0, 58, 0, lwd = 0.6); segments(X(c(56, 48.07)), 0, X(c(56, 48.07)), top * c(1.17, 1.05), col = EV, lty = 2, lwd = 0.8)
      text(X(56) + 0.5, top * 1.15, "56 Ma: North America loses contact with Europe and Asia", adj = c(0, 0.5), cex = 0.58, col = EV); 
      text(X(48.07) + 0.5, top * 1.03, "48.07 Ma: Europe\u2013Asia and India\u2013Asia come into contact", adj = c(0, 0.5), cex = 0.58, col = EV)
      mtext("A", side = 3, line = 0.2, at = -0.22 * 58, adj = 0, font = 2, cex = 0.78, col = INK)
      par(mar = c(5.6, L, 1.7, R)); plot(NA, xlim = c(0, 58), ylim = c(nr + 0.5, 0.5), xaxs = "i", yaxs = "i", axes = FALSE, xlab = "", ylab = "")
      m <- Z[[tk]]; for (i in seq_len(nr)) for (b in seq_len(NB)) if (m[i, b] > 0.005) rect(c0[b], i - 0.5, c0[b] + BW, i + 0.5, col = RAMP[1 + round(100 * m[i, b] / ZMAX)], border = NA)
      segments(0, 0.5 + 0:nr, 58, 0.5 + 0:nr, col = GRID, lwd = 0.5); br <- which(diff(as.integer(factor(substr(keep, 1, 1)))) != 0); segments(-18, br + 0.5, 58, br + 0.5, col = "#898781", lwd = 0.7, xpd = NA)
      segments(X(c(56, 48.07)), 0.5, X(c(56, 48.07)), nr + 0.5, col = EV, lty = 2, lwd = 0.8); rect(0, 0.5, 58, nr + 0.5, border = INK2, lwd = 0.6)
      text(-0.8, 1:nr, sprintf("%s to %s", NAMES[substr(keep, 1, 1)], NAMES[substr(keep, 2, 2)]), adj = c(1, 0.5), cex = 0.66, xpd = NA, col = INK); text(58.8, 1:nr, lab, adj = c(0, 0.5), cex = 0.66, xpd = NA, col = INK)
      text(58.8, 0.1, "Total [95%]", adj = c(0, 0), cex = 0.6, xpd = NA, col = INK2)
      at <- seq(55, 0, -5); axis(1, at = X(at), labels = at, cex.axis = 0.75, lwd = 0, lwd.ticks = 0.6, line = 0); mtext("Age (Ma)", side = 1, line = 1.6, cex = 0.72, col = INK)
      mtext("B", side = 3, line = 0.5, at = -0.22 * 58, adj = 0, font = 2, cex = 0.78, col = INK)
      yk <- nr * 1.27; xs <- seq(20, 38, length.out = 101); rect(xs[-101], yk, xs[-1], yk + nr * 0.035, col = RAMP[-101], border = NA, xpd = NA); rect(20, yk, 38, yk + nr * 0.035, border = INK2, lwd = 0.5, xpd = NA)
      kt <- seq(0, ZMAX, by = 1); text(20 + 18 * kt / ZMAX, yk + nr * 0.075, sprintf("%g", kt), cex = 0.58, xpd = NA, col = INK2); text(19.4, yk + nr * 0.0175, "Mean dispersals per history and bin", adj = c(1, 0.5), cex = 0.6, xpd = NA, col = INK2)
    }
    f <- file.path(FIG_DIR, c(tree1 = "figure_4_tree1_dispersal", tree3 = "figure_S16_tree3_dispersal")[[tk]])
    pdf(paste0(f, ".pdf"), width = 7.5, height = 7, encoding = "WinAnsi.enc", family = "Helvetica"); draw(); dev.off()
    png(paste0(f, ".png"), width = 7.5, height = 7, units = "in", res = 300, type = if (capabilities("aqua")) "quartz" else "cairo"); draw(); dev.off()
    cat("Wrote", f, "| dispersals per history", round(sum(mu), 1), "| shown by route in B:", round(sum(tot[keep, tk]), 1), "\n")
  }
  cat("Routes:", keep, "| colour scale max", ZMAX, "\n")
})

cat("\nFinished. Parts run:", paste(PARTS, collapse = ", "), "\n")