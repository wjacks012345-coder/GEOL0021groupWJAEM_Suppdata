## GEOL0021 Biodiversity and Macroevolutionary Patterns - Group Project

## Cal3 dating of Jones et al. (2024) MPT tree 1 (P1a+P2a) and tree 3 (P1c+P2a):
## a main run (1000 dated trees per tree) plus rate-sensitivity runs (100 dated trees each).

## METHOD NOTES (tags are referred to in the code below)
#  [R1] Rates. make_durationFreqDisc() is fitted to the 8 roughly equal fossil bins (61 fossils).
#       The free fit puts extinction q at its lower bound (0.001 per bin): our fossils cannot
#       estimate extinction. Extinction is therefore FIXED at the fossilized-birth-death value for
#       bats of Morales et al. (2026, Suppl. Table 17.4: 0.27 per lineage per Myr, 95% CI
#       0.1033-0.4609), and only the sampling probability R is estimated from our fossils, given that
#       extinction, with a profile-likelihood 95% CI. Conversions as in Prof. Upchurch's code:
#       extRate = q / mean bin length; sampRate = sProb2sRate(R, mean bin length).
#       Branching rate = extinction rate (the course assumption), except in run br_morales.
#  [R2] Settings: main, ext_low / ext_high (Morales CI ends, R re-estimated for each), samp_low /
#       samp_high (CI ends of R), br_morales (Morales speciation rate 0.314 as the branching rate),
#       ext_eiting (fossil-based extinction of Eiting & Gunnell 2009, J. Mammal. Evol. 16:151-173,
#       Table 1: q = 0.37 per bin for all fossil bat GENERA, Foote & Raup 1996 method; divided by
#       the mean length of their 11 bins (Appendix 1 boundaries) = 0.073 per Myr. A genus-level
#       rate is a lower bound for the species-level rate; R is re-estimated for it).
#  [R3] Dating uses each taxon's OWN age window (from workbook column Q): in every dated tree a
#       taxon's FAD is drawn uniformly within the window of its oldest horizon and its LAD within
#       the window of its youngest horizon. bin_cal3TimePaleoPhy accepts overlapping, uneven
#       intervals (?bin_cal3TimePaleoPhy). Fossils with a published point age have a zero-width
#       window and so keep that age.
#  [R4] A `sites` matrix gives each single-horizon taxon ONE date per tree (FAD = LAD). Without it,
#       FAD and LAD are drawn separately, which invents a range (about 1/3 of the window on
#       average) and pulls the FAD towards the older end of the window.
#  [R5] anc.wt = 0 in every run: no fossil is ever placed as a direct ancestor (Prof. Upchurch:
#       ancestry cannot be shown positively from fossils). The script stops if one appears.
#  [R6] root.max = 200 Myr (the paleotree default), written out explicitly.
#  [R7] Key node ages are summarised (mean, SD, median, 2.5% and 97.5% quantiles), as in the
#       node-age step of Prof. Upchurch's cal3_dating_code_MULTIPLE_TREES.txt.
#  [R8] Minimum-age check with strap (Prof. Upchurch's suggestion). DatePhylo(method = "basic",
#       rlen = 0) dates each node at the oldest FAD among its descendants (no smoothing):
#       (a) HARD: from each taxon's YOUNGEST possible FAD (bottom of its FAD window). No Cal3 node
#           can be younger than this, so a younger node means an error and the script stops.
#       (b) MIDPOINT: from the sGLA midpoint FADs. Cal3 nodes can be younger than these when a FAD
#           is drawn from the younger half of its window; the share of dated trees in which each
#           node is younger is saved, to spot problem nodes.

## DIFFERENCES FROM PROF. UPCHURCH'S cal3_dating_code_MULTIPLE_TREES.txt
#  - Rates come from the 8 fossil bins only, not the full timeList: the full list has unequal
#    Quaternary bins and no bins between 27.3 and 2.58 Ma, which would break
#    make_durationFreqDisc's assumption of consecutive, roughly equal intervals.
#  - Extinction is taken from the literature [R1]; his guide allows a literature rate when the
#    data cannot give a usable one (it mentions this for an infinite sampling rate).
#  - Dating uses per-taxon windows and a sites matrix [R3, R4]; his code dates from stage bins.
#  - anc.wt: his code does not set it, so it runs with the paleotree default anc.wt = 1
#    (ancestors allowed). Here anc.wt = 0 [R5].
#  - New strap minimum-age check [R8] and sensitivity runs [R2].

# Load in packages
if (!requireNamespace("paleotree", quietly = TRUE)) install.packages("paleotree")
library(paleotree)
if (!requireNamespace("geiger", quietly = TRUE)) install.packages("geiger")
library(geiger)
if (!requireNamespace("strap", quietly = TRUE)) install.packages("strap")
library(strap)

# Create an output folder to write .csv files into
out_dir <- "Cal3_output"
dir.create(out_dir, showWarnings = FALSE)

# Load in datasets
all_trees <- read.tree("Jones2024_4MPTs_81taxa.tre")
trees <- list(tree1_P1a_P2a = all_trees[[1]],
              tree3_P1c_P2a = all_trees[[3]])
win      <- read.csv("Cal3_age_windows.csv",     row.names = 1)   # 81 taxa: FAD/LAD windows [R3]
ages     <- read.csv("sGLA_ages.csv",            row.names = 1, fileEncoding = "UTF-8-BOM")
rate_int <- read.csv("Cal3_rates_int_times.csv", row.names = 1)   # 8 fossil bins (rates only)
rate_tax <- read.csv("Cal3_rates_tax_times.csv", row.names = 1)   # 61 fossils    (rates only)

# Check for: names match, expected numbers of taxa, windows agree with the sGLA midpoints
for (k in names(trees)) { cat(k, ": "); print(name.check(trees[[k]], win)) }       # "OK" twice
stopifnot(nrow(win) == 81, nrow(rate_tax) == 61, all(rownames(rate_tax) %in% rownames(win)),
          setequal(rownames(win), rownames(ages)), is.logical(win$single_horizon),
          all(win$FAD_max >= win$FAD_min), all(win$LAD_max >= win$LAD_min),
          all(abs((win$FAD_max + win$FAD_min) / 2 - ages[rownames(win), "FAD"]) < 1e-9),
          all(abs((win$LAD_max + win$LAD_min) / 2 - ages[rownames(win), "LAD"]) < 1e-9),
          all(win$FAD_max[win$single_horizon] == win$LAD_max[win$single_horizon]),
          all(win$FAD_min[win$single_horizon] == win$LAD_min[win$single_horizon]))
print(table(bins_spanned = rate_tax$last_int - rate_tax$first_int + 1))       
## bins_spanned: 55 / 4 / 2

# [R3] dating intervals = the distinct age windows, oldest first, so that every taxon's FAD
# window is listed before (or is the same as) its LAD window, as bin_cal3TimePaleoPhy requires
wins <- unique(rbind(setNames(win[, c("FAD_max", "FAD_min")], c("start_time", "end_time")),
                     setNames(win[, c("LAD_max", "LAD_min")], c("start_time", "end_time"))))
wins <- wins[order(-wins$start_time, -wins$end_time), ]
rownames(wins) <- paste0("window", seq_len(nrow(wins)))
wkey <- function(a, b) paste(a, b)
date_tax <- data.frame(first_int = match(wkey(win$FAD_max, win$FAD_min), wkey(wins$start_time, wins$end_time)),
                       last_int  = match(wkey(win$LAD_max, win$LAD_min), wkey(wins$start_time, wins$end_time)),
                       row.names = rownames(win))
stopifnot(!anyNA(date_tax), all(date_tax$first_int <= date_tax$last_int),
          any(wins$start_time == 0 & wins$end_time == 0))                 # the 0-0 (Recent) window
timeList <- list(as.matrix(wins), as.matrix(date_tax))

# [R4] sites: rows follow the rows of timeList[[2]]; a single-horizon taxon has the same site
# for its FAD and LAD (one date per tree); other taxa get separate FAD and LAD sites
n_tax <- nrow(date_tax)
sites <- cbind(seq_len(n_tax), ifelse(win$single_horizon, seq_len(n_tax), n_tax + seq_len(n_tax)))
cat("dating windows:", nrow(wins), "| single-horizon taxa (one date per tree):",
    sum(win$single_horizon), "\n")
## Dating windows: 31 | Single-horizon taxa (one date per tree): 57

# Rates  [R1]
int_len <- mean(rate_int$start_time - rate_int$end_time)   # mean fossil-bin length = 3.5875 Myr
lik <- make_durationFreqDisc(list(rate_int, rate_tax))     # negative log-likelihood of c(q, R)

## (a) free fit, as in Prof. Upchurch's code (for reference: q goes to its lower bound 0.001)
free <- optim(parInit(lik), lik, lower = parLower(lik), upper = parUpper(lik),
              method = "L-BFGS-B", control = list(maxit = 1000000))
cat("Free fit: q =", signif(free$par[1], 4), "per bin, R =", signif(free$par[2], 4),
    "per bin, -lnL =", round(free$value, 3), "\n")
## Free fit: q = 0.001 per bin, R = 0.1452 per bin, -lnL = 23.488 

# (b) sampling estimated with extinction fixed (likelihood-ratio cut-off for a 95% CI on one
#     parameter: chi-square(1 df) 95% point / 2 = 3.841 / 2 = 1.92 log-likelihood units)
crit <- qchisq(0.95, df = 1) / 2
fit_R <- function(extRate) {
  q    <- extRate * int_len                       # per lineage per Myr -> per bin
  f    <- function(R) lik(c(q, R))
  opt  <- optimize(f, c(1e-6, 1))
  grid <- seq(1e-4, 1, by = 1e-4)
  ok   <- grid[sapply(grid, f) <= opt$objective + crit]
  c(extRate = extRate, q_perBin = q,
    R = opt$minimum, R_lo = min(ok), R_hi = max(ok),
    sampRate    = sProb2sRate(opt$minimum, int.length = int_len),
    sampRate_lo = sProb2sRate(min(ok),     int.length = int_len),
    sampRate_hi = sProb2sRate(max(ok),     int.length = int_len),
    deltaLnL_vs_free = opt$objective - free$value)
}
morales <- c(ext_lo = 0.1033, ext = 0.270, ext_hi = 0.4609, spec = 0.314)  # per lineage per Myr
# Eiting & Gunnell (2009): their bin boundaries (Ma, Appendix 1 table header) and per-bin q (Table 1)
eg_bounds  <- c(55.8, 48.6, 40.4, 37.2, 33.9, 28.4, 23.0, 20.4, 16.0, 11.6, 5.3, 0.012)
ext_eiting <- 0.37 / mean(-diff(eg_bounds))                    # = 0.0730 per genus per Myr
rate_fits <- t(sapply(c(morales[c("ext_lo", "ext", "ext_hi")], eiting = ext_eiting), fit_R))
print(signif(rate_fits, 4))
## Note the deltaLnL_vs_free values: ext_lo = 0.06156, ext = 0.25260, ext_hi = 0.66860, eiting = 0.03983
write.csv(rate_fits, file.path(out_dir, "rate_fits_fixed_extinction.csv"))

# Settings  [R2]
m <- rate_fits["ext", ]
settings <- rbind(
  main        = c(extRate = morales[["ext"]],    brRate = morales[["ext"]],    sampRate = m[["sampRate"]]),
  ext_low     = c(morales[["ext_lo"]], morales[["ext_lo"]], rate_fits["ext_lo", "sampRate"]),
  ext_high    = c(morales[["ext_hi"]], morales[["ext_hi"]], rate_fits["ext_hi", "sampRate"]),
  samp_low    = c(morales[["ext"]],    morales[["ext"]],    m[["sampRate_lo"]]),
  samp_high   = c(morales[["ext"]],    morales[["ext"]],    m[["sampRate_hi"]]),
  br_morales  = c(morales[["ext"]],    morales[["spec"]],   m[["sampRate"]]),
  ext_eiting  = c(ext_eiting,          ext_eiting,          rate_fits["eiting", "sampRate"]))
colnames(settings) <- c("extRate", "brRate", "sampRate")
ntrees_per_setting <- c(main = 1000, ext_low = 100, ext_high = 100,
                        samp_low = 100, samp_high = 100, br_morales = 100, ext_eiting = 100)
stopifnot(identical(names(ntrees_per_setting), rownames(settings)))
print(cbind(settings, ntrees = ntrees_per_setting))
write.csv(cbind(settings, ntrees = ntrees_per_setting), file.path(out_dir, "cal3_settings.csv"))

## Key Nodes  [R7]
# Each node = most recent common ancestor (MRCA) of the listed tips (NULL = root).
# The P1 node is the same clade in trees 1 and 3; Australonycteris + Khoufechia differs:
# in tree 3 it is their own two-taxon clade, in tree 1 it equals the P1 node.
living <- rownames(win)[win$LAD_max == 0]                                # the 20 living species
stopifnot(length(living) == 20)
key_nodes <- list(
  root                        = NULL,
  MRCA_20_living_species      = living,
  Myotis_Noctilio             = c("Myotis_lucifugus", "Noctilio_leporinus"),
  Rhinolophus_Megaderma       = c("Rhinolophus_ferrumequinum", "Megaderma_lyra"),
  P1_node                     = c("Australonycteris_clarkae", "Archaeonycteris_praecursor"),
  Australonycteris_Khoufechia = c("Australonycteris_clarkae", "Khoufechia_gunnelli"))

node_age <- function(phy, tips) {
  nd <- if (is.null(tips)) Ntip(phy) + 1 else getMRCA(phy, tips)
  phy$root.time - node.depth.edgelength(phy)[nd]          # age in Ma
}
summarise_ages <- function(x) c(mean = mean(x), sd = sd(x), median = median(x),
                                q2.5 = unname(quantile(x, 0.025)), q97.5 = unname(quantile(x, 0.975)))

# Strap minimum-age trees [R8]
# clade_ages(): age (Ma) of every internal node, named by its sorted tip set, so that nodes can be
# matched between trees whatever their internal node numbers
clade_ages <- function(phy) {
  keys <- sapply(prop.part(phy), function(x) paste(sort(phy$tip.label[x]), collapse = "|"))
  setNames(phy$root.time - node.depth.edgelength(phy)[Ntip(phy) + seq_len(Nnode(phy))], keys)
}
fad_hard <- data.frame(FAD = win$FAD_min, LAD = win$LAD_min, row.names = rownames(win))
fad_mid  <- data.frame(FAD = ages[rownames(win), "FAD"], LAD = ages[rownames(win), "LAD"],
                       row.names = rownames(win))
strap_min <- lapply(trees, function(tr) list(
  hard = clade_ages(DatePhylo(tr, fad_hard, rlen = 0, method = "basic", add.terminal = FALSE)),
  mid  = clade_ages(DatePhylo(tr, fad_mid,  rlen = 0, method = "basic", add.terminal = FALSE))))
strap_check <- list()
tol <- 1e-6                                                # numerical tolerance (Myr)

# Dating
results <- list()
for (k in names(trees)) {
  for (s in rownames(settings)) {
    set.seed(20261202)                                     # same seed for every run (reproducible)
    dated <- bin_cal3TimePaleoPhy(tree = trees[[k]], timeList = timeList,
                                  brRate   = settings[s, "brRate"],
                                  extRate  = settings[s, "extRate"],
                                  sampRate = settings[s, "sampRate"],
                                  ntrees = ntrees_per_setting[[s]],
                                  anc.wt = 0, sites = sites,                 # [R5]
                                  root.max = 200, plot = FALSE)              # [R6]
    stopifnot(all(sapply(dated, Ntip) == 81))              # no taxa dropped
    ## [R5] anc.wt = 0: no taxon may be an ancestor (budding or anagenesis) in any dated tree
    stopifnot(all(sapply(dated, function(phy) length(c(phy$budd.tips, phy$anag.tips)) == 0)))
    ## [R8] compare every node with the strap minimum-age trees
    cal3_nodes <- sapply(dated, function(phy) clade_ages(phy)[names(strap_min[[k]]$hard)])
    stopifnot(!anyNA(cal3_nodes))                          # same clades in every dated tree
    n_bad <- rowSums(cal3_nodes < strap_min[[k]]$hard - tol)
    if (any(n_bad > 0)) stop(k, " ", s, ": Cal3 node(s) younger than the hard strap minimum")
    strap_check[[paste(k, s)]] <- data.frame(
      tree = k, setting = s, clade = names(strap_min[[k]]$hard),
      n_tips = lengths(strsplit(names(strap_min[[k]]$hard), "|", fixed = TRUE)),
      strap_hard_min = strap_min[[k]]$hard,
      strap_midpoint = strap_min[[k]]$mid[names(strap_min[[k]]$hard)],
      cal3_mean = rowMeans(cal3_nodes),
      share_younger_than_midpoint_strap = rowMeans(cal3_nodes < strap_min[[k]]$mid[rownames(cal3_nodes)] - tol),
      row.names = NULL)
    write.tree(dated, file.path(out_dir, paste0(k, "_", s, ".tre")))         # Newick (no root.time)
    saveRDS(dated, file.path(out_dir, paste0(k, "_", s, ".rds")))            # keeps $root.time
    key_ages <- sapply(dated, function(phy) sapply(key_nodes, function(tips) node_age(phy, tips)))
    write.csv(t(key_ages), file.path(out_dir, paste0(k, "_", s, "_key_node_ages.csv")), row.names = FALSE)
    for (nd in rownames(key_ages)) {
      results[[length(results) + 1]] <- data.frame(tree = k, setting = s, node = nd,
                                                   t(summarise_ages(key_ages[nd, ])))
    }
    cat(k, s, "done\n")
  }
}
strap_table <- do.call(rbind, strap_check)
write.csv(strap_table, file.path(out_dir, "strap_minimum_age_check.csv"), row.names = FALSE)
## Nodes that are younger than the midpoint strap node in more than half of the dated trees
print(subset(strap_table, share_younger_than_midpoint_strap > 0.5,
             c(tree, setting, n_tips, strap_midpoint, cal3_mean, share_younger_than_midpoint_strap)))
## Tree1_P1a_P2a, ext_high.8: cal3_mean = 48.7106, share_younger_than_midpoint_strap = 0.54
## Tree1_P1a_P2a, samp_high.8: cal3_mean = 48.8126, share_younger_than_midpoint_strap = 0.53
## Tree3_P1c_P2a, ext_high.8: cal3_mean = 48.8046, share_younger_than_midpoint_strap = 0.53
## Tree3_P1c_P2a, samp_high.8: cal3_mean = 48.8946, share_younger_than_midpoint_strap = 0.51

summary_table <- do.call(rbind, results)
write.csv(summary_table, file.path(out_dir, "key_node_age_summary.csv"), row.names = FALSE)

# Sensitivity Overview
# Difference between each sensitivity setting and the main run (mean node age, Myr)
main_means <- subset(summary_table, setting == "main", c(tree, node, mean))
names(main_means)[3] <- "mean_main"
compare <- merge(subset(summary_table, setting != "main", c(tree, setting, node, mean)), main_means)
compare$shift_vs_main <- compare$mean - compare$mean_main
print(compare[order(compare$tree, compare$node, compare$setting), ], digits = 4)
## Written to .csv; there are too many numbers for me to write down man...
write.csv(compare, file.path(out_dir, "sensitivity_vs_main.csv"), row.names = FALSE)