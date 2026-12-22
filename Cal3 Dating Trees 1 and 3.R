## GEOL0021 Biodiversity and Macroevolutionary Patterns A - Group Project
## Part 2: Cal3 dating for Trees 1 and 3 

# Install and load in packages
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
win      <- read.csv("Cal3_age_windows.csv",     row.names = 1) 
ages     <- read.csv("sGLA_ages.csv",            row.names = 1, fileEncoding = "UTF-8-BOM")
rate_int <- read.csv("Cal3_rates_int_times.csv", row.names = 1) 
rate_tax <- read.csv("Cal3_rates_tax_times.csv", row.names = 1) 

# Check that names match, expected numbers of taxa, and windows agree with the sGLA midpoints
# Look for two "OK"s
for (k in names(trees)) { cat(k, ": "); print(name.check(trees[[k]], win)) }
stopifnot(nrow(win) == 81, nrow(rate_tax) == 61, all(rownames(rate_tax) %in% rownames(win)),
          setequal(rownames(win), rownames(ages)), is.logical(win$single_horizon),
          all(win$FAD_max >= win$FAD_min), all(win$LAD_max >= win$LAD_min),
          all(abs((win$FAD_max + win$FAD_min) / 2 - ages[rownames(win), "FAD"]) < 1e-9),
          all(abs((win$LAD_max + win$LAD_min) / 2 - ages[rownames(win), "LAD"]) < 1e-9),
          all(win$FAD_max[win$single_horizon] == win$LAD_max[win$single_horizon]),
          all(win$FAD_min[win$single_horizon] == win$LAD_min[win$single_horizon]))
print(table(bins_spanned = rate_tax$last_int - rate_tax$first_int + 1))       
## bins_spanned: 55 / 4 / 2

# Dating intervals = the distinct age windows, arranged oldest first, so that every taxon's FAD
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
          any(wins$start_time == 0 & wins$end_time == 0))                 
timeList <- list(as.matrix(wins), as.matrix(date_tax))

# Rows follow the rows of timeList[[2]]; a single-horizon taxon has the same site
# for its FAD and LAD (one date per tree); other taxa get separate FAD and LAD sites
n_tax <- nrow(date_tax)
sites <- cbind(seq_len(n_tax), ifelse(win$single_horizon, seq_len(n_tax), n_tax + seq_len(n_tax)))
cat("dating windows:", nrow(wins), "| single-horizon taxa (one date per tree):",
    sum(win$single_horizon), "\n")
## Dating windows: 31 | Single-horizon taxa (one date per tree): 57

## Rates
int_len <- mean(rate_int$start_time - rate_int$end_time)   
## Mean fossil-bin length = 3.5875 Myr
lik <- make_durationFreqDisc(list(rate_int, rate_tax))     

# Free fit, as in Professor Upchurch's code
free <- optim(parInit(lik), lik, lower = parLower(lik), upper = parUpper(lik),
              method = "L-BFGS-B", control = list(maxit = 1000000))
cat("Free fit: q =", signif(free$par[1], 4), "per bin, R =", signif(free$par[2], 4),
    "per bin, -lnL =", round(free$value, 3), "\n")
## Free fit: q = 0.001 per bin, R = 0.1452 per bin, -lnL = 23.488 
## BRUH WHY IS IT q = 0.001

# Sampling estimated with extinction fixed (likelihood-ratio cut-off for a 95% CI on one
# parameter: chi-square (1 df) 95% point / 2 = 3.841 / 2 = 1.92 log-likelihood units)
crit <- qchisq(0.95, df = 1) / 2
fit_R <- function(extRate) {
  # Convert per lineage per Myr -> to per bin
  q    <- extRate * int_len                       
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
morales <- c(ext_lo = 0.1033, ext = 0.270, ext_hi = 0.4609, spec = 0.314)  
# Test Eiting & Gunnell's (2009) bin boundaries and per-bin q
eg_bounds  <- c(55.8, 48.6, 40.4, 37.2, 33.9, 28.4, 23.0, 20.4, 16.0, 11.6, 5.3, 0.012)
ext_eiting <- 0.37 / mean(-diff(eg_bounds))                    
## = 0.0730 per genus per Myr
rate_fits <- t(sapply(c(morales[c("ext_lo", "ext", "ext_hi")], eiting = ext_eiting), fit_R))
print(signif(rate_fits, 4))
## deltaLnL_vs_free values: ext_lo = 0.06156, ext = 0.25260, ext_hi = 0.66860, eiting = 0.03983
write.csv(rate_fits, file.path(out_dir, "rate_fits_fixed_extinction.csv"))

## Settings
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

## Key Nodes
# Each node = most recent common ancestor (MRCA) of the listed tips (NULL = root).
# The P1 node is the same clade in trees 1 and 3; Australonycteris + Khoufechia differs, because
# in tree 3 it is their own two-taxon clade, in tree 1 it equals the P1 node.
living <- rownames(win)[win$LAD_max == 0]                                
stopifnot(length(living) == 20)
key_nodes <- list(
  root                        = NULL,
  MRCA_20_living_species      = living,
  Myotis_Noctilio             = c("Myotis_lucifugus", "Noctilio_leporinus"),
  Rhinolophus_Lyroderma       = c("Rhinolophus_ferrumequinum", "Lyroderma_lyra"),
  P1_node                     = c("Australonycteris_clarkae", "Archaeonycteris_praecursor"),
  Australonycteris_Khoufechia = c("Australonycteris_clarkae", "Khoufechia_gunnelli"))

node_age <- function(phy, tips) {
  nd <- if (is.null(tips)) Ntip(phy) + 1 else getMRCA(phy, tips)
  phy$root.time - node.depth.edgelength(phy)[nd]          
}
summarise_ages <- function(x) c(mean = mean(x), sd = sd(x), median = median(x),
                                q2.5 = unname(quantile(x, 0.025)), q97.5 = unname(quantile(x, 0.975)))

## Strap minimum-age trees
# clade_ages(): age of every internal node, named by its sorted tip set, so that nodes can be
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
# Set numerical tolerance (Myr)
tol <- 1e-6                                                

## Dating
results <- list()
for (k in names(trees)) {
  for (s in rownames(settings)) {
    # Set the same seed for every run for reproducibility
    set.seed(20261202)                                     
    dated <- bin_cal3TimePaleoPhy(tree = trees[[k]], timeList = timeList,
                                  brRate   = settings[s, "brRate"],
                                  extRate  = settings[s, "extRate"],
                                  sampRate = settings[s, "sampRate"],
                                  ntrees = ntrees_per_setting[[s]],
                                  anc.wt = 0, sites = sites,                 
                                  root.max = 200, plot = FALSE)              
    stopifnot(all(sapply(dated, Ntip) == 81))              
    ## anc.wt = 0: no taxon may be an ancestor (budding or anagenesis) in any dated tree
    stopifnot(all(sapply(dated, function(phy) length(c(phy$budd.tips, phy$anag.tips)) == 0)))
    # Compare every node with the strap minimum-age trees
    cal3_nodes <- sapply(dated, function(phy) clade_ages(phy)[names(strap_min[[k]]$hard)])
    # Ensure same clades in every dated tree
    stopifnot(!anyNA(cal3_nodes))                          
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
    # Remember to write in Newick (no root.time)
    write.tree(dated, file.path(out_dir, paste0(k, "_", s, ".tre")))
    # To keep $root.time
    saveRDS(dated, file.path(out_dir, paste0(k, "_", s, ".rds")))            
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

## Sensitivity Overview
# Difference between each sensitivity setting and the main run (compare mean node age)
main_means <- subset(summary_table, setting == "main", c(tree, node, mean))
names(main_means)[3] <- "mean_main"
compare <- merge(subset(summary_table, setting != "main", c(tree, setting, node, mean)), main_means)
compare$shift_vs_main <- compare$mean - compare$mean_main
print(compare[order(compare$tree, compare$node, compare$setting), ], digits = 4)
## Write to .csv zzzz there are too many numbers for me to write down man...
write.csv(compare, file.path(out_dir, "sensitivity_vs_main.csv"), row.names = FALSE)

## ===
## TABLES S2, S3, and S4
TAB_DIR <- "report_tables"; dir.create(TAB_DIR, showWarnings = FALSE)
# Printed names: open nomenclature and the subgenus, as on the chronograms
DISPLAY <- c(Archaeonycteris_praecursor = "Archaeonycteris? praecursor", Archaeonycteris_storchi = "Archaeonycteris? storchi",
             Hipposideros_Pseudorhinolophus_africanum = "Hipposideros (Pseudorhinolophus) africanum",
             Hipposideros_Pseudorhinolophus_schlosseri = "Hipposideros (Pseudorhinolophus) schlosseri",
             Icaronycteris_menui = "Icaronycteris? menui", Icaronycteris_sigei = "Icaronycteris? sigei",
             Necromantis_fragmentum = "Necromantis? fragmentum", Palaeophyllophora_tunisiensis = "Palaeophyllophora? tunisiensis",
             Vespertiliavus_aenigma = "Vespertiliavus? aenigma")
show_name <- function(x) unname(ifelse(x %in% names(DISPLAY), DISPLAY[x], gsub("_", " ", x)))

f2   <- function(x, d = 2) formatC(x, format = "f", digits = d)
sig  <- function(x, s = 3) sprintf(paste0("%.", s, "g"), x)
pfmt <- function(p) ifelse(p < 1e-4, formatC(p, format = "e", digits = 1), formatC(p, format = "f", digits = 4))

write_table <- function(df, file) {
  out <- character(0); tc <- textConnection("out", "w", local = TRUE, encoding = "UTF-8"); write.csv(df, tc, row.names = FALSE); close(tc)
  con <- file(file.path(TAB_DIR, paste0(file, ".csv")), "wb"); on.exit(close(con))
  writeBin(as.raw(c(0xEF, 0xBB, 0xBF)), con); writeLines(enc2utf8(out), con, useBytes = TRUE)
  cat("Wrote", file.path(TAB_DIR, paste0(file, ".csv")), "\n")
}

## TABLE S2: The 8 time bins used to estimate the Cal3 rates, and the fossil taxa in each
local({
  b <- read.csv("Cal3_rates_int_times.csv"); x <- read.csv("Cal3_rates_tax_times.csv"); stopifnot(nrow(b) == 8, nrow(x) == 61, all(x$last_int >= x$first_int))
  out <- do.call(rbind, lapply(1:8, function(i) { here <- x$first_int <= i & x$last_int >= i; span <- x$last_int > x$first_int
    data.frame(Bin = i, Interval = gsub("_", " ", b$interval[i]), `Start (Ma)` = b$start_time[i], `End (Ma)` = b$end_time[i], `Length (Myr)` = f2(b$start_time[i] - b$end_time[i], 3),
      `Taxa present` = sum(here), FADs = sum(x$first_int == i), LADs = sum(x$last_int == i), `Only in this bin` = sum(here & !span),
      Taxa = paste(sort(paste0(show_name(x$taxon[here]), ifelse(span[here], sprintf(" (bins %d–%d)", x$first_int[here], x$last_int[here]), ""))), collapse = "; "), check.names = FALSE) }))
  stopifnot(sum(out$FADs) == 61, sum(out$LADs) == 61, sum(out$`Taxa present`) == sum(x$last_int - x$first_int + 1))
  sp <- table(x$last_int - x$first_int + 1); print(out[1:9], row.names = FALSE); print(sp)
  write_table(out, "table_S2_rate_bins")
})

## TABLES S3: Cal3 settings, and S4: key node ages
# Names of the settings in the tables, for the short names used in the code and in the file names
SETTING_NAMES <- c(main = "Main analysis", ext_low = "Low extinction", ext_high = "High extinction", samp_low = "Low sampling", samp_high = "High sampling",
                   br_morales = "Separate branching rate", ext_eiting = "Fossil-based extinction")
cs <- read.csv(file.path("Cal3_output", "cal3_settings.csv"), row.names = 1)
local({
  rf <- read.csv(file.path("Cal3_output", "rate_fits_fixed_extinction.csv"), row.names = 1)
  fit_of <- c(main = "ext", ext_low = "ext_lo", ext_high = "ext_hi", samp_low = "ext", samp_high = "ext",
              br_morales = "ext", ext_eiting = "eiting")
  SRC <- c(main = "Extinction rate from Morales et al. (2026); sampling rate estimated from our fossils",
           ext_low = "Extinction at the lower end of Morales et al.'s 95% CI",
           ext_high = "Extinction at the upper end of Morales et al.'s 95% CI",
           samp_low = "Sampling at the lower end of our 95% CI", samp_high = "Sampling at the upper end of our 95% CI",
           br_morales = "Branching rate = speciation rate of Morales et al. (2026), not the extinction rate",
           ext_eiting = "Extinction rate of fossil bat genera (Eiting & Gunnell 2009); a lower bound for species")
  inf_txt <- function(x) ifelse(is.infinite(x), "∞", f2(x, 4))
  tS2 <- do.call(rbind, lapply(rownames(cs), function(s) {
    r <- rf[fit_of[[s]], ]
    stopifnot(abs(cs[s, "extRate"] - r$extRate) < 1e-9)
    # Sampling set to a limit of the main 95% CI, so it has no CI of its own
    at_limit <- s %in% c("samp_low", "samp_high")          
    ## loss of log-likelihood: the 95% limits lie qchisq(0.95, 1) / 2 = 1.92 below the fitted value, by definition;
    ## the branching rate is not part of this likelihood, so "Separate branching rate" has the main fit
    dl <- r$deltaLnL_vs_free + if (at_limit) qchisq(0.95, df = 1) / 2 else 0
    data.frame(Setting = SETTING_NAMES[[s]], `Details and sources` = SRC[[s]], `Extinction rate (per Myr)` = f2(cs[s, "extRate"], 4),
               `Branching rate (per Myr)` = f2(cs[s, "brRate"], 4),
               `Sampling rate (per Myr) [95% CI]` = paste(f2(cs[s, "sampRate"], 4), if (at_limit) "[–]" else sprintf("[%s–%s]", f2(r$sampRate_lo, 4), inf_txt(r$sampRate_hi))),
               `ΔlnL vs free fit` = f2(dl, 3),
               `Trees per topology` = cs[s, "ntrees"], check.names = FALSE)
  }))
  write_table(tS2, "table_S3_cal3_settings")
})
local({
  kn <- read.csv(file.path("Cal3_output", "key_node_age_summary.csv"))
  NODE_LAB <- c(root = "Root", MRCA_20_living_species = "Crown of living bats (MRCA of the 20 living species)",
                Myotis_Noctilio = "MRCA of Myotis and Noctilio", Rhinolophus_Lyroderma = "MRCA of Rhinolophus and Lyroderma",
                P1_node = "P1 clade (the clade of polytomy 1)", Australonycteris_Khoufechia = "MRCA of Australonycteris and Khoufechia")
  SET_ORDER <- c("main", "ext_low", "ext_high", "samp_low", "samp_high", "br_morales", "ext_eiting")
  stopifnot(setequal(unique(kn$node), names(NODE_LAB)), setequal(unique(kn$setting), SET_ORDER))
  cell <- function(z) if (nrow(z) == 1) sprintf("%s [%s–%s]", f2(z$mean, 1), f2(z$q2.5, 1), f2(z$q97.5, 1))   
  tS3 <- do.call(rbind, lapply(names(NODE_LAB), function(nd) do.call(rbind, lapply(SET_ORDER, function(s)
    data.frame(Node = NODE_LAB[[nd]], Setting = SETTING_NAMES[[s]], `Trees per topology` = cs[s, "ntrees"],
               `Tree 1 (P1a+P2a)` = cell(kn[kn$tree == "tree1_P1a_P2a" & kn$setting == s & kn$node == nd, ]),
               `Tree 3 (P1c+P2a)` = cell(kn[kn$tree == "tree3_P1c_P2a" & kn$setting == s & kn$node == nd, ]),
               check.names = FALSE)))))
  write_table(tS3, "table_S4_node_ages")
})