## GEOL0021 Biodiversity and Macroevolutionary Patterns A - Group Project
## Part 1: sGLA to choose between competing topologies in the 2 polytomies  

# Install and load in packages
install.packages(c("phytools", "strap", "ape", "gdata"), dependencies=T)
install.packages("paleotree", dependencies=T)
install.packages("strap", dependencies=T)
install.packages("geiger", dependencies=T)
library(ape)
library(paleotree)
library(strap)
library(geiger)

# Load in datasets
trees <- read.tree("Jones2024_4MPTs_81taxa.tre")
ages <- read.csv("sGLA_ages.csv", row.names = 1)

# Check whether taxon names in the trees and the timelist match 
name_check <- name.check(trees[[1]], ages)
name_check

# Run sGLA analysis to identify the topology with the least ghost lineages
X <- StratPhyloCongruence(trees, ages, hard = FALSE, randomly.sample.ages = TRUE,
                          fix.topology = TRUE, fix.outgroup = FALSE)
X$input.tree.results
## All metrics (SRL, MIG, GMax, GMin, SCI, RCI, GER, MSM*, and estimated p-values)
## are the exact same for Trees 1 and 3, and Trees 2 and 4 (two pairs).
## Of note, Trees 1 and 3 have the lower MIG value (MIG = 781.2996; 
## Trees 2&4 MIG = 783.5496)

# Compare the 4x tree topologies on resampled ages instead
names(trees) <- c("P1a+P2a", "P1a+P2c", "P1c+P2a", "P1c+P2c")

compare_trees <- function(seed, n) {
  MIG <- sapply(seq_along(trees), function(i) {
    set.seed(seed)
    Xi <- StratPhyloCongruence(c(trees[[i]]), ages, hard = FALSE,
                               randomly.sample.ages = TRUE, fix.topology = TRUE,
                               fix.outgroup = FALSE, samp.perm = n, rand.perm = 10)
    Xi$samp.permutation.results[, "MIG"]
  })
  colnames(MIG) <- names(trees)
  ## To compare the two trees with the lowest mean MIGs (Tree 3, then Tree 1)
  diff3_1 <- MIG[, 3] - MIG[, 1]
  list(MIG = MIG,
       summary = c(seed = seed, draws = n,
                   round(colMeans(MIG), 3),
                   tree3_lowest_or_tied = mean(apply(MIG, 1, function(r) r[3] == min(r))),
                   tree3_strictly_lowest = mean(apply(MIG, 1, function(r) all(r[3] < r[-3]))),
                   mean_tree3_minus_tree1 = mean(diff3_1),
                   ## Then compare the average difference with the standard error
                   ## to know if it is random noise or a real difference
                   SE_tree3_minus_tree1 = sd(diff3_1) / sqrt(n)))
}

runs <- list(compare_trees(100, 1000),
             compare_trees(200, 1000),
             compare_trees(300, 1000),
             compare_trees(400, 5000))
results <- rbind(runs[[1]]$summary, runs[[2]]$summary,
                 runs[[3]]$summary, runs[[4]]$summary)
results
## Seed = 100, lowest MIG = P1a+P2a/P1c+P2a (MIG = 793.512), ranking: P1a+P2a/P1c+P2a 
## < P1a+P2c/P1c+P2c (MIG = 795.762).
## Seed = 200, lowest MIG = P1a+P2a/P1c+P2a (MIG = 793.447)
## Seed = 300, lowest MIG = P1a+P2a/P1c+P2a (MIG = 793.300)
## Seed = 400, lowest MIG = P1a+P2a/P1c+P2a (MIG = 793.493)
## P2a beats P2c by ~2.25 Myr, whichever P1 topology it is paired with
## So the P2a preference is clear

## Tree 3 lowest or tied: 1
## Tree 3 strictly lowest: 0
## Mean Tree 3-Tree 1: 0
## Std Err Tree 3-Tree 1: 0

## CONCLUSION: TREE TOPOLOGY 1 and 3 (polytomies P1a/P1c + P2a) FIT THE FOSSIL RECORD THE BEST.
## WE CANNOT CHOOSE BETWEEN TREES 1 and 3 FROM THIS sGLA ANALYSIS.

## Which tree has the lowest MIG in each draw (using seed = 100)
sort(table(apply(runs[[1]]$MIG, 1, function(r)
  paste(colnames(runs[[1]]$MIG)[r == min(r)], collapse = "/"))), decreasing = TRUE)

## Trees with the lowest MIG in the 1000 draws:
## P1a+P2a (Tree 1) = 1000/1000 (100% of the time), AND
## P1c+P2a (Tree 3) = 1000/1000 (100% of the time)

## ===
## FIGURE 1. THE TWO POLYTOMIES AND THEIR RESOLUTIONS
if (!requireNamespace("readxl", quietly = TRUE)) install.packages("readxl")
local({
  library(ape)
  # Midpoint ages
  ages <- read.csv("sGLA_ages.csv", fileEncoding = "UTF-8-BOM"); stopifnot(nrow(ages) == 81)      
  f2 <- function(x) formatC(x, format = "f", digits = 2)
  show_name <- function(x) ifelse(x %in% c("Archaeonycteris_praecursor", "Palaeophyllophora_tunisiensis"), sub("_", "? ", x), gsub("_", " ", x))   
  DIR <- "Jones2024 trees"
  # The 30 most parsimonious trees
  L <- grep("^\\(", readLines(file.path(DIR, "Jones2024_30MPTs_from_TNT.tre")), value = TRUE); stopifnot(length(L) == 30)
  read_tnt <- function(s) {
    s <- trimws(gsub("[*;]", "", s)); s <- gsub(" \\)", ")", gsub("\\s+", " ", s))
    s <- gsub("\\) ?\\(", "),(", s); s <- gsub(" \\(", ",(", s); s <- gsub("\\) ?([A-Za-z])", "),\\1", s)
    read.tree(text = paste0(gsub(" ", ",", s), ";"))
  }
  TNT_NAMES <- c("Archaeonycteris?_praecursor" = "Archaeonycteris_praecursor", "Archaeonycteris?_storchi" = "Archaeonycteris_storchi",
    "Icaronycteris_sp." = "Icaronycteris_gunnelli", "gfg" = "Miniopterus_schreibersii",
    "Pseudorhinolophus_africanum" = "Hipposideros_Pseudorhinolophus_africanum", "Pseudorhinolophus_schlosseri" = "Hipposideros_Pseudorhinolophus_schlosseri",
    "Protorhinolophus_shanghuangensi" = "Protorhinolophus_shanghuangensis")
  mpts <- lapply(L, function(s) { t <- read_tnt(s); t <- drop.tip(root(t, "Erinaceus_europaeus", resolve.root = TRUE), "Erinaceus_europaeus")
    i <- t$tip.label %in% names(TNT_NAMES); t$tip.label[i] <- TNT_NAMES[t$tip.label[i]]; stopifnot(setequal(t$tip.label, ages$taxon)); t })
  clades <- function(t) { p <- prop.part(t); sapply(p, function(x) paste(sort(attr(p, "labels")[x]), collapse = "|")) }
  freq <- table(unlist(lapply(mpts, clades))) / 30
  cons <- read.tree(file.path(DIR, "Jones2024_Fig3_majority_rule_81taxa_with_polytomies.tre"))
  # Majority-rule consensus
  stopifnot(setequal(names(freq)[freq > 0.5], clades(cons)))                
  cat("Figure 1: consensus file = 50% majority-rule consensus of our 30 trees (", Nnode(cons), "clades )\n")

  age <- setNames(ages$FAD, ages$taxon); living <- ages$taxon[ages$LAD == 0]; stopifnot(length(living) == 20)
  rd  <- function(f) { t <- read.tree(file.path(DIR, sprintf("Jones2024_MPT_%s_81taxa.tre", f))); if (inherits(t, "multiPhylo")) t[[1]] else t }
  MPT <- list(P1a = rd("P1a_P2a"), P1c = rd("P1c_P2a"), P2a = rd("P1a_P2a"), P2c = rd("P1a_P2c"))
  ## To keep every consensus clade in these trees
  for (t in MPT) stopifnot(all(clades(cons) %in% clades(t)))                

  ## Panel A:
  P1 <- c("Australonycteris_clarkae", "Khoufechia_gunnelli")
  P2 <- c("Archaeonycteris_praecursor", "Eppsinycteris_anglica", "Marnenycteris_michauxi")
  n1 <- getMRCA(cons, P1); n2 <- getMRCA(cons, P2); path <- nodepath(cons, Ntip(cons) + 1, n2)
  tips <- function(v) if (v <= Ntip(cons)) cons$tip.label[v] else extract.clade(cons, v)$tip.label
  P1_all <- tips(n1); REST <- setdiff(P1_all, P1); N_REST <- length(REST)
  kids <- function(v) cons$edge[cons$edge[, 1] == v, 2]
  stopifnot(length(kids(n1)) == 3, length(kids(n2)) == 3, n1 %in% path, length(P1_all) == 69)

  fam <- as.data.frame(readxl::read_excel("Jones2024_Cal3_sGLA_ages.xlsx", sheet = "Taxon_ages"))
  found <- setNames(fam[[4]], fam[[1]]); fam <- setNames(fam[[3]], fam[[1]])             
  area_of <- function(tx) c(Europe = "E", Africa = "F", Australia = "U")[[found[[tx]]]]; AREA_NAMES <- c(E = "Europe", F = "Africa", U = "Australia")
  CLADE_NAMES <- list("Clade A, Necromantidae" = c("Clade_A", "Necromantidae"), "Philisidae?" = "?Philisidae",
    "Clade B" = "Clade_B", "Archaeonycteridae s.l." = "Archaeonycteridae_sensu_lato",
    "Hassianycteridae,\nPalaeochiropterygidae, Philisidae" = c("Hassianycteridae", "Palaeochiropterygidae", "Philisidae"),
    "Icaronycteridae s.l." = "Icaronycteridae_sensu_lato", "Other Onychonycteridae s.l." = "Onychonycteridae_sensu_lato")
  clade_lab <- function(tx) {
    if (all(living %in% tx)) return(sprintf("Crown clade (%d living, %d extinct)", sum(tx %in% living), sum(!tx %in% living)))
    nm <- names(CLADE_NAMES)[sapply(CLADE_NAMES, function(f) setequal(f, unique(fam[tx])))]; stopifnot(length(nm) == 1)
    sprintf("%s (%d)", nm, length(tx))
  }
  RED <- "#CC3311"; COLS <- c(E = "#332288", F = "#CC6677", U = "#882255", other = "grey45")
  W <- 7.2; H <- 5.5
  draw_A <- function(x0, dx, ytop, ybot) {
    rows <- list(); for (i in seq_along(path)) { ch <- setdiff(kids(path[i]), path); ch <- ch[order(-sapply(ch, function(k) length(tips(k))))]
      for (k in ch) rows[[length(rows) + 1]] <- list(node = k, parent = i) }
    n <- length(rows); ys <- seq(ytop, ybot, length.out = n); xn <- x0 + (seq_along(path) - 1) * dx
    par_i <- sapply(rows, `[[`, "parent"); tipx <- max(xn) + 0.22
    y_node <- numeric(length(path)); for (i in rev(seq_along(path))) y_node[i] <- if (i == length(path)) mean(range(ys[par_i == i])) else mean(c(min(ys[par_i == i]), max(ys[par_i == i]), y_node[i + 1])[c(1, 3)])
    for (i in seq_along(path)) {
      yy <- c(ys[par_i == i], if (i < length(path)) y_node[i + 1]); segments(xn[i], min(yy), xn[i], max(yy), lwd = 1.2)
      if (i < length(path)) segments(xn[i], y_node[i + 1], xn[i + 1], y_node[i + 1], lwd = 1.2)
    }
    segments(x0 - 0.1, y_node[1], x0, y_node[1], lwd = 1.2)
    for (r in seq_along(rows)) { k <- rows[[r]]$node; tx <- tips(k); x1 <- xn[par_i[r]]
      if (length(tx) > 1) { segments(x1, ys[r], tipx - 0.16, ys[r], lwd = 1.2); polygon(tipx + c(-0.16, 0, 0), ys[r] + c(0, 0.07, -0.07), col = "grey80", border = "grey30", lwd = 0.8)
        text(tipx + 0.06, ys[r], clade_lab(tx), adj = c(0, 0.5), cex = 0.6) }
      else { segments(x1, ys[r], tipx, ys[r], lwd = 1.2); key <- tx %in% c(P1, P2)
        if (key) points(tipx, ys[r], pch = 22, bg = COLS[[area_of(tx)]], col = "white", cex = 1.2, lwd = 0.6)
        text(tipx + 0.07, ys[r], bquote("†" * .(if (key) quote(bolditalic) else quote(italic))(.(show_name(tx)))), adj = c(0, 0.5), cex = 0.6) } }
    ## support: share of the 30 trees that contain the clade (100% is not written)
    for (i in seq_along(path)) { s <- round(100 * freq[[paste(sort(tips(path[i])), collapse = "|")]]); if (s < 100) text(xn[i] - 0.02, y_node[i] + 0.085, s, adj = c(1, 0.5), cex = 0.5, col = "grey30") }
    for (z in list(c(n1, 1), c(n2, 2))) { i <- match(z[1], path); points(xn[i], y_node[i], pch = 21, bg = RED, col = "white", cex = 1.5)
      text(xn[i] - 0.06, y_node[i] - 0.11, sprintf("Polytomy %d", z[2]), adj = c(1, 0.5), cex = 0.6, font = 2, col = RED) }
  }

  ## Panels B and C:
  # Rooted at the P1 clade
  p1_form <- function(t) { sub <- keep.tip(t, c(P1, REST))                    
    if (is.monophyletic(sub, P1)) "pair" else if (is.monophyletic(sub, c("Khoufechia_gunnelli", REST))) "A_first" else stop("unexpected resolution") }
  p2_pair <- function(t) { pr <- combn(P2, 2, simplify = FALSE); ok <- pr[sapply(pr, function(p) is.monophyletic(t, p))]; stopifnot(length(ok) == 1); ok[[1]] }
  stopifnot(p1_form(MPT$P1a) == "A_first", p1_form(MPT$P1c) == "pair",
            setequal(p2_pair(MPT$P2a), P2[2:3]), setequal(p2_pair(MPT$P2c), P2[c(1, 3)]))
  age_of <- function(tx) if (tx == "REST") max(age[REST]) else age[[tx]]
  # Set minimum age  = oldest descendant
  node_age <- function(n) max(sapply(n, function(m) if (is.list(m)) node_age(m) else age_of(m)))   a
  ghost <- function(n) { a <- node_age(n); sum(sapply(n, function(m) if (is.list(m)) a - node_age(m) + ghost(m) else a - age_of(m))) }
  FORMS <- list(P1a = list("Australonycteris_clarkae", list("Khoufechia_gunnelli", "REST")), P1c = list(list("Khoufechia_gunnelli", "Australonycteris_clarkae"), "REST"),
                P2a = list("Archaeonycteris_praecursor", list("Eppsinycteris_anglica", "Marnenycteris_michauxi")),
                P2c = list("Eppsinycteris_anglica", list("Archaeonycteris_praecursor", "Marnenycteris_michauxi")))
  G <- sapply(FORMS, ghost)
  stopifnot(abs(G[["P1a"]] - G[["P1c"]]) < 1e-9, abs((G[["P2c"]] - G[["P2a"]]) - (795.762 - 793.512)) < 1e-6)
  cat(sprintf("  ghost lineage (Myr): %s\n", paste(names(G), f2(G), collapse = ", ")))
  ## A node is as old as its oldest descendant, so drawn at its true age it would touch that taxon's square (and any
  ## parent node of the same age). Each node is therefore drawn OFF inches further left per nesting level, so that every
  ## branch leaves the node at a corner. Squares and the start of each ghost lineage stay at the true ages.
  OFF <- 0.105
  draw_mini <- function(key, title, x0, x1, ytop, amax, amin, dy = 0.23) {
    nodes <- FORMS[[key]]; tp <- unlist(nodes); xa <- function(a) x0 + (amax - a) / (amax - amin) * (x1 - x0)
    ys <- setNames(ytop - dy * (seq_along(tp) - 1), tp)
    node_y <- function(n) mean(sapply(n, function(m) if (is.list(m)) node_y(m) else ys[[m]]))
    level  <- function(n) if (!is.list(n)) -1 else 1 + max(sapply(n, level))
    xpos   <- function(n) if (!is.list(n)) xa(age_of(n)) else xa(node_age(n)) - OFF * (level(n) + 1)
    draw_node <- function(n) { a <- node_age(n); xn <- xpos(n); cy <- sapply(n, function(m) if (is.list(m)) node_y(m) else ys[[m]])
      segments(xn, min(cy), xn, max(cy), lwd = 1.4)
      for (m in n) { ym <- if (is.list(m)) node_y(m) else ys[[m]]; am <- if (is.list(m)) node_age(m) else age_of(m); xm <- xpos(m)
        if (am < a) { segments(xn, ym, xa(a), ym, lwd = 1.4); segments(xa(a), ym, xm, ym, lty = 2, lwd = 1.4, col = RED) }
        else segments(xn, ym, xm, ym, lwd = 1.4)                                    
        if (is.list(m)) draw_node(m) else { points(xa(am), ym, pch = 22, bg = COLS[[if (m == "REST") "other" else area_of(m)]], col = "white", cex = 1.35, lwd = 0.7)
          lab <- if (m == "REST") sprintf("%d other bats of this clade", N_REST) else bquote("†" * italic(.(show_name(m))))
          text(xa(am) + 0.09, ym, lab, adj = c(0, 0.5), cex = 0.62); stopifnot(xa(am) + 0.09 + strwidth(lab, cex = 0.62) < W - 0.03) } } }
    draw_node(nodes)
    text(x0 - 0.15, ytop + 0.19, title, adj = c(0, 0.5), font = 2, cex = 0.66)
    text(x0 - 0.15 + strwidth(paste0(title, "   "), font = 2, cex = 0.66), ytop + 0.19, sprintf("ghost lineage %s Myr", f2(G[[key]])), adj = c(0, 0.5), cex = 0.6, col = RED)
  }
  axis_time <- function(x0, x1, y, amax, amin, at) { xa <- function(a) x0 + (amax - a) / (amax - amin) * (x1 - x0); segments(x0, y, x1, y, col = "grey30", lwd = 0.8)
    segments(xa(at), y, xa(at), y - 0.04, col = "grey30", lwd = 0.8); text(xa(at), y - 0.11, at, cex = 0.55); text(x1 + 0.12, y - 0.11, "Ma", adj = c(0, 0.5), cex = 0.55) }
  draw <- function() {
    par(mar = c(0, 0, 0, 0), family = "Helvetica"); plot(NA, xlim = c(0, W), ylim = c(0, H), axes = FALSE, xlab = "", ylab = "", xaxs = "i", yaxs = "i")
    hd <- function(x, y, l) text(x, y, l, adj = c(0, 0.5), font = 2, cex = 1)
    # Set panel letters
    hd(0.05, H - 0.15, "A")
    draw_A(0.4, 0.155, H - 0.3, 0.3)
    X <- 4.5
    hd(X - 0.2, H - 0.15, "B")
    draw_mini("P1a", "P1a (Tree 1)", X, X + 1.15, H - 0.62, 56, 48); draw_mini("P1c", "P1c (Tree 3)", X, X + 1.15, H - 1.62, 56, 48); axis_time(X, X + 1.15, H - 2.3, 56, 48, c(56, 54, 52, 50, 48))
    hd(X - 0.2, H - 2.75, "C")
    draw_mini("P2a", "P2a (Trees 1 and 3)", X, X + 1.15, H - 3.2, 56, 52); draw_mini("P2c", "P2c (rejected)", X, X + 1.15, H - 4.2, 56, 52); axis_time(X, X + 1.15, H - 4.88, 56, 52, 56:52)
    # Legend/Key
    kx <- X - 0.15; ky <- 0.24; for (a in c("E", "F", "U")) { points(kx + 0.05, ky, pch = 22, bg = COLS[[a]], col = "white", cex = 1.3); text(kx + 0.13, ky, AREA_NAMES[[a]], adj = c(0, 0.5), cex = 0.56); kx <- kx + 0.25 + strwidth(AREA_NAMES[[a]], cex = 0.56) }
    segments(kx + 0.02, ky, kx + 0.27, ky, lty = 2, lwd = 1.4, col = RED); text(kx + 0.32, ky, "ghost lineage", adj = c(0, 0.5), cex = 0.56); stopifnot(kx + 0.32 + strwidth("ghost lineage", cex = 0.56) < W)
  }
  dir.create("report_figures", showWarnings = FALSE); base <- "report_figures/figure_1_polytomies"
  pdf(paste0(base, ".pdf"), width = W, height = H, encoding = "WinAnsi.enc", family = "Helvetica"); draw(); dev.off()
  png(paste0(base, ".png"), width = W, height = H, units = "in", res = 300, type = if (capabilities("aqua")) "quartz" else "cairo"); draw(); dev.off()
  cat("Wrote", paste0(base, ".pdf / .png\n"))
})