## GEOL0021 Biodiversity and Macroevolutionary Patterns - Group Project

# Install and load in packages
install.packages(c("phytools", "strap", "ape", "gdata"), dependencies=T)
install.packages("paleotree", dependencies=T)
install.packages("strap", dependencies=T)
install.packages("geiger")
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
