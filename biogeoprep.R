traceback()
tip.table <- read.csv("cal3/Tip_labels.csv", row.names = 1)
colnames(tip.table) <- "taxon"
tip.table$tip_age <- 0                          # extant taxa

# fill in fossils from your dates sheet (last appearance date, Ma)
# tip.table$tip_age[tip.table$taxon == "Ageina_tobieni"] <- 50.0
# ... or merge from a CSV with columns taxon, last_date:
dates <- read.csv("Used for sGLA to determine topology in Figure 3/sGLA_ages.csv", row.names = 1)
fix <- c("Hipposideros_(Pseudorhinolophus)_africanum" = "Pseudorhinolophus_africanum",
         "Hipposideros_(Pseudorhinolophus)_schlosseri" = "Pseudorhinolophus_schlosseri",
         "Macronycteris_commersoni" = "Hipposideros_commersoni")

rn <- rownames(dates)
rownames(dates) <- ifelse(rn %in% names(fix), fix[rn], rn)

tip.table$tip_age <- dates[match(tip.table$taxon, rownames(dates)), "LAD"]



print(sum(is.na(tip.table$tip_age)))                      # should be 0
print(tip.table$taxon[is.na(tip.table$tip_age)])             # which tips found no date
# anything unmatched becomes NA, so check
stopifnot(!any(is.na(tip.table$tip_age)))

#print(tip.table)  # should be empty

write.csv(tip.table, "cal3/Tip_ages.csv", row.names = FALSE)

library(ape)

tree <- read.tree("cal3/tree3.tre")
tips <- read.csv("cal3/Tip_labels.csv", row.names = 1)[,1]
stopifnot(setequal(tips, tree$tip.label))

ages <- read.csv("cal3/Ages.csv", row.names = 1)
node.age <- apply(ages, 1, median, na.rm = TRUE)
stopifnot(length(node.age) == tree$Nnode)



tip.table <- read.csv("cal3/Tip_ages.csv")
tip.age <- setNames(tip.table$tip_age, tip.table$taxon)
stopifnot(setequal(names(tip.age), tree$tip.label), !any(is.na(tip.age)))

n <- Ntip(tree)
age.by.id <- numeric(n + tree$Nnode)
age.by.id[1:n] <- tip.age[tree$tip.label]
age.by.id[n + 1:tree$Nnode] <- node.age

tree$edge.length <- age.by.id[tree$edge[,1]] - age.by.id[tree$edge[,2]]
print('edge check')
print(sum(tree$edge.length < 0))  # should be 0

write.tree(tree, "cal3/Calibrated_tree.tre")


bad <- which(tree$edge.length < 0)

print(data.frame(
  parent = tree$edge[bad, 1],
  child = tree$edge[bad, 2],
  parent_age = age.by.id[tree$edge[bad, 1]],
  child_age = age.by.id[tree$edge[bad, 2]],
  branch_length = tree$edge.length[bad]
))
