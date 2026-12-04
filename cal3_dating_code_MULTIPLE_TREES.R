traceback()
#first time you need to install the packages you want to use. All of these need to be installed only once.
#ignore any warnings for now unless they lead to a package other than Claddis being unable to be installed
#install.packages(c("phytools", "strap", "ape", "gdata"), dependencies=T)
#install.packages("paleotree", dependencies=T)
#install.packages("strap", dependencies=T)
#install.packages("devtools")
#install.packages("foreach")
#install.packages("doParallel")
#install.packages("geiger")
#install.packages("matrixStats")

#this is to open the packages. Think of it as getting a book from the library - you've ordered it up,
#now you actually need to open it so you can read it
#should be installed now - next time you only need to run from here on
library(matrixStats)
library(strap)
library(paleotree)
library(foreach)
library(doParallel)
library(geiger)

#next step: to speed up your analysis if needed
#detect number of cores of your laptop has
parallel:::detectCores()
#now decide how many cores you want to use (my laptop has 8, so I usually use 4-6). The default is 2.
#in this case, it uses 4
registerDoParallel(cores = 8)

#now you need to load your tree file. This should be in newick (.tre) format. In this case my file was called 'trees1g.tre'
#have a look at the example file to see what it looks like. You can export files in this format e.g. in Mesquite or Dendroscope.
#remember to tell R what directory you're working in (this should be where all your files are)
#e.g. by changing it in File -> change dir
trees <- read.tree("use_for_analysis/tree3.tre")

#now you need to load your timelist - see the other code for how to actually make a timelist for cal3
#in this case, my timeliste is called NeosuchiaTimeList, with the object itself being NeosuchiaData
load("cal3/battimelist.rdata")
timeList <- batData
#check whether taxon names in your trees and the timelist match
#if they do match then you will get an 'ok' after the second command
# if they DON'T match then you will get a list of the mismatched taxa
# - in that case, go back and correct them! 

fix <- c("Hipposideros_(Pseudorhinolophus)_africanum" = "Pseudorhinolophus_africanum",
         "Hipposideros_(Pseudorhinolophus)_schlosseri" = "Pseudorhinolophus_schlosseri",
         "Macronycteris_commersoni" = "Hipposideros_commersoni")

timeList <- lapply(timeList, function(x) {
  rn <- rownames(x)
  rownames(x) <- ifelse(rn %in% names(fix), fix[rn], rn)
  x
})

name_check <- name.check(trees[[1]], timeList[[2]])
print(name_check)


#int.times   <- timeList$int.times
#taxon.times <- timeList$taxon.times
#print(nrow(int.times) )                                    # should equal the highest bin number used
#print(max(taxon.times))                                    # same number
#print(all(diff(int.times$start_time) < 0))                 # TRUE: strictly younger going down
#print(sum(int.times$start_time == 0 & int.times$end_time == 0))   # 0 or 1, never more
#print(dim(int.times))                          # 14 2

#The first step for doing a cal3 analysis is getting the three rate you need for timescaling:
# Speciation, extinction, and sampling. We assume that speciation (also called branching) and extinction rates are the same.
# First, let's calculate the sampling rate. 
likFun <- make_durationFreqDisc(timeList)
SPres <- optim(parInit(likFun),likFun,lower=parLower(likFun),upper=parUpper(likFun),
               method="L-BFGS-B",control=list(maxit=1000000))
SPres$par

#SPres$par gives you the raw sampling probability - for sampling rate, you have to divide by time interval lengths
#NOTE: it is IMPORTANT that you time intervals are of relatively equal length, otherwise this will NOT work!!! 
# check that your time interval lengths are relatively equal
intLength<--apply(timeList[[1]],1,diff)
#this is a histogram of interval lengths. They should be similar and no outliers 
# (this example one is right at the edge and could do with some more evening out...) 
hist(intLength)

#now you can calculate sampling rate
meanInt<-mean(intLength)
sRate <- sProb2sRate(SPres[[1]][2],int.length=meanInt)
sRate
#this is the sampling rate

#extinction & branching/speciation rate are next
divRate<-SPres[[1]][1]/meanInt
divRate
#this is both your your speciation and your extinction rate

#this bit is the code that actually time scales your trees
#cal3 is a stochastic method, meaning it's designed to test a variety of different values during calculation. 
#Thus, you cannot trust a single tree, but should do multiple repetitions. The number of repetitions is determined by 'ntrees'
#Here, it's 1000.
cal3.trees <- foreach(i = 1:length(trees)) %do%  {
tree <- suppressMessages(bin_cal3TimePaleoPhy(tree = trees[[i]], timeList = timeList, ntrees = 1000, brRate = divRate, extRate = divRate, sampRate = sRate, plot = FALSE))
tree}


#you now have 1000 time scaled trees for each of your source trees. Combine these into a big list for the rest of the analysis.
allframes <- lapply(1:length(cal3.trees),function(x)cal3.trees[[x]])
sapply(allframes,nrow)
cal3.trees.new <- do.call(rbind,allframes)

#since you also want to produce a tree figure that combines all those results into a single
#time-scaled tree, you will need to save the ages for ALL nodes on the tree
node.ages.all <- foreach(i = 1:length(cal3.trees.new)) %do%  {
node.tree <- cal3.trees.new[[i]]
node.ages <- branching.times(node.tree)
b <- node.tree$root.time - node.ages[[1]]
node.ages <- node.ages + b
node.ages
}

#write and save it as a csv file that you can open later
write.csv(node.ages.all,file="AllNodeAges.csv")

#if you want to make a nice time-scaled tree that shows the average of 
#all your results later, you also need a list of the exact tip labels in your file!
write.csv(trees[[1]]$tip.label,file="Tip_labels.csv")

#The part from here on is to extract the ages of specific nodes. Each node needs to be given a name and be defined. 
#First, you need to create the empty vectors where your extracted ages will be stored. Each node should have a name such as
#[nodename.ages] 
#replace the command below with your own appropriate ages

neosuchia.ages <- eusuchia.ages <- tethysuchia.ages <- c()

#this is the actual age extraction. For each tree in your big list, it'll extract the age of the nodes you need.
#You will see below that each node has to be defined for this to work. This works in the following format:
#You will have to find two species in your tree that your node is the most recent common ancestor of. (E.g. for a node
# that defines the origin of groups A and B in a tree you'd want a species from group A and one from Group B).
# Replace my definitions below with those from your own phylogenies and replace the correct node names throughout.


for (i in 1:length(cal3.trees.new)) {
node.tree <- cal3.trees.new[[i]]

Neosuchia.node <- as.character(mrca(node.tree)["Theriosuchus_pusillus", "Melanosuchus_niger"])
Eusuchia.node <- as.character(mrca(node.tree)["Hylaeochampsa_vectiana", "Melanosuchus_niger"])
Tethysuchia.node <- as.character(mrca(node.tree)["Sarcosuchus_imperator", "Terminonari_robusta"])

node.ages <- branching.times(node.tree)
b <- node.tree$root.time - node.ages[[1]]
node.ages <- node.ages + b

neosuchia.ages <- c(neosuchia.ages, unlist(node.ages)[which(names(unlist(node.ages)) == Neosuchia.node)])
eusuchia.ages <- c(eusuchia.ages, unlist(node.ages)[which(names(unlist(node.ages)) == Eusuchia.node)])
tethysuchia.ages <- c(tethysuchia.ages, unlist(node.ages)[which(names(unlist(node.ages)) == Tethysuchia.node)])
cat(i, " ")
}

#the results are there, but now you actually need to see them! they will all be assigned to an object called 'output'. once again, replace my
#nodes with yours. 
output <- rbind (neosuchia.ages, eusuchia.ages, tethysuchia.ages)

#you can save this as .txt file. 
write.table (output, "AnalysisAges.txt", sep=",", col.names=FALSE)

#or as .csv-file for Excel
write.csv(output,file="Ages.csv")

#now you want to calculate statistical values for your dates. 
#First of all, transpose you table for analysis:
toutput <- t(output)

#this writes some summary statistics in a .csv file for excel
summary <- summary(toutput)
write.csv(summary, file="AgesSummary.csv")

#this calculates standard deviations & exports those to a .csv file too
#ncol corresponds to the number of nodes you have. Replace with your number of nodes!
set.seed(42)
m <- matrix (toutput,ncol=3)
M <- colSds(m)
write.csv(M, file="AgesSD.csv")

