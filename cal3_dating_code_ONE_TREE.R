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
library(paleotree)
library(strap)
library(foreach)
library(doParallel)
library(geiger)
library(matrixStats)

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
trees <- read.tree("cal3/tree3.tre")

#now you need to load your timelist - see the other code for how to actually make a timelist for cal3
#in this case, my timeliste is called NeosuchiaTimeList, with the object itself being NeosuchiaData
load("cal3/battimelist.rdata")
timeList <- batData

print(str(timeList))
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

name_check <- name.check(trees, timeList[[2]])
print(name_check)                  # should show "OK"

int.times   <- timeList$int.times
taxon.times <- timeList$taxon.times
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
#this is a histogram of interval lengths. They should be similar and no outliers. 
#you can see that for the example data, they aren't quite of the same length. 
#if this was your data, you should correct this by altering the interval lengths!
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
### assumed even birth rate and extinction rate and constant sampling rate through time
mysrate = 0.12
sample_rates <- data.frame('brth/ext' = divRate, 'samp' = mysrate)
write.csv(sample_rates, file = "cal3/RateEstimates.csv")
#Here, it's 1000.
cal3.trees <- bin_cal3TimePaleoPhy(tree = trees, timeList = timeList, ntrees = 1000, brRate = divRate, extRate = divRate, sampRate = sRate, plot = FALSE)

node.ages.all <- foreach(i = 1:length(cal3.trees)) %do%  {
node.tree <- cal3.trees[[i]]
node.ages <- branching.times(node.tree)
b <- node.tree$root.time - node.ages[[1]]
node.ages <- node.ages + b
node.ages
}

#write and save it as a csv file that you can open later
write.csv(node.ages.all,file="cal3/AllNodeAges.csv")

#if you want to make a nice time-scaled tree that shows the average of 
#all your results later, you also need a list of the exact tip labels in your file!
write.csv(trees$tip.label,file="cal3/Tip_labels.csv")



#you now have 1000 time scaled trees for each of your source tree.
#The part from here on extracts the ages of ALL internal nodes (80 nodes in tree3.tre).
#Nodes are named node1 ... node80 in the order they appear in the Newick string, read from the root downwards
#(node1 = root, node2 = first daughter clade, etc). Each node is defined by two species whose most recent common ancestor it is.
#Rename node1...node80 below if you want to match your own FigTree labels (see note in the reply).

#First, create the empty vectors where the extracted ages will be stored, one per node


node1.ages <- node2.ages <- node3.ages <- node4.ages <- node5.ages <- node6.ages <- node7.ages <- node8.ages <- c()
node9.ages <- node10.ages <- node11.ages <- node12.ages <- node13.ages <- node14.ages <- node15.ages <- node16.ages <- c()
node17.ages <- node18.ages <- node19.ages <- node20.ages <- node21.ages <- node22.ages <- node23.ages <- node24.ages <- c()
node25.ages <- node26.ages <- node27.ages <- node28.ages <- node29.ages <- node30.ages <- node31.ages <- node32.ages <- c()
node33.ages <- node34.ages <- node35.ages <- node36.ages <- node37.ages <- node38.ages <- node39.ages <- node40.ages <- c()
node41.ages <- node42.ages <- node43.ages <- node44.ages <- node45.ages <- node46.ages <- node47.ages <- node48.ages <- c()
node49.ages <- node50.ages <- node51.ages <- node52.ages <- node53.ages <- node54.ages <- node55.ages <- node56.ages <- c()
node57.ages <- node58.ages <- node59.ages <- node60.ages <- node61.ages <- node62.ages <- node63.ages <- node64.ages <- c()
node65.ages <- node66.ages <- node67.ages <- node68.ages <- node69.ages <- node70.ages <- node71.ages <- node72.ages <- c()
node73.ages <- node74.ages <- node75.ages <- node76.ages <- node77.ages <- node78.ages <- node79.ages <- node80.ages <- c()

#this is the actual age extraction. For each tree in your big list, it'll extract the age of the nodes you need.
#You will see below that each node has to be defined for this to work. This works in the following format:
#You will have to find two species in your tree that your node is the most recent common ancestor of. (E.g. for a node
# that defines the origin of groups A and B in a tree you'd want a species from group A and one from Group B).
#You can find a more detailed explanation of this on Moodle, under 'How to define node ages'
# Replace my definitions below with those from your own phylogenies and replace the correct node names throughout.


for (i in 1:length(cal3.trees)) {
node.tree <- cal3.trees[[i]]


# havent checked these yet

node1.node <- as.character(mrca(node.tree)["Pseudorhinolophus_schlosseri", "Khonsunycteris_aegypticus"])
node2.node <- as.character(mrca(node.tree)["Pseudorhinolophus_schlosseri", "Volactrix_simmonsae"])
node3.node <- as.character(mrca(node.tree)["Volactrix_simmonsae", "Vaylatsia_frequens"])
node4.node <- as.character(mrca(node.tree)["Vaylatsia_frequens", "Palaeophyllophora_rosierensis"])
node5.node <- as.character(mrca(node.tree)["Palaeophyllophora_rosierensis", "Cambaya_complexus"])
node6.node <- as.character(mrca(node.tree)["Cambaya_complexus", "Protorhinolophus_shanghuangensis"])
node7.node <- as.character(mrca(node.tree)["Protorhinolophus_shanghuangensis", "Necromantis_fragmentum"])
node8.node <- as.character(mrca(node.tree)["Necromantis_fragmentum", "Necromantis_adichaster"])
node9.node <- as.character(mrca(node.tree)["Khonsunycteris_aegypticus", "Khoufechia_gunnelli"])
node10.node <- as.character(mrca(node.tree)["Khonsunycteris_aegypticus", "Witwatia_schlosseri"])
node11.node <- as.character(mrca(node.tree)["Witwatia_schlosseri", "Witwatia_sigei"])
node12.node <- as.character(mrca(node.tree)["Witwatia_sigei", "Witwatia_eremicus"])
node13.node <- as.character(mrca(node.tree)["Khoufechia_gunnelli", "Pseudorhinolophus_africanum"])
node14.node <- as.character(mrca(node.tree)["Khoufechia_gunnelli", "Australonycteris_clarkae"])
node15.node <- as.character(mrca(node.tree)["Pseudorhinolophus_africanum", "Palaeochiropteryx_sambuceus"])
node16.node <- as.character(mrca(node.tree)["Pseudorhinolophus_africanum", "Vespertiliavus_wingei"])
node17.node <- as.character(mrca(node.tree)["Vespertiliavus_wingei", "Chambinycteris_pusilli"])
node18.node <- as.character(mrca(node.tree)["Chambinycteris_pusilli", "Pseudovespertiliavus_parva"])
node19.node <- as.character(mrca(node.tree)["Pseudovespertiliavus_parva", "Vespertiliavus_aenigma"])
node20.node <- as.character(mrca(node.tree)["Vespertiliavus_aenigma", "Vespertiliavus_kasserinensis"])
node21.node <- as.character(mrca(node.tree)["Palaeochiropteryx_sambuceus", "Rhinonicteris_aurantia"])
node22.node <- as.character(mrca(node.tree)["Palaeochiropteryx_sambuceus", "Philisis_sphingis"])
node23.node <- as.character(mrca(node.tree)["Palaeochiropteryx_sambuceus", "Jaegeria_cambayensis"])
node24.node <- as.character(mrca(node.tree)["Palaeochiropteryx_sambuceus", "Icaronycteris_sigei"])
node25.node <- as.character(mrca(node.tree)["Jaegeria_cambayensis", "Archaeonycteris_pollex"])
node26.node <- as.character(mrca(node.tree)["Archaeonycteris_pollex", "Archaeonycteris_trigonodon"])
node27.node <- as.character(mrca(node.tree)["Philisis_sphingis", "Premonycteris_vesper"])
node28.node <- as.character(mrca(node.tree)["Philisis_sphingis", "Palaeochiropteryx_spiegeli"])
node29.node <- as.character(mrca(node.tree)["Philisis_sphingis", "Dizzya_exsultans"])
node30.node <- as.character(mrca(node.tree)["Palaeochiropteryx_spiegeli", "Lapichiropteryx_xiei"])
node31.node <- as.character(mrca(node.tree)["Palaeochiropteryx_spiegeli", "Palaeochiropteryx_tupaiodon"])
node32.node <- as.character(mrca(node.tree)["Lapichiropteryx_xiei", "Hassianycteris_magna"])
node33.node <- as.character(mrca(node.tree)["Hassianycteris_magna", "Hassianycteris_messelensis"])
node34.node <- as.character(mrca(node.tree)["Premonycteris_vesper", "Palaeophyllophora_tunisiensis"])
node35.node <- as.character(mrca(node.tree)["Palaeophyllophora_tunisiensis", "Protonycteris_gunnelli"])
node36.node <- as.character(mrca(node.tree)["Palaeophyllophora_tunisiensis", "Archaeonycteris_praecursor"])
node37.node <- as.character(mrca(node.tree)["Archaeonycteris_praecursor", "Honrovits_tsuwape"])
node38.node <- as.character(mrca(node.tree)["Archaeonycteris_praecursor", "Eppsinycteris_anglica"])
node39.node <- as.character(mrca(node.tree)["Eppsinycteris_anglica", "Marnenycteris_michauxi"])
node40.node <- as.character(mrca(node.tree)["Honrovits_tsuwape", "Ageina_tobieni"])
node41.node <- as.character(mrca(node.tree)["Ageina_tobieni", "Onychonycteris_finneyi"])
node42.node <- as.character(mrca(node.tree)["Protonycteris_gunnelli", "Archaeonycteris_storchi"])
node43.node <- as.character(mrca(node.tree)["Archaeonycteris_storchi", "Icaronycteris_menui"])
node44.node <- as.character(mrca(node.tree)["Archaeonycteris_storchi", "Archaeonycteris_brailloni"])
node45.node <- as.character(mrca(node.tree)["Icaronycteris_menui", "Xylonycteris_stenodon"])
node46.node <- as.character(mrca(node.tree)["Xylonycteris_stenodon", "Icaronycteris_index"])
node47.node <- as.character(mrca(node.tree)["Icaronycteris_index", "Icaronycteris_gunnelli"])
node48.node <- as.character(mrca(node.tree)["Rhinonicteris_aurantia", "Microchiropteryx_folieae"])
node49.node <- as.character(mrca(node.tree)["Rhinonicteris_aurantia", "Rhinopoma_hardwickii"])
node50.node <- as.character(mrca(node.tree)["Rhinonicteris_aurantia", "Hipposideros_commersoni"])
node51.node <- as.character(mrca(node.tree)["Hipposideros_commersoni", "Rhinolophus_ferrumequinum"])
node52.node <- as.character(mrca(node.tree)["Rhinopoma_hardwickii", "Craseonycteris_thonglongyai"])
node53.node <- as.character(mrca(node.tree)["Craseonycteris_thonglongyai", "Megaderma_lyra"])
node54.node <- as.character(mrca(node.tree)["Megaderma_lyra", "Saharaderma_pseudovampyrus"])
node55.node <- as.character(mrca(node.tree)["Microchiropteryx_folieae", "Mystacina_tuberculata"])
node56.node <- as.character(mrca(node.tree)["Microchiropteryx_folieae", "Myzopoda_aurita"])
node57.node <- as.character(mrca(node.tree)["Myzopoda_aurita", "Natalus_stramineus"])
node58.node <- as.character(mrca(node.tree)["Myzopoda_aurita", "Phasmatonycteris_butleri"])
node59.node <- as.character(mrca(node.tree)["Phasmatonycteris_butleri", "Phasmatonycteris_phiomensis"])
node60.node <- as.character(mrca(node.tree)["Natalus_stramineus", "Stehlinia_minor"])
node61.node <- as.character(mrca(node.tree)["Stehlinia_minor", "Tadarida_brasiliensis"])
node62.node <- as.character(mrca(node.tree)["Tadarida_brasiliensis", "Miniopterus_schreibersii"])
node63.node <- as.character(mrca(node.tree)["Tadarida_brasiliensis", "Cuvierimops_parisiensis"])
node64.node <- as.character(mrca(node.tree)["Miniopterus_schreibersii", "Myotis_lucifugus"])
node65.node <- as.character(mrca(node.tree)["Miniopterus_schreibersii", "Tachypteron_franzeni"])
node66.node <- as.character(mrca(node.tree)["Myotis_lucifugus", "Cistugo_lesueuri"])
node67.node <- as.character(mrca(node.tree)["Cistugo_lesueuri", "Chadronycteris_rabenae"])
node68.node <- as.character(mrca(node.tree)["Mystacina_tuberculata", "Carcinipteryx_maximinensis"])
node69.node <- as.character(mrca(node.tree)["Mystacina_tuberculata", "Macrotus_waterhousii"])
node70.node <- as.character(mrca(node.tree)["Macrotus_waterhousii", "Thyroptera_tricolor"])
node71.node <- as.character(mrca(node.tree)["Macrotus_waterhousii", "Pteronotus_parnellii"])
node72.node <- as.character(mrca(node.tree)["Thyroptera_tricolor", "Furipterus_horrens"])
node73.node <- as.character(mrca(node.tree)["Furipterus_horrens", "Noctilio_leporinus"])
node74.node <- as.character(mrca(node.tree)["Carcinipteryx_maximinensis", "Carcinipteryx_trassounius"])
node75.node <- as.character(mrca(node.tree)["Carcinipteryx_maximinensis", "Carcinipteryx_liaudae"])
node76.node <- as.character(mrca(node.tree)["Carcinipteryx_trassounius", "Nycteris_thebaica"])
node77.node <- as.character(mrca(node.tree)["Nycteris_thebaica", "Mixopteryx_weithoferi"])
node78.node <- as.character(mrca(node.tree)["Nycteris_thebaica", "Saccopteryx_bilineata"])
node79.node <- as.character(mrca(node.tree)["Mixopteryx_weithoferi", "Mixopteryx_perrierensis"])
node80.node <- as.character(mrca(node.tree)["Mixopteryx_perrierensis", "Mixopteryx_dubia"])

node.ages <- branching.times(node.tree)
b <- node.tree$root.time - node.ages[[1]]
node.ages <- node.ages + b

node1.ages <- c(node1.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node1.node)])
node2.ages <- c(node2.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node2.node)])
node3.ages <- c(node3.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node3.node)])
node4.ages <- c(node4.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node4.node)])
node5.ages <- c(node5.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node5.node)])
node6.ages <- c(node6.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node6.node)])
node7.ages <- c(node7.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node7.node)])
node8.ages <- c(node8.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node8.node)])
node9.ages <- c(node9.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node9.node)])
node10.ages <- c(node10.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node10.node)])
node11.ages <- c(node11.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node11.node)])
node12.ages <- c(node12.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node12.node)])
node13.ages <- c(node13.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node13.node)])
node14.ages <- c(node14.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node14.node)])
node15.ages <- c(node15.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node15.node)])
node16.ages <- c(node16.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node16.node)])
node17.ages <- c(node17.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node17.node)])
node18.ages <- c(node18.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node18.node)])
node19.ages <- c(node19.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node19.node)])
node20.ages <- c(node20.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node20.node)])
node21.ages <- c(node21.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node21.node)])
node22.ages <- c(node22.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node22.node)])
node23.ages <- c(node23.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node23.node)])
node24.ages <- c(node24.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node24.node)])
node25.ages <- c(node25.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node25.node)])
node26.ages <- c(node26.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node26.node)])
node27.ages <- c(node27.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node27.node)])
node28.ages <- c(node28.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node28.node)])
node29.ages <- c(node29.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node29.node)])
node30.ages <- c(node30.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node30.node)])
node31.ages <- c(node31.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node31.node)])
node32.ages <- c(node32.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node32.node)])
node33.ages <- c(node33.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node33.node)])
node34.ages <- c(node34.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node34.node)])
node35.ages <- c(node35.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node35.node)])
node36.ages <- c(node36.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node36.node)])
node37.ages <- c(node37.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node37.node)])
node38.ages <- c(node38.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node38.node)])
node39.ages <- c(node39.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node39.node)])
node40.ages <- c(node40.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node40.node)])
node41.ages <- c(node41.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node41.node)])
node42.ages <- c(node42.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node42.node)])
node43.ages <- c(node43.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node43.node)])
node44.ages <- c(node44.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node44.node)])
node45.ages <- c(node45.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node45.node)])
node46.ages <- c(node46.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node46.node)])
node47.ages <- c(node47.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node47.node)])
node48.ages <- c(node48.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node48.node)])
node49.ages <- c(node49.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node49.node)])
node50.ages <- c(node50.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node50.node)])
node51.ages <- c(node51.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node51.node)])
node52.ages <- c(node52.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node52.node)])
node53.ages <- c(node53.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node53.node)])
node54.ages <- c(node54.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node54.node)])
node55.ages <- c(node55.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node55.node)])
node56.ages <- c(node56.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node56.node)])
node57.ages <- c(node57.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node57.node)])
node58.ages <- c(node58.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node58.node)])
node59.ages <- c(node59.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node59.node)])
node60.ages <- c(node60.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node60.node)])
node61.ages <- c(node61.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node61.node)])
node62.ages <- c(node62.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node62.node)])
node63.ages <- c(node63.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node63.node)])
node64.ages <- c(node64.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node64.node)])
node65.ages <- c(node65.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node65.node)])
node66.ages <- c(node66.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node66.node)])
node67.ages <- c(node67.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node67.node)])
node68.ages <- c(node68.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node68.node)])
node69.ages <- c(node69.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node69.node)])
node70.ages <- c(node70.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node70.node)])
node71.ages <- c(node71.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node71.node)])
node72.ages <- c(node72.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node72.node)])
node73.ages <- c(node73.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node73.node)])
node74.ages <- c(node74.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node74.node)])
node75.ages <- c(node75.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node75.node)])
node76.ages <- c(node76.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node76.node)])
node77.ages <- c(node77.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node77.node)])
node78.ages <- c(node78.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node78.node)])
node79.ages <- c(node79.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node79.node)])
node80.ages <- c(node80.ages, unlist(node.ages)[which(names(unlist(node.ages)) == node80.node)])
cat(i, " ")
}
#the results are there, but now you actually need to see them! they will all be assigned to an object called 'output'. once again, replace my
#nodes with yours. 
all.ages <- rbind(
  node1.ages, node2.ages, node3.ages, node4.ages, node5.ages, node6.ages, node7.ages, node8.ages,
  node9.ages, node10.ages, node11.ages, node12.ages, node13.ages, node14.ages, node15.ages, node16.ages,
  node17.ages, node18.ages, node19.ages, node20.ages, node21.ages, node22.ages, node23.ages, node24.ages,
  node25.ages, node26.ages, node27.ages, node28.ages, node29.ages, node30.ages, node31.ages, node32.ages,
  node33.ages, node34.ages, node35.ages, node36.ages, node37.ages, node38.ages, node39.ages, node40.ages,
  node41.ages, node42.ages, node43.ages, node44.ages, node45.ages, node46.ages, node47.ages, node48.ages,
  node49.ages, node50.ages, node51.ages, node52.ages, node53.ages, node54.ages, node55.ages, node56.ages,
  node57.ages, node58.ages, node59.ages, node60.ages, node61.ages, node62.ages, node63.ages, node64.ages,
  node65.ages, node66.ages, node67.ages, node68.ages, node69.ages, node70.ages, node71.ages, node72.ages,
  node73.ages, node74.ages, node75.ages, node76.ages, node77.ages, node78.ages, node79.ages, node80.ages)


output <- all.ages
#you can save this as .txt file. 
write.table (output, "cal3/AnalysisAges.txt", sep=",", col.names=FALSE)

#or as .csv-file for Excel
write.csv(output,file="cal3/Ages.csv")

#now you want to calculate statistical values for your dates. 
#First of all, transpose you table for analysis:
toutput <- t(output)

#this writes some summary statistics in a .csv file for excel
summary <- summary(toutput)
write.csv(summary, file="cal3/AgesSummary.csv")

#this calculates standard deviations & exports those to a .csv file too
#ncol corresponds to the number of nodes you have. Replace with your number of nodes!
### did wrong originally
###re run to get agessd
set.seed(42)
m <- matrix (toutput,ncol=80)
M <- colSds(m)
write.csv(M, file="cal3/AgesSD.csv")

