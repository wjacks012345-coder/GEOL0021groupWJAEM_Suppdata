###### this is the one i used

#the first column holds the bin names, so row.names=1 turns it into row names (not a data column)

times.table <- read.csv("Cal3/Bat Taxa - inttimesjugg.csv", header=TRUE, row.names=1)
int.times <- as.data.frame(times.table)
colnames(int.times) <- c("start_time", "end_time")

#to check if it worked:

print(str(int.times))

#should give:
#'data.frame':   14 obs. of  2 variables:
# $ start_time: num  ...
# $ end_time  : num  ...

#read in 2nd file: the TAXA (one row per taxon, bin numbers of first and last appearance)

tax.table <- read.csv("Cal3/Bat Taxa - Cal3_bins.csv", header=TRUE, row.names=1)
taxon.times <- as.data.frame(tax.table)
colnames(taxon.times) <- c("first_int", "last_int")

#fix the three names that differ from the tree

fix <- c("Hipposideros_(Pseudorhinolophus)_africanum" = "Pseudorhinolophus_africanum",
         "Hipposideros_(Pseudorhinolophus)_schlosseri" = "Pseudorhinolophus_schlosseri",
         "Macronycteris_commersoni" = "Hipposideros_commersoni")
rn <- rownames(taxon.times)
rownames(taxon.times) <- ifelse(rn %in% names(fix), fix[rn], rn)

#to check if it worked:



#should give:
#'data.frame':   81 obs. of  2 variables:
# $ first_int: int  1 1 2 1 1 2 1 1 5 3 ...
# $ last_int : int  2 2 3 1 1 3 1 1 6 4 ...

#merge the two as a list

batData <- list(int.times = int.times, taxon.times = taxon.times)

#to check if it worked:

str(batData)
batData[[1]]
batData[[2]]

#checks before dating

all(int.times$start_time > int.times$end_time)   # TRUE
range(taxon.times)                               # within 1 and nrow(int.times)               # "OK"

#save as rdata object for reopening and using in cal3
cat(capture.output(print(batData), file="cal3/battimelist.txt"))

save(batData, file="Cal3/battimelist.rdata")