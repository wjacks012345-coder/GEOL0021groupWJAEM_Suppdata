#to make correct list with dates for cal 3 make two files in table format
#read in 1st file (see example files on Moodle for the correct formatting)
#(replace the "inttimesNeosuchia.txt" bit with your own file name

times.table <- read.csv("Cal3/Bat Taxa - Cal3_times.csv", header=TRUE, row.names=1)
int.times <- as.data.frame(times.table)
colnames(int.times) <- c("start_time", "end_time")

#to check if it worked:

str(int.times)

#should give: 
#'data.frame':   41 obs. of  2 variables:
# $ first_int: int  202 199 183 174 164 ...taax
# $ last_int  : int  199 183 174 164 157 ...

#read in 2nd file
#(replace the "taxtimesNeosuchia.txt" bit with your own file name

bins.table <- read.csv("Cal3/Bat Taxa - Cal3_bins.csv", header=TRUE, row.names=1)
taxon.times <- as.data.frame(bins.table)
colnames(taxon.times) <- c("first_int", "last_int")

#to check if it worked:

str(taxon.times) 

#should give:
#'data.frame':   106 obs. of  2 variables:
# $ first_int: int  32 34 36 28 39 24 20 24 6 6 ...
# $ last_int : int  32 34 41 28 41 24 20 24 7 7 ...

#merge the two as a list

chiropData <- list(int.times = int.times,taxon.times = taxon.times)

#to check if it worked:

str(chiropData)

#should give something like this: 
#List of 2
# $ int.times  :'data.frame':    41 obs. of  2 variables:
#  ..$ start_time: num [1:41] 202 199 183 174 164 ...
#  ..$ end_time  : num [1:41] 199 183 174 164 157 ...
# $ taxon.times:'data.frame':    106 obs. of  2 variables:
#  ..$ first_int: int [1:106] 32 34 36 28 39 24 20 24 6 6 ...
#  ..$ last_int : int [1:106] 32 34 41 28 41 24 20 24 7 7 ...

# also check to see lists again:

chiropData[[1]]
chiropData[[2]] 

#to export list as .txt: (might have to be reconverted to data frame though)

cat(capture.output(print(chiropData), file="cal3/battimelist.txt"))

#save as rdata object for reopening and using in cal3

save(batData, file="Cal3/battimelist.rdata")
