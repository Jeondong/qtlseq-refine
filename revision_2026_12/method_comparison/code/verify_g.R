# Independent path through the official G and tricube functions, omitting the unused marker counts.
suppressPackageStartupMessages(library(QTLseqr))
scenario <- commandArgs(TRUE)[1]
d <- if (scenario=="low_depth") 15 else 40
p <- seq(5000,29995000,by=10000);idx <- findInterval(seq(1e6,29e6,by=1e5),p)+1
x <- matrix(readBin(file.path("work",paste0(scenario,".bin")),"integer",n=4000*6000,size=1,signed=FALSE),nrow=6000L)
out <- matrix(NA_real_,281,4000)
for(i in seq_len(4000)){
 a <- x[1:3000,i]; b <- x[3001:6000,i]
 g <- QTLseqr:::getG(d-a+.5,d-b+.5,a+.5,b+.5)
 out[,i] <- QTLseqr:::tricubeStat(p,g,windowSize=1e6)[idx]
}
stopifnot(all(is.finite(out)))
writeBin(as.double(out),file.path('work',paste0(scenario,'.check')),size=8,endian='little')
