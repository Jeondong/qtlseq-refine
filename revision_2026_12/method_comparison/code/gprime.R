suppressPackageStartupMessages(library(QTLseqr))
stopifnot(as.character(packageVersion("QTLseqr"))=="0.7.5.2")
arg <- commandArgs(TRUE)
scenario <- arg[1]; d <- if(scenario=="low_depth") 15 else 40
batch <- as.integer(arg[2]); bs <- 500L
file <- file.path("work",paste0(scenario,".bin"))
con <- file(file,"rb");invisible(seek(con,batch*bs*6000,origin="start"))
x <- matrix(readBin(con,"integer",n=bs*6000L,size=1,signed=FALSE),nrow=6000L);close(con)
p <- (0:2999+0.5)*10000
idx <- findInterval((0:280)*100000+1000000,p)+1
stopifnot(length(idx)==281, ncol(x)==bs)
ans <- matrix(NA_real_,nrow=281,ncol=bs)
for(i in seq_len(bs)){
 a <- x[1:3000,i]; b <- x[3001:6000,i]
 # Add 0.5 in all four cells of each contingency table so zero counts have finite logs.
 dat <- data.frame(CHROM='1',POS=p,AD_REF.LOW=d-a+.5, AD_REF.HIGH=d-b+.5, AD_ALT.LOW=a+.5,AD_ALT.HIGH=b+.5, deltaSNP=(b-a)/(d+1))
 z <- suppressMessages(QTLseqr::runGprimeAnalysis(dat,windowSize=1e6,outlierFilter='deltaSNP',filterThreshold=0.1))
 stopifnot(all(is.finite(z$Gprime)),all(z$POS==p),nrow(z)==3000)
 ans[,i] <- z$Gprime[idx]
 if(i==1 && batch==6)write.table(z,file.path("tables",paste0(scenario,"_QTLseqr_first.tsv")),row.names=FALSE,quote=FALSE,sep="\t")
 if(i%%100==0)cat(i,'\n')
}
writeBin(as.double(ans),file.path("work",paste0(scenario,".",batch,".gprime")),size=8,endian="little")
