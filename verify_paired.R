pairs=read.csv("paired_check.csv")
obs=read.csv("paired_summary.csv")
for (j in seq_len(nrow(obs))) {
 x=if (j==1) pairs else subset(pairs,Exclude_in_conditional_check==0)
 id=factor(x$Canonical_Study_ID,levels=unique(x$Canonical_Study_ID))
 ds=100*as.numeric(tapply(x$R_late-x$R_early,id,sum)/tapply(x$N,id,sum))
 ix=as.matrix(read.csv(paste0('sampling_',obs$subset[j],'.csv'),header=FALSE))+1L
 stopifnot(nrow(ix)==10000L,ncol(ix)==length(ds))
 b=apply(ix,1,function(ii)median(ds[ii]))
 val=round(c(median(ds),quantile(b,c(.025,.975),type=1)),2)
 stopifnot(all(val==unlist(obs[j,c('median_pp','lower','upper')])))
}
cat("Paired bootstrap verified in R.\n")
