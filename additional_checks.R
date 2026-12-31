# Additional sensitivity checks for Supplementary Table S16.
# From the repository root, run Rscript additional_checks.R results
args=commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1)
setwd(args[1])
stopifnot(file.exists('model_ids.csv'),file.exists('R2_input.csv'))
source('common.R')
stable_boundary=function(tt){
 if(length(tt)!=2 || !all(sapply(tt,function(z)!z$failed && all(grepl("boundary.*singular",z$convergence_messages)))))return(character())
 Reduce(intersect,lapply(tt,'[[','boundary_groups'))
}
d=rd("R2_input")
modelset=rd("model_ids")
probe=function(k,drop){
 ids=subset(modelset,key==k & fitted==1)$id
 x=d[d$Endpoint_ID%in%ids,]
 ii=which(x$Endpoint_ID%in%drop)
 stopifnot(nrow(x)==length(ids),length(ii)==1)
 res=fit_binomial_multilevel_glmm(x[-ii,],paste0('check_',k))
 data.frame(key=k,omitted=x$Endpoint_ID[ii],as.data.frame(res)[c('n_independent_studies',cols,'Model')])
}
ans=list()
for(k in c('FOX','IPM','AMK','CIP','LZD','DOX'))ans=c(ans,list(probe(k,sprintf('META-%04d',332:339))))
out=bind_rows(ans)
stopifnot(nrow(out)==6,all(is.finite(out$Pooled_estimate)))
write.csv(out,'additional_checks.csv',row.names=FALSE)
print(out[,c('key','omitted','k_endpoints','N_tested','Pooled_estimate')])
