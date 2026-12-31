args=commandArgs(TRUE)
stopifnot(length(args)==1,file.exists(args[1]))
workbook=normalizePath(args[1])
stopifnot(requireNamespace("digest",quietly=TRUE))
{
 h=digest::digest(workbook,algo='sha256',file=TRUE)
 stopifnot(h==readLines("input.sha256",warn=FALSE)[1])
}
sheet=function(n)read.csv(paste0(n,'.csv'),colClasses='character',na.strings=c('','NA'),fileEncoding='UTF-8-BOM',check.names=FALSE)
stopifnot(nrow(sheet('R2_input'))>0,nrow(sheet('candidate_results'))>=nrow(sheet('R2_input')))
# Rebuild sampling midpoints from reported precision before fitting.
dates=sheet('dates')
edge=function(d,last){
 if(is.na(d) || d=="NR")return(NA_real_)
 x=as.Date(switch(as.character(nchar(d)), "4"=paste0(d,"-01-01"), "7"=paste0(d,"-01"), "10"=d, stop("Unexpected date")))
 y=as.integer(substr(d,1,4))
 jan=as.Date(paste0(y,"-01-01"))
 nxt=as.Date(paste0(y+1,"-01-01"))
 if(last)x=switch(as.character(nchar(d)), "4"=nxt, "7"=seq(x,by="month",length.out=2)[2], "10"=x+1)
 y+as.numeric(x-jan)/as.numeric(nxt-jan)
}
mid=round((vapply(dates$Sampling_start,edge,numeric(1),FALSE)+vapply(dates$Sampling_end,edge,numeric(1),TRUE))/2,7)
equal_numeric_vector=function(x,y)all(is.na(x)==is.na(y)) && all(abs(x-y)<1e-7,na.rm=TRUE)
stopifnot(!anyDuplicated(dates$Canonical_Study_ID),equal_numeric_vector(mid,suppressWarnings(as.numeric(dates$Sampling_midpoint))))
for(n in c("R2_input","candidate_results")){
 data0=read.csv(paste0(n,".csv"),na.strings=c("","NR","NA"))
 ix=match(data0$Canonical_Study_ID,dates$Canonical_Study_ID)
 expected=mid[ix]
 annual=which(data0$Report_link=='38' & grepl('year[0-9]{4}',data0$Cohort_ID))
 expected[annual]=as.numeric(substr(sub('.*year','',data0$Cohort_ID[annual]),1,4))+0.5
 stopifnot(!anyNA(ix),equal_numeric_vector(expected,as.numeric(data0$Sampling_midpoint)))
}
cat("Calendar midpoints verified against study dates.\n")
endpts=sheet('R2_input')
flags=sheet('eligibility')
z=match(flags$Endpoint_ID,endpts$Endpoint_ID)
i=match(endpts$Canonical_Study_ID[z],dates$Canonical_Study_ID)
stopifnot(!anyNA(z),!anyNA(i),!anyDuplicated(z),length(z)==nrow(endpts))
stopifnot(identical(flags$Version,dates$Guideline_version[i]),identical(flags$AST,dates$AST_method[i]),identical(flags$Criteria,dates$Interpretive_criteria[i]))
stopifnot(all(as.integer(flags$Recent)==ifelse(flags$CLSI=='1',as.integer(dates$Recent_CLSI_classification[i]),0)))
stopifnot(all((flags$Parenteral=='1')==(flags$AMK_class %in% 'R >=64')))
fl=sheet("study_flow")
f=setNames(as.integer(fl$Count),fl$Stage)
mp=sheet('mapping')
inc=mp[startsWith(mp$Review_status,'Included'),]
s0=sheet('sir_data')
stopifnot(all(with(s0,as.numeric(S)+as.numeric(I)+as.numeric(R)==as.numeric(N) & as.numeric(NS)==as.numeric(I)+as.numeric(R))))
f['screened']=f['identified']-f['duplicates']
f['sought']=f['screened']-f['screen_excluded']
f['assessed']=f['sought']-f['unavailable']
f['excluded']=sum(f[5:13])
f['included']=nrow(inc)
f['studies']=sum(dates$Review_status=='Included')
stopifnot(f['assessed']-f['excluded']==f['included'],nrow(sheet('jbi_data'))==f['studies'])
write.csv(data.frame(Stage=names(f),Count=unname(f)),'flow_counts.csv',row.names=FALSE)
source("models.R" ,encoding="UTF-8")
ref=sheet('reference')
obs=rd("estimates")
stopifnot(!anyDuplicated(obs$key),setequal(ref$key,obs$key),setequal(names(err),c('site_CIP','site_SXT')))
audit=sheet('audit')
stopifnot(!anyDuplicated(audit$Model),setequal(audit$Model,obs$key))
for(i in seq_len(nrow(audit))){
 z=rowlog[[audit$Model[i]]]
 for(j in 2:3){
  expected=audit[[j]][i]
  if(is.na(expected))expected=''
  stopifnot(identical(paste(z$id[z$fitted==3-j],collapse=' '),expected))
 }
}
stopifnot(setequal(d$Endpoint_ID,fr$Endpoint_ID[fr$Analysis_included==1]),all(d$R>=0 & d$R<=d$N & d$N>0))
stopifnot(identical(ref$Model,obs$Model[match(ref$key,obs$key)]))
for(nm in c('Tau2_related_report','Tau2_cohort'))stopifnot(equal_numeric_vector(as.numeric(ref[[nm]]),as.numeric(obs[[nm]][match(ref$key,obs$key)])))
cat("Membership and model structure verified.\n")
obs=obs[match(ref$key,obs$key),]
for(nm in c('eligible','eligibleN','n_related_report_clusters','Tau2_total','k_endpoints','n_independent_studies','N_tested','R_or_events','Pooled_estimate','CI_lower','CI_upper','PI_lower','PI_upper')){
 d=abs(as.numeric(ref[[nm]])-obs[[nm]])
 cat(nm,max(d),'\n')
 stopifnot(max(d)<1e-7)
}
cat("R2 estimates verified against Supplementary file 2\n")
paired_flags=sheet('paired_check')
stopifnot(identical(paired_flags$Endpoint_ID_early,pairs$Endpoint_ID_early),identical(paired_flags$Endpoint_ID_late,pairs$Endpoint_ID_late))

for(k in c(dr,subs,'Early')){
 b=a[[k]]
 stopifnot(!anyDuplicated(b$Cohort_ID))
}
for(j in c('multinomial','regression','composition_equal_N','transform')){

 old=sheet(paste0('expected_',j))
 cur=rd(j)
 stopifnot(nrow(cur)==nrow(old))
 for(col in names(cur)){
  if(is.numeric(cur[[col]]))stopifnot(max(abs(as.numeric(old[[col]])-cur[[col]]))<1e-7)
  else stopifnot(identical(as.character(old[[col]]),as.character(cur[[col]])))
 }
}
cat("All model and moderator checks passed. Run python summaries.py for descriptive checks.\n")
