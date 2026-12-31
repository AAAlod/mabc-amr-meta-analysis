source('common.R')
original=function(data,analysis_name,outcome)fit_binomial_multilevel_glmm(data,analysis_name,outcome,legacy_rule=TRUE)
stable_boundary=function(tt){
 if(length(tt)!=2 || !all(sapply(tt,function(z)!z$failed && all(grepl("boundary.*singular",z$convergence_messages)))))return(character())
 Reduce(intersect,lapply(tt,'[[','boundary_groups'))
}
d=rd('R2_input');stopifnot(!anyDuplicated(d$Endpoint_ID))
o=filter(d,Analysis_Level=='overall')
dr=c("AMK","D14","FOX","IPM","LZD","CIP","MXF","DOX","MIN","SXT")
subs=c('abscessus','massiliense','bolletii')
a=setNames(lapply(dr,function(k)if(k=='D14')filter(o,Drug=='CLR',CLR_Reading_Group=='Extended_D14') else filter(o,Drug==k)),dr)
for(k in subs)a[[k]]=filter(d,Analysis_Level==k,Drug=='CLR',CLR_Reading_Group=='Extended_D14')
e=filter(o,Drug=='CLR',CLR_Reading_Group%in%c('Early_D3','Early_D4_D5','Early_window'))
early=function(x,sign=1){
 x$day=as.numeric(ifelse(x$Read_Day=='3-5',NA,x$Read_Day))
 if(any(duplicated(x$Cohort_ID)))print(x[x$Cohort_ID%in%x$Cohort_ID[duplicated(x$Cohort_ID)],c('Endpoint_ID','Cohort_ID','day')])
 x |> arrange(sign*day,Endpoint_ID) |> distinct(Cohort_ID,.keep_all=T)
}
wr(bind_rows(lapply(subs,function(n){b=a[[n]];data.frame(id=b$Endpoint_ID,level=n,match=strict_reliable_subspecies_id(b$Subspecies_identification_method),method=b$Subspecies_identification_method)})),'id_check')
a$Early=early(e,-1);a$First=early(e);a$Strict=early(filter(e,Read_Day=='3'))
pairs=inner_join(a$Early,a$D14,by=c('Canonical_Study_ID','Cohort_ID','N','Analysis_Level'),suffix=c('_early','_late')) |> transmute(Canonical_Study_ID,Cohort_ID,Endpoint_ID_early,Endpoint_ID_late,N,R_early,R_late,delta_pp=100*(R_late-R_early)/N,check='Aggregate comparison by cohort and denominator')
wr(pairs,'paired_candidates')
results=list();rowlog=list();err=list();diagnostics=list()

runfit=function(x,n,ev='R',fun=fit_binomial_multilevel_glmm){
 tryCatch({
 z=fun(x,n,outcomes[[ev]]);ids=attr(z,'data')$Endpoint_ID
 stopifnot(nrow(z)==1,setequal(ids,intersect(ids,x$Endpoint_ID)))
 for(stage in names(attr(z,'attempts'))){
  batch=attr(z,'attempts')[[stage]]
  for(opt in names(batch)){
   v=batch[[opt]]
   diagnostics[[length(diagnostics)+1]]<<-data.frame(key=n,stage=stage,optimizer=opt,failed=v$failed,singular=v$singular,boundary=paste(v$boundary_groups,collapse=' '),messages=paste(c(v$convergence_messages,v$warnings),collapse=' | '))
  }
 }
 rowlog[[n]]<<-data.frame(key=n,id=x$Endpoint_ID,fitted=as.integer(x$Endpoint_ID%in%ids))
 results[[n]]<<-data.frame(key=n,eligible=nrow(x),eligibleN=sum(x$N),as.data.frame(z)[c('n_independent_studies','n_related_report_clusters',cols,'Tau2_total','Tau2_related_report','Tau2_cohort','Model','Warnings')])
 cat(n,nrow(x),length(ids),round(100*z$Pooled_estimate,2),'\n')
 ids},error=function(e){err[[n]]<<-conditionMessage(e);message(n,': ',conditionMessage(e));NULL})
}
for(k in names(a))runfit(a[[k]],k)
for(k in subs)runfit(filter(a[[k]],strict_reliable_subspecies_id(Subspecies_identification_method)),paste0('ID_',k))
for(k in c('FOX','IPM','LZD')){
 b=filter(a[[k]],Complete==1);stopifnot(all(b$S+b$I+b$R==b$N))
 ids=lapply(names(outcomes),function(o)runfit(b,paste0('full_',k,'_',o),o))
 if(any(lengths(ids)<nrow(b))) b=one_per_report_cluster_data(b)
 eq=lapply(names(outcomes),function(o)runfit(b,paste0(k,'_',o),o))
 stopifnot(all(sapply(eq,setequal,b$Endpoint_ID)))
 runfit(filter(a[[k]],Origin!='graph'),paste0('noGraph_',k))
 runfit(filter(a[[k]],Complete==1|Origin=='graph'),paste0('graph_',k,'_R'))
}
flushout=function(){
 wr(bind_rows(results),'estimates');wr(bind_rows(rowlog),'model_ids')
 writeLines(if(length(err))paste(names(err),unlist(err)) else 'OK','exceptions.txt')
}
flushout()
for(k in c(dr,subs,'Early')){
 x=a[[k]]
 runfit(x,paste0('legacy_',k),'R',original)
 s=filter(x,!is.na(Site),Site!='Shanghai Zhongshan')
 if(n_distinct(s$Canonical_Study_ID)>=5 && n_distinct(s$Site)>=2){
 runfit(s,paste0('same_',k))
 # Compare a site intercept in place of the report cluster, keeping the cohort
 v=s;v$Related_Report_Cluster_ID=v$Site
 runfit(v,paste0('site_',k))
 }
 if(any(x$Serial_isolates_allowed=='Yes',na.rm=T))runfit(filter(x,is.na(Serial_isolates_allowed)|Serial_isolates_allowed!='Yes'),paste0('noSerial_',k))
 if(sum(x$Serial_isolates_allowed=='No',na.rm=T)>=5)runfit(filter(x,Serial_isolates_allowed=='No'),paste0('serialNo_',k))
}
for(g in unique(a$bolletii$Canonical_Study_ID))runfit(filter(a$bolletii,Canonical_Study_ID!=g),paste0('omit_',g))
flushout()

dm=function(x,k){
 b=one_per_report_cluster_data(filter(x,Complete==1))
 y=as.matrix(b[,c('S','I','R')]);nt=rowSums(y)
 f=function(u){al=exp(u);v=sum(al)
 -(sum(lgamma(sweep(y,2,al,'+')))-nrow(y)*sum(lgamma(al))+length(nt)*lgamma(v)-sum(lgamma(v+nt)))}
 pv=colMeans(y/nt)
 fits=lapply(c(.5,3,20),function(z) optim(log(pv*z),f,method='L-BFGS-B',lower=-12,upper=9,hessian=T,control=list(factr=1e5,ndeps=rep(1e-5,3),maxit=3000)))
 print(list(k,sapply(fits,'[[','value')))
 fits=lapply(fits,function(z) optim(z$par,f,method='BFGS',hessian=T,control=list(ndeps=rep(1e-5,3),reltol=1e-14,maxit=5000)))
 print(list(k,sapply(fits,'[[','value')))
 best=fits[[which.min(sapply(fits,'[[','value'))]]
 stopifnot(all(abs(best$par)<8),all(sapply(fits,'[[','convergence')==0),diff(range(sapply(fits,'[[','value')))<1e-4,min(eigen(best$hessian)$values)>0)
 u=best$par;pr=exp(u)/sum(exp(u));V=solve(best$hessian)
 wr(b['Endpoint_ID'],paste0('dm_',k))
 for(q in names(outcomes))runfit(b,paste0('matched_',k,'_',q),q)
 bind_rows(lapply(c('S','I','R','NS'),function(l){
  v=as.numeric(colnames(y)%in%if(l=='NS')c('I','R') else l)
  m=sum(pr*v);grad=pr*(v-m)/(m*(1-m))
  ci=plogis(qlogis(m)+c(-1,1)*1.96*sqrt(drop(t(grad)%*%V%*%grad)))
  data.frame(drug=k,event=l,k=nrow(b),N=sum(nt),mean=m,lower=ci[1],upper=ci[2],concentration=sum(exp(u)))
 }))
}
wr(bind_rows(lapply(c('FOX','IPM','LZD'),function(k)dm(a[[k]],k))),'multinomial')
for(k in c(dr,subs,'Early')){
 x=a[[k]]
 pp=rd('pairs_check');for(k2 in c(list(c(82,53),c(110,139),c(149,199),c(98,113)),lapply(seq_len(nrow(pp)),function(j)c(pp$first[j],pp$second[j])))){
 idx=which(sapply(strsplit(as.character(x$Report_link)," "),function(z)any(z%in%k2)))
 if(length(unique(x$Canonical_Study_ID[idx]))<2)next
 keep=x$Canonical_Study_ID[idx[which.max(x$N[idx])]]
 runfit(x[!seq_len(nrow(x))%in%idx|x$Canonical_Study_ID==keep,],paste0('overlap_',k,'_',paste(k2,collapse='_')))
 }
}
flushout()

fr=rd('candidate_results')
for(k in c(dr,subs,'Early')){
 x=a[[k]]
 for(h in c(27,60,96,105,145,168,203,38,52,119,153,125,186,66,33,56,174,93,191,200,78,157,187,36,204,22,179)){
  f=grepl(paste0('(^| )',h,'( |$)'),x$Report_link)
  if(any(f))runfit(x[!f,],paste0('drop',h,'_',k))
 }
 runfit(one_per_report_cluster_data(x),paste0('oneRF_',k))
 if(k%in%c(subs,'D14'))runfit(filter(x,!Origin%in%c('conditional','subset')),paste0('restrictedTime_',k))
 if(any(x$N<5))runfit(filter(x,N>=5),paste0('n5_',k))
 if(any(x$Year<2013))runfit(filter(x,Year>=2013),paste0('since2013_',k))
 if(any(x$Origin%in%c('graph','distribution')))runfit(filter(x,!Origin%in%c('graph','distribution')),paste0('noDerived_',k))
 for(h in c(27,119,157,52,22,101)){
  y=fr[which(fr$Report_link==h & fr$Analysis_included==0),]
  if(h==52)y=filter(y,Endpoint_ID=='META-1609')
  if(h==187)y=filter(y,Endpoint_ID!='META-2453')
  if(h==22)y=filter(y,Endpoint_ID=='META-1814')
  if(h==101)y=filter(y,Endpoint_ID=='META-1848')
  lev=if(k%in%subs) k else 'overall'
  y=filter(y,Analysis_Level==lev)
  if(k=='Early') y=filter(y,Drug=='CLR',grepl('^Early',CLR_Reading_Group)) else if(k%in%c(subs,'D14')) y=filter(y,Drug=='CLR',CLR_Reading_Group=='Extended_D14') else y=filter(y,Drug==k)
  if(nrow(y)>0)runfit(bind_rows(x,y),paste0('add',h,'_',k))
 }
}
alt=rd('Alternative_counts')
alternative=function(label){
 z=alt[alt$key==label,]
 stopifnot(nrow(z)==1)
 b=fr[fr$Endpoint_ID==z$id,]
 stopifnot(nrow(b)==1,b$R==z$oldR,b$N==z$oldN)
 b$R=z$R
 b$N=z$N
 if(!is.na(z$S))b$S=z$S
 if(!is.na(z$I))b$I=z$I
 b
}
for(n in grep('^(text|alternative93)',alt$key,value=TRUE)){
 k=sub('.*_','',n)
 b=alternative(n)
 x=a[[k]]
 ix=which(x$Endpoint_ID==b$Endpoint_ID)
 stopifnot(length(ix)==1)
 x$R[ix]=b$R
 runfit(x,n)
}
for(k in c('abscessus','massiliense','D14')){
 i=switch(k,abscessus=2295,massiliense=2315,D14=2703)
 b=filter(fr,Endpoint_ID==sprintf("META-%04d",i))
 stopifnot(nrow(b)==1,!b$Endpoint_ID%in%a[[k]]$Endpoint_ID)
 runfit(bind_rows(a[[k]],b),paste0('subset75_',k))
 if(k=='D14'){
  b=alternative('cumulative75_D14')
  runfit(bind_rows(a[[k]],b),'cumulative75_D14')
 }
}
runfit(filter(a$SXT,Endpoint_ID!='META-0205'),'without189_SXT')
for(i in c(1407)){
 key=if(i==1407)'Early' else 'IPM'
 y=fr[fr$Endpoint_ID==sprintf("META-%04d",i),]
 runfit(bind_rows(a[[key]],y),paste0('candidate',i,'_',key))
}
for(k in c("Early","D14")){
 v=a[[k]]
 runfit(filter(v,!Report_link%in%c("38","39","81","87","166","37","114")),paste0('timeStress_',k))
}
for(n in grep('^late46_',alt$key,value=TRUE)){
 b=alternative(n);b$Read_Day="14";b$CLR_Reading_Group="Extended_D14"
 runfit(bind_rows(a$D14,b),n)
}
x=alternative('alternative182_Early')
runfit(bind_rows(a$Early,x),'alternative182_Early')
for(k in c(dr,'Early')){
 x=a[[k]]
 for(pair in list(c(144,162))){
  y=filter(fr,Report_link==pair[2])
  if(k=='Early')y=filter(y,Drug=='CLR',grepl('^Early',CLR_Reading_Group)) else if(k=='D14') y=filter(y,Drug=='CLR',CLR_Reading_Group=='Extended_D14') else y=filter(y,Drug==k)
  if(nrow(y)>0&&any(x$Report_link==pair[1],na.rm=T)&&!any(y$Endpoint_ID%in%x$Endpoint_ID))runfit(bind_rows(x,y),paste0('both',pair[2],'_',k))
 }
}
flushout()
for(k in c(dr,'Early','Strict',subs)){
 x=a[[k]]
 keep=filter(x,!Report_link%in%c('27','60','85','86','96','105','119','129','145','157','168','203'))
 if(nrow(keep)<nrow(x))runfit(keep,paste0('omit12_',k))
}
source('decisions.R')
for(k in c('Early','D14')){
 x=a[[k]]
 for(g in c('27','60','96')){
 v=filter(fr,Report_link==g,Analysis_included==1,Drug=='CLR',Analysis_Level=='overall',CLR_Reading_Group=='Unspecified')
 stopifnot(nrow(v)==1)
 runfit(bind_rows(x,v),paste0('assign',g,'_',k))
 }
}
x=a$IPM
x$R[x$Endpoint_ID=='META-2580']=alternative('subgroup78_IPM_R')$R
runfit(x,'subgroup78_IPM')
x$S[x$Endpoint_ID=='META-2580']=alternative('subgroup78_IPM_R')$S
x$I[x$Endpoint_ID=='META-2580']=alternative('subgroup78_IPM_R')$I
for(q in names(outcomes))runfit(filter(x,Complete==1),paste0('subgroup78_IPM_',q),q)
runfit(bind_rows(a$Strict,filter(a$Early,Report_link=='119')),'R1day119_Strict')
for(k in dr){
 x=a[[k]]
 if(any(x$Report_link=='96',na.rm=TRUE)){
   row=alternative(paste0('subset96_',k))
   stopifnot(nrow(row)==1)
   x$N[which(x$Report_link=='96')]=row$N
   x$R[which(x$Report_link=='96')]=row$R
   runfit(x,paste0('subset96_',k))
 }
}
for(k in c('MXF','CIP')){
 n=paste0('cutoffInclusive105_',k)
 runfit(bind_rows(a[[k]],alternative(n)),n)
}
for(k in c('FOX','IPM','LZD')){
 for(o in names(outcomes))runfit(filter(a[[k]],Complete==1,!Report_link%in%c('119')),paste0('noResidual_',k,'_',o),o)
}
flushout()
for(n in grep('^test92_',alt$key,value=TRUE))runfit(bind_rows(a$D14,alternative(n)),n)
for(q in names(outcomes)){
 n=paste0('cat174_IPM_',q)
 runfit(bind_rows(filter(a$IPM,Complete==1),alternative(n)),n,q)
 runfit(one_per_report_cluster_data(filter(a$LZD,Complete==1 | Report_link=='204')),paste0('cat204_LZD_',q),q)
 runfit(filter(one_per_report_cluster_data(filter(a$LZD,Complete==1)),!Report_link%in%c('119')),paste0('sameNo119_LZD_',q),q)
}
for(k in c(dr,'Early','Strict',subs)){
 x=a[[k]]
 y=filter(x,!Origin%in%c('source_cutoff','graph','R1_timing_uncertain','surveillance','legacy_complement'),!Endpoint_ID%in%c('META-0331','META-1011'))
 if(nrow(y)<nrow(x))runfit(y,paste0('omitFlagged_',k))
}
flushout()
source('extended.R')
wr(bind_rows(diagnostics),'optimizer_checks')
writeLines(capture.output(sessionInfo()),'sessionInfo.txt')
