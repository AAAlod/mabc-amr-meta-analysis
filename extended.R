numeric_count=function(v){
 v[v %in% c('NR','Unclear','Not reported')]=NA
 as.numeric(v)
}
ex=rd('eligibility')
grp=c("AMK","FOX","IPM","LZD","D14")
for(k in grp){
 x=left_join(a[[k]],ex,by="Endpoint_ID")
 stopifnot(nrow(x)==nrow(a[[k]]),!anyNA(x$Peer))
 for(h in c('BMD','CLSI','Recent','Peer','Low',if(k=='AMK')'Parenteral')){
  y=x[x[[h]]==1,]
  if(n_distinct(y$Canonical_Study_ID)>=5)runfit(y,paste0(if(h=='Recent')'CLSI2018' else h,'_',k))
 }
}
for(k in c('LZD','MXF')){
 b=filter(fr,Report_link=='22',Drug==k)
 stopifnot(nrow(b)==1)
 runfit(bind_rows(a[[k]],b),paste0('old22_',k))
 if(k=='LZD'){b=alternative('graph22_LZD');runfit(bind_rows(a$LZD,b),'graph22_LZD')}
}
b=alternative('table22_Early')
runfit(bind_rows(a$Early,b),'table22_Early')
for(k in c('Early','D14',subs))runfit(filter(a[[k]],!(Report_link%in%c('37','39','75'))),paste0('withoutSpain3_',k))
flushout()
regs=list();sens=list()
for(k in grp){
 x=a[[k]]
 for(v in c('midpoint',if(k=='D14') 'composition')){
  x=a[[k]]
  x$mv=if(v=='midpoint')as.numeric(x$Sampling_midpoint) else 10*numeric_count(x$Subspecies_massiliense_N)/numeric_count(x$Subspecies_typed_N)
  y=filter(x,is.finite(mv));if(v=='composition') y=filter(y,mv>=0,mv<=10)
  if(n_distinct(y$Canonical_Study_ID)<10)next
  y$mv=y$mv-mean(y$mv)
  z=escalc(measure="PLO",xi=R,ni=N,data=y,add=.5,to='only0')
  z$obs=z$Endpoint_ID
  m=rma.mv(yi,vi,mods=~mv,random=list(~1|Related_Report_Cluster_ID,~1|obs),data=z,method="REML",test="t",dfs="residual")
  regs[[paste(k,v)]]=data.frame(key=k,moderator=v,k=nrow(y),studies=n_distinct(y$Canonical_Study_ID),beta=m$beta[2],lo=m$ci.lb[2],hi=m$ci.ub[2],p=m$pval[2],tau=sum(m$sigma2),records=paste(y$Endpoint_ID,collapse=' '))
 }
 for(u in c('PLO','PFT')){
  z=escalc(measure=u,xi=R,ni=N,data=x,add=.5,to='only0')
  z$obs=z$Endpoint_ID
  m=rma.mv(yi,vi,random=list(~1|Related_Report_Cluster_ID,~1|obs),data=z,method='REML')
  f=if(u=='PLO')plogis else function(a)transf.ipft.hm(a,targs=list(ni=z$N))
  v=f(c(m$beta[1],m$ci.lb[1],m$ci.ub[1]))
  sens[[paste(k,u)]]=data.frame(key=k,method=u,k=nrow(x),studies=n_distinct(x$Canonical_Study_ID),N=sum(x$N),estimate=v[1],lower=v[2],upper=v[3])
 }
}
reg=bind_rows(regs);reg$holm=p.adjust(reg$p,method='holm')
wr(reg,'regression');wr(bind_rows(sens),'transform')

stopifnot(sum(a$FOX$Endpoint_ID=='META-1607')==1)
flushout()
y=filter(a$D14,as.character(Subspecies_typed_N)==as.character(N))
y$mv=10*as.numeric(y$Subspecies_massiliense_N)/y$N
y=filter(y,is.finite(mv),mv>=0,mv<=10)
z=escalc(measure="PLO",xi=R,ni=N,data=y,add=.5,to='only0')
z$obs=z$Endpoint_ID
m=rma.mv(yi,vi,mods=~mv,random=list(~1|Related_Report_Cluster_ID,~1|obs),data=z,method="REML",test="t",dfs="residual")
wr(data.frame(k=nrow(y),studies=n_distinct(y$Canonical_Study_ID),beta=m$beta[2],lo=m$ci.lb[2],hi=m$ci.ub[2],p=m$pval[2],records=paste(y$Endpoint_ID,collapse=' ')),'composition_equal_N')