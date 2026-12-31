ex=rd('eligibility')
for(k in c(dr,'Early','Strict',subs)){
 x=a[[k]]
 v=x
 v$Related_Report_Cluster_ID=ifelse(is.na(v$Site_cluster),v$Related_Report_Cluster_ID,paste0('site_',v$Site_cluster))
 if(any(!is.na(x$Site_cluster))){
 ids=runfit(v,paste0('hospital_',k))
 if(length(ids)>0 && length(ids)<nrow(x))runfit(filter(x,Endpoint_ID%in%ids),paste0('matchedSites_',k))
 }
 z=filter(x,Report_link=='38')
 if(nrow(z)>1){
 b=z[1,];b$N=sum(z$N);b$R=sum(z$R);b$Endpoint_ID=paste0('annual_',k)
 runfit(bind_rows(filter(x,Report_link!='38'),b),paste0('annual_',k))
 }
 if(k%in%dr && k!='D14'){
 z=filter(d,Report_link=='187',Drug==k)
 if(nrow(z)==2 && sum(z$N)==143 && !any(x$Report_link=='187')){
 b=z[1,];b$N=sum(z$N);b$R=sum(z$R);b$Endpoint_ID=paste0('combined187_',k)
 runfit(bind_rows(x,b),paste0('combined187_',k))
 }
 }
}
z=left_join(a$AMK,ex,by="Endpoint_ID")
runfit(filter(z,AMK_class%in%c('R >=64','Conflicting')),'includingConflicts_AMK')
runfit(filter(z,AMK_class%in%c('R >=64','Standard cited')),'includingStandard_AMK')
for(k in c('Early','Strict')){
 x=a[[k]]
 b=filter(fr,Endpoint_ID%in%c('META-1686','META-1152','META-1561'))
 for(j in seq_len(nrow(b)))runfit(bind_rows(x,b[j,]),paste0('include',b$Report_link[j],'_',k))
}
flushout()

