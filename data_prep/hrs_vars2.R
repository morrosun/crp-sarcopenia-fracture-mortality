e<-new.env();load(file.path(Sys.getenv("CRP_DATA_ROOT", unset = "_probe_data"), "hrs.RData",envir=e);hr<-as.data.frame(e$hrs)
hr$year<-2*hr$wave+1990
for(y in c(2006,2010,2014)){
  w<-hr[hr$year==y,]
  cat("year",y,"n=",nrow(w),"\n")
  for(v in c("ragey_e","lgrip","rgrip","gripcomp","chaira","walkcomp","walkra","mweight","height","hipe","fall","cogtot")){
    cat(" ",v,":",sum(!is.na(w[[v]]))," med=",round(median(w[[v]],na.rm=TRUE),2),"\n")
  }
}
