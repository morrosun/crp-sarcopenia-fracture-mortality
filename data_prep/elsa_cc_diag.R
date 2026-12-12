suppressWarnings(suppressMessages(library(haven)))
p<-Sys.getenv("CRP_DATA_ROOT", unset = "_probe_data")
e<-new.env();load(file.path(p,"elsa.RData"),envir=e);el<-as.data.frame(e$elsa)
for(nm in names(el)){if(inherits(el[[nm]],"haven_labelled")){x<-el[[nm]];attributes(x)<-NULL;el[[nm]]<-x}}
w4<-el[el$wave==4,]
for(v in c("idauniqc","agey","ragender","raeducl","mweight","mbmi","gripsum","chr5sec","walkcomp","wspeed","smokev","drink","shlt","hibpe","diabe","arthre","stroke","adltot6","cogimp","fall","hip")){
  cat(v,": n nonNA =",sum(!is.na(w4[[v]])),"\n")
}
