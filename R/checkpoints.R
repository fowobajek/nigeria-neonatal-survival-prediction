refit_hash <- function(x) {
 p<-tempfile(fileext='.rds');on.exit(unlink(p));saveRDS(x,p,version=2,compress=FALSE)
 unname(tools::md5sum(p))
}
validate_refit_checkpoint <- function(r,B) {
 r<-copy(as.data.table(r))
 if(!all(c('replicate','estimate','error')%in%names(r)))stop('Missing checkpoint columns')
 if(!is.numeric(r$replicate)||!is.numeric(r$estimate)||anyNA(r$replicate)||
    any(r$replicate!=floor(r$replicate)|r$replicate<1|r$replicate>B)||anyDuplicated(r$replicate))stop('Invalid or duplicate bootstrap IDs')
 if(any(is.infinite(r$estimate)))stop('Infinite checkpoint estimates')
 r[,replicate:=as.integer(replicate)];r[,error:=as.character(error)];setorder(r,replicate);r
}
refit_atomic_write <- function(path,writer) {
 tmp<-tempfile(pattern='.refit_',tmpdir=dirname(path));on.exit(unlink(tmp))
 writer(tmp)
 if(!file.rename(tmp,path))stop('Cannot atomically replace checkpoint: ',path)
 invisible(path)
}
ensemble_predict <- function(train,test,fit,predict,seeds=SEED+seq_len(N_SEEDS)) {
 total<-numeric(nrow(test));for(s in seeds)total<-total+predict(fit(train,s),test)/length(seeds);total
}
# Compare fitting settings, not console-formatted dput output or validation
# scores. CSV round trips can change integer storage and numeric precision in
# diagnostic fields without changing the selected model.
ensemble_fit_signature <- function(configs,vars) {
 settings<-c('lr','l2','mu','rounds','h','drop')
 cfg<-lapply(configs[sort(names(configs))],function(x){
  x<-x[sort(intersect(names(x),settings))]
  lapply(x,as.numeric)
 })
 payload<-list(seed=as.numeric(SEED),variables=unique(vars),models=cfg)
 paste0('cohort-v3-20261119|fit-v2:',jsonlite::toJSON(payload,auto_unbox=TRUE,digits=NA))
}
run_neonatal_ensemble_refits <- function(d=NULL,cfg=NULL) {


 load_hazard_accelerator()
 if(is.null(d)){
  path<-file.path(BASE,'cache',paste0('neonatal_',PROFILE,'_analysis_snapshot.rds'))
  if(!file.exists(path))stop('Neonatal survival needs a new primary run to save a verified analysis snapshot before standalone refits. Legacy results cannot establish data provenance.')
  snapshot<-readRDS(path)
  if(!identical(snapshot$signature,neonatal_signature(snapshot$data,snapshot$config,snapshot$frame)))stop('Neonatal survival data/code specification changed; run the primary Neonatal survival pipeline before standalone refits.')
 }else{
  if(is.null(cfg))stop('Neonatal survival refits require the selected primary configurations')
  snapshot<-save_neonatal_snapshot(d,cfg)
 }
 neonatal_ensemble_refits(snapshot$data,snapshot$config,snapshot$frame,B=neonatal_refit_count())
}
