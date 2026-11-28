neonatal_refit_count <- function() if(PROFILE=='full')500L else 2L
neonatal_snapshot_columns <- function() unique(c('id','year','psu','strata','wt','y',
 'age_month','age_days','alive','b6','day_death','neonatal','postneo',TIMEVALID))
neonatal_signature <- function(d,cfg,frame) {
 cols<-neonatal_snapshot_columns()
 if(length(setdiff(cols,names(d))))stop('Neonatal survival snapshot is missing required fields')
 # Hash vectors, not data.table internal pointers or closure environments.
 vectors<-function(x)setNames(lapply(names(x),function(n)x[[n]]),names(x))
 methods<-c('survival_cohort','hazard_response','haz_init','haz_forward','haz_gradient',
  'haz_risk','haz_fit','haz_predict','censor_survival','ipcw_scores','fit_prep','bake',
  'weights_round','rescale_mult','wm','ensemble_predict','neonatal_ensemble_refits')
 versions<-vapply(c('data.table','Rcpp','RcppArmadillo'),function(p)
  if(requireNamespace(p,quietly=TRUE))as.character(utils::packageVersion(p))else 'unavailable',character(1))
 refit_hash(list(version=1L,data=vectors(d[,..cols]),frame=vectors(frame),
  config=ensemble_fit_signature(cfg,TIMEVALID),profile=PROFILE,seeds=SEED+seq_len(N_SEEDS),
  methods=lapply(setNames(methods,methods),function(n)deparse(get(n,mode='function'),control='keepInteger')),
  intervals=list(start=HAZ_START,end=HAZ_END,task=HAZ_TASK),R=R.version.string,
  packages=versions,RNG=RNGkind(),compiled_requested=Sys.getenv('ML_COMPILED_HAZARD','auto'),
  compiled_used=exists('hazard_epoch_cpp',mode='function'),
  compiled_source=unname(tools::md5sum(file.path(ROOT,'src','hazard_epoch.cpp')))))
}
save_neonatal_snapshot <- function(d,cfg) {
 cols<-neonatal_snapshot_columns();frame<-copy(survey_frame())[,.(year,psu,strata)]
 snapshot<-list(data=copy(d[,..cols]),config=cfg,frame=frame,
                signature=neonatal_signature(d,cfg,frame))
 path<-file.path(BASE,'cache',paste0('neonatal_',PROFILE,'_analysis_snapshot.rds'))
 refit_atomic_write(path,function(p)saveRDS(snapshot,p,version=2,compress=FALSE))
 write_csv(data.table(signature=snapshot$signature,profile=PROFILE,
  refit_replicates=neonatal_refit_count(),seeds=N_SEEDS,rows=nrow(d)),file.path(OUT,'neonatal','analysis_provenance.csv'))
 invisible(snapshot)
}
validate_neonatal_checkpoint <- function(r,B) {
 if(!'seeds'%in%names(r)||anyNA(r$seeds)||any(r$seeds!=N_SEEDS))stop('Checkpoint seed count differs')
 if(any(!is.finite(r$replicate)))stop('Non-finite bootstrap IDs')
 r<-validate_refit_checkpoint(r,B)
 if(any(is.finite(r$estimate)&!is.na(r$error)&nzchar(r$error)))stop('Finite estimate has a recorded failure')
 r
}
neonatal_archive <- function(files,reason) {
 files<-files[file.exists(files)];if(!length(files))return(invisible(NULL))
 root<-file.path(BASE,'output','superseded',PROFILE,'neonatal');dir.create(root,recursive=TRUE,showWarnings=FALSE)
 dest<-tempfile(pattern=paste0('ensemble_',format(Sys.time(),'%Y%m%dT%H%M%S'),'_'),tmpdir=root)
 if(!dir.create(dest))stop('Cannot create Neonatal survival archive')
 for(f in files)if(!file.rename(f,file.path(dest,basename(f))))stop('Cannot archive ',f)
 writeLines(reason,file.path(dest,'reason.txt'));log_msg('neonatal archived outputs to ',dest,': ',reason)
}
prepare_neonatal_checkpoint <- function(path,signature,B) {
 stamp<-paste0(path,'.signature')
 intervals<-file.path(dirname(path),paste0('Table_ensemble_refit_interval.',c('csv','html','tex')))
 empty<-data.table(replicate=integer(),estimate=numeric(),error=character(),seeds=integer())
 old<-if(file.exists(stamp))tryCatch(readLines(stamp,warn=FALSE),error=function(e)character())else character()
 r<-empty;reason<-NULL
 if(any(file.exists(c(path,stamp,intervals)))){
  if(!file.exists(path)||!identical(old,signature))reason<-'Missing or incompatible data/code provenance'
  else r<-tryCatch(validate_neonatal_checkpoint(fread(path,colClasses=list(integer=c('replicate','seeds'),numeric='estimate',character='error'),na.strings=c('NA','')),B),error=function(e){reason<<-conditionMessage(e);empty})
  if(!is.null(reason)){neonatal_archive(c(path,stamp,intervals),reason);r<-empty}
  else neonatal_archive(intervals,'Prior interval retained for audit; regenerate after validating requested replicates')
 }
 refit_atomic_write(stamp,function(p)writeLines(signature,p));r
}
neonatal_ensemble_refits <- function(d,cfg,frame,B=neonatal_refit_count(),cores=CORES) {
 stopifnot(length(B)==1L,is.finite(B),B>=1,B==floor(B),length(cores)==1L,is.finite(cores),cores>=1,cores==floor(cores))
 # Use the exact frame saved with the primary fits, even if a shared cache changed.
 had_frame<-exists('DHS_PSU_FRAME',envir=.GlobalEnv,inherits=FALSE)
 old_frame<-if(had_frame)get('DHS_PSU_FRAME',envir=.GlobalEnv)else NULL
 old_threads<-data.table::getDTthreads()
 on.exit({data.table::setDTthreads(old_threads);if(had_frame)assign('DHS_PSU_FRAME',old_frame,envir=.GlobalEnv)else if(exists('DHS_PSU_FRAME',envir=.GlobalEnv,inherits=FALSE))rm('DHS_PSU_FRAME',envir=.GlobalEnv)},add=TRUE)
 assign('DHS_PSU_FRAME',copy(frame),envir=.GlobalEnv)
 signature<-neonatal_signature(d,cfg,frame);path<-file.path(OUT,'neonatal','ensemble_refit_bootstrap.csv')
 r<-prepare_neonatal_checkpoint(path,signature,B)
 train<-d[year<2024];test<-d[year==2024];todo<-setdiff(seq_len(B),r[is.finite(estimate),replicate])
 one<-function(b){
  data.table::setDTthreads(1);err<-NA_character_
  value<-tryCatch({
   a<-copy(train);t<-copy(test);a[,wt:=wt*rescale_mult(a,SEED+10000+b)];a<-a[wt>0]
   t[,wt:=wt*rescale_mult(t,SEED+20000+b)]
   p<-lapply(c('shared','separate'),function(label)ensemble_predict(a,t,
    function(x,s)haz_fit(x,TIMEVALID,cfg[[label]],label=='shared',seed=s),haz_predict))
   if(any(vapply(p,length,integer(1))!=nrow(t))||any(!is.finite(unlist(p)))||any(unlist(p)<0|unlist(p)>1))stop('Invalid ensemble predictions')
   v<-wm(ipcw_scores(t,p[[1]],a)-ipcw_scores(t,p[[2]],a),t$wt)
   if(!is.finite(v))stop('Non-finite bootstrap score');v
  },error=function(e){err<<-conditionMessage(e);NA_real_})
  data.table(replicate=b,estimate=value,error=err,seeds=N_SEEDS)
 }
 for(batch in split(todo,ceiling(seq_along(todo)/cores))){
  ans<-parallel::mclapply(batch,one,mc.cores=cores,mc.set.seed=FALSE)
  if(any(vapply(ans,inherits,logical(1),'try-error')))stop('Bootstrap worker failed; completed checkpoint batches are retained')
  r<-validate_neonatal_checkpoint(rbindlist(list(r[!replicate%in%batch],rbindlist(ans))),B)
  refit_atomic_write(path,function(p)fwrite(r,p,na='NA'))
  log_msg('neonatal ensemble refit ',max(batch),'/',B)
 }
 r<-validate_neonatal_checkpoint(r,B);good<-is.finite(r$estimate)
 if(!setequal(r$replicate,seq_len(B))||sum(good)<ceiling(.95*B))stop('Fewer than 95% successful complete Neonatal survival refits; failures are retried on restart')
 ci<-quantile(r$estimate[good],c(.025,.975))
 publication_table(data.table(lower=ci[1],upper=ci[2],successful=sum(good),failed=sum(!good),requested=B,seeds=N_SEEDS,hyperparameters_retuned=FALSE),
  'neonatal','Table_ensemble_refit_interval','Training and evaluation uncertainty for the seed ensemble',
  'Rescaled PSU bootstrap refits preprocessing and the fixed seed ensemble, including the development censoring distribution. Hyperparameters are fixed. This interval concerns the original shared-minus-separate IPCW Brier contrast, not the secondary recalibrated predictions.')
 invisible(r)
}
neonatal_calibration_model <- function(d,p,development) {
 # Fit only on historical validation outcomes. The target test is never used.
 keep<-d$neonatal==1|d$age_days>=28
 q<-copy(d[keep]);p<-p[keep]
 if(sum(q$y==1)<100||sum(q$y==0)<100)stop('Insufficient validation events for recalibration')
 g<-rep(max(censor_survival(development,28),1e-6),nrow(q));event<-q$neonatal==1
 g[event]<-pmax(censor_survival(development,q$day_death[event]),1e-6)
 q[,`:=`(lp=qlogis(clamp(p)),cw=wt/g)];q[,cw:=cw/mean(cw)]
 m<-glm(y~lp,data=q,weights=cw,family=quasibinomial())
 if(!isTRUE(m$converged)||any(!is.finite(coef(m))))stop('Historical recalibration did not converge')
 coef(m)
}
neonatal_recalibration_sensitivity <- function(d,cfg,preds) {
 earlier<-d[year<2018];validation<-d[year==2018];test<-d[year==2024]
 results<-list();coefficients<-list()
 for(label in names(preds)){
  p<-ensemble_predict(earlier,validation,function(x,s)haz_fit(x,TIMEVALID,cfg[[label]],label=='shared',seed=s),haz_predict)
  cf<-neonatal_calibration_model(validation,p,earlier)
  results[[label]]<-plogis(cf[1]+cf[2]*qlogis(clamp(preds[[label]])))
  coefficients[[label]]<-data.table(model=label,intercept=unname(cf[1]),slope=unname(cf[2]),calibration_year=2018)
 }
 publication_table(rbindlist(coefficients),'neonatal','Table_recalibration_coefficients','Historical validation recalibration',
  'Secondary analysis added after review. IPCW logistic recalibration uses 2018 predictions from pre-2018 training only. The same historical validation year selects hyperparameters. Coefficients are applied unchanged to the refitted 2024 ensemble; transport of this correction is not guaranteed.')
 performance<-data.table(model=names(results),IPCW_Brier=vapply(results,function(p)wm(ipcw_scores(test,p,d[year<2024]),test$wt),numeric(1)))
 publication_table(performance,'neonatal','Table_recalibrated_performance','Secondary recalibrated 2024 performance',
  '2024 outcomes were used only for evaluation. These estimates do not replace the original primary contrast. The primary training-refit interval does not cover recalibration uncertainty.')
 cc<-test$age_days>=28;review_report_predictions(test[cc],lapply(results,function(p)p[cc]),'neonatal','recalibrated_complete28_sensitivity')
 # Evaluation-only contrasts have their own intervals, not the primary CI.
 original_scores<-lapply(preds,function(p)ipcw_scores(test,p,d[year<2024]));recalibrated_scores<-lapply(results,function(p)ipcw_scores(test,p,d[year<2024]))
 score<-function(w){out<-numeric();for(label in names(preds))out[paste0(label,'_recalibrated_minus_original')]<-wm(recalibrated_scores[[label]]-original_scores[[label]],w);out['shared_minus_separate_recalibrated']<-wm(recalibrated_scores$shared-recalibrated_scores$separate,w);out}
 ci<-review_bootstrap('neonatal','recalibration_conditional',score(test$wt),function(b)score(test$wt*rescale_mult(test,SEED+700000L+b)),
  spec=list(data=review_vectors(test[,.(id,year,psu,strata,wt,y,age_days,neonatal,day_death)]),predictions=preds,recalibrated=results))
 publication_table(ci$intervals,'neonatal','Table_recalibration_conditional_contrasts','Secondary recalibration contrasts: evaluation uncertainty',
  'Intervals condition on the fitted nuisance models, historical calibration coefficients and development censoring distribution. Separate survival_sensitivities refits propagate their estimation uncertainty; no primary interval is reused.')
 invisible(results)
}
neonatal_scope_register <- function(recalibration_status='pending',recalibration_error=NA_character_) {
 modules<-data.table(module=c('Original neonatal contrast and 500 full-profile ensemble refits',
  'Complete-28-day calibration and subgroup reporting','Historical-only recalibration sensitivity',
  'Penalised-hazard and survival-boosting benchmarks','Postneonatal predictive validation and integrated survival Brier',
  'Recall-window, geographic and censoring-model sensitivities','Pregnancy and sibling extensions'),
  status=c('implemented','implemented',recalibration_status,rep('not_implemented',3),'separate_run_required'),
  detail=c('Primary inference conditional on selected hyperparameters','Original predictions retained',
   recalibration_error,rep('Required by the wider SAP; current run does not establish completion',3),
   'Existing outputs are not refreshed by run_neonatal; check extension timestamps and diagnostics'))
 if(exists('review_scope',mode='function'))for(j in seq_len(nrow(modules)))review_scope('neonatal',modules$module[j],modules$status[j],modules$detail[j])else write_csv(modules,file.path(OUT,'neonatal','implementation_scope.csv'))
 files<-list.files(file.path(OUT,'neonatal'),pattern='^(Table_(pregnancy|sibling|livebirth)|Figure_(pregnancy|sibling)).*\\.(csv|png|pdf)$',full.names=TRUE)
 write_csv(data.table(artifact=basename(files),modified_UTC=format(file.info(files)$mtime,tz='UTC',usetz=TRUE),
  refreshed_by_primary_run=rep(FALSE,length(files))),file.path(OUT,'neonatal','extension_artifact_manifest.csv'))
}
