# Secondary, post-review analyses. Primary predictions and primary checkpoints
# are never replaced by this extension. All settings are frozen in development.
survival_sensitivity_predictions <- function(train,test,cfg,primary=NULL) {
 labels<-c('shared','separate');reduced<-setdiff(TIMEVALID,'v438')
 fit_predictions<-function(a,t,vars,label)ensemble_predict(a,t,
  function(x,s)haz_fit(x,vars,cfg[[label]],label=='shared',seed=s),haz_predict)
 if(is.null(primary))primary<-setNames(lapply(labels,function(k)fit_predictions(train,test,TIMEVALID,k)),labels)
 noheight<-setNames(lapply(labels,function(k)fit_predictions(train,test,reduced,k)),labels)
 earlier<-train[year<2018];validation<-train[year==2018]
 recalibrated<-list();coefficients<-list()
 for(k in labels){
  p<-fit_predictions(earlier,validation,TIMEVALID,k)
  cf<-neonatal_calibration_model(validation,p,earlier)
  recalibrated[[k]]<-plogis(cf[1]+cf[2]*qlogis(clamp(primary[[k]])))
  coefficients[[k]]<-cf
 }
 out<-list(original=primary,noheight=noheight,recalibrated=recalibrated)
 for(a in out)for(p in a)if(length(p)!=nrow(test)||any(!is.finite(p))||any(p<0|p>1))stop('Invalid survival sensitivity predictions')
 list(predictions=out,coefficients=coefficients)
}
survival_sensitivity_scores <- function(train,test,predictions) {
 s<-lapply(predictions,function(a)lapply(a,function(p)ipcw_scores(test,p,train)))
 out<-numeric()
 for(kind in c('noheight','recalibrated')){
  for(label in c('shared','separate'))out[paste(kind,label,'minus_original',sep='_')]<-
   wm(s[[kind]][[label]]-s$original[[label]],test$wt)
  out[paste0(kind,'_shared_minus_separate')]<-wm(s[[kind]]$shared-s[[kind]]$separate,test$wt)
 }
 out
}
run_survival_sensitivities_extension <- function() {
 sap<-'neonatal';module<-'No-height and recalibration training-refit uncertainty'
 path<-file.path(BASE,'cache',paste0('neonatal_',PROFILE,'_analysis_snapshot.rds'))
 if(!file.exists(path))stop('Run the adjusted Neonatal survival primary pipeline first: analysis snapshot missing')
 snapshot<-readRDS(path);load_hazard_accelerator()
 if(!identical(snapshot$signature,neonatal_signature(snapshot$data,snapshot$config,snapshot$frame)))
  stop('Neonatal survival primary data/code signature differs; rerun the adjusted primary Neonatal survival before this extension')
 d<-copy(snapshot$data);cfg<-snapshot$config;frame<-copy(snapshot$frame)
 had<-exists('DHS_PSU_FRAME',envir=.GlobalEnv,inherits=FALSE)
 old<-if(had)get('DHS_PSU_FRAME',envir=.GlobalEnv)else NULL
 on.exit({if(had)assign('DHS_PSU_FRAME',old,envir=.GlobalEnv)else rm('DHS_PSU_FRAME',envir=.GlobalEnv)},add=TRUE)
 assign('DHS_PSU_FRAME',frame,envir=.GlobalEnv)
 train<-d[year<2024];test<-d[year==2024]
 pp<-file.path(BASE,'cache',paste0('neonatal_',PROFILE,'_primary_predictions.rds'))
 if(!file.exists(pp))stop('Primary prediction snapshot missing; rerun adjusted Neonatal survival')
 saved<-readRDS(pp);cols<-c('id','year','psu','strata','wt','y','age_days','day_death','neonatal')
 if(!identical(saved$signature,snapshot$signature)||
    !identical(review_vectors(saved$data[,..cols]),review_vectors(test[,..cols]))||
    !setequal(names(saved$predictions),c('shared','separate')))stop('Primary predictions do not match the frozen Neonatal survival test cohort')
 review_scope(sap,module,'running','Fixed hyperparameters; independent post-review sensitivity checkpoint; 500 full-profile refits with five seeds.')
 log_msg('neonatal survival sensitivities: fitting no-height and historical recalibration point models')
 point_fit<-survival_sensitivity_predictions(train,test,cfg,saved$predictions)
 point<-survival_sensitivity_scores(train,test,point_fit$predictions)
 refit_atomic_write(file.path(BASE,'cache',paste0('neonatal_',PROFILE,'sensitivity_predictions.rds')),
  function(p)saveRDS(list(primary_signature=snapshot$signature,predictions=point_fit,data=test[,..cols]),p,version=2))
 cc<-test$age_days>=28
 review_report_predictions(test[cc],lapply(point_fit$predictions$noheight,function(p)p[cc]),sap,'noheight_complete28_sensitivity')
 publication_table(data.table(target=names(point),estimate=as.numeric(point)),sap,'Table_survival_sensitivity_points',
  'Secondary no-height and historical recalibration contrasts',
  'IPCW Brier contrasts on the original 2024 test births. Maternal height v438 is omitted without changing eligibility. Recalibration uses pre-2018 training and 2018 validation only; final coefficients are transported unchanged. Primary hyperparameters are frozen; these post-review sensitivities do not replace primary results.')
 one<-function(b){
  multipliers<-rescale_mult(d,SEED+700000L+b)
  q<-copy(d);q[,wt:=wt*multipliers];a<-q[year<2024&wt>0];t<-q[year==2024]
  fit<-survival_sensitivity_predictions(a,t,cfg)
  survival_sensitivity_scores(a,t,fit$predictions)
 }
 log_msg('neonatal survival sensitivities: ',neonatal_refit_count(),' refits; ',6L*N_SEEDS,' model fits per replicate; this is a substantial additional analysis')
 ans<-review_bootstrap(sap,'survival_sensitivity_refit',point,one,
  spec=list(primary_signature=snapshot$signature,config=cfg,data=review_vectors(d),
   variables=list(original=TIMEVALID,noheight=setdiff(TIMEVALID,'v438')),
   seeds=SEED+seq_len(N_SEEDS),compiled=exists('hazard_epoch_cpp',mode='function'),
   compiled_source=unname(tools::md5sum(file.path(ROOT,'src','hazard_epoch.cpp')))),B=neonatal_refit_count())
 publication_table(ans$intervals,sap,'Table_survival_sensitivity_refits','Separate training-refit uncertainty for survival sensitivities',
  'Paired rescaled-PSU bootstrap refits original and no-height ensembles, historical validation predictions and calibration coefficients, and development censoring distributions. Five seeds per ensemble in full profile; no hyperparameter retuning. Pointwise intervals require at least 95% finite refits per contrast. They do not borrow the primary shared-minus-separate interval.')
 review_provenance(sap,'survival_sensitivities',d,list(config=cfg,primary_signature=snapshot$signature))
 if(any(ans$intervals$interval_status!='pointwise')){
  review_scope(sap,module,'insufficient_refits','At least one contrast has fewer than 95% successful refits; its interval is withheld and failed draws retried on restart.')
  stop('Incomplete survival sensitivity refits; inspect survival_sensitivity_refit_bootstrap_diagnostics.csv')
 }
 review_scope(sap,module,'executed_secondary','500 full-profile paired refits (two integration refits); fixed development settings, with no-height and historical recalibration uncertainty evaluated separately.')
 invisible(ans)
}
