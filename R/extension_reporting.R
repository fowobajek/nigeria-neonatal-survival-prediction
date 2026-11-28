review_extension_manifest <- function(sap='neonatal') {
 files<-list.files(file.path(OUT,sap),pattern='^(Table_(pregnancy|sibling|livebirth)|Figure_(pregnancy|sibling)|.*extension_status).*\\.(csv|png|pdf)$',full.names=TRUE)
 if(length(files))write_csv(data.table(artifact=basename(files),modified_UTC=format(file.info(files)$mtime,tz='UTC',usetz=TRUE),
  md5=unname(tools::md5sum(files)),refreshed_by_primary_run=FALSE),file.path(OUT,sap,'extension_artifact_manifest.csv'))
 if(sap=='neonatal'){
  modules<-c('reproductive_audit','sibling_survival','pregnancy_models')
  states<-vapply(modules,function(m){p<-file.path(OUT,sap,paste0(m,'_extension_status.csv'));if(!file.exists(p))return('not_run');fread(p)$status[1]},character(1))
  done<-all(states=='executed_pending_scientific_review')
  review_scope(sap,'Pregnancy and sibling extensions',if(done)'executed_pending_scientific_review'else'see_module_status',paste(names(states),states,collapse='; '))
 }
}
review_pregnancy_vector <- function(d,preds,w) {
 out<-numeric()
 for(model in names(preds)){
  pr<-preds[[model]];if(nrow(pr)!=nrow(d)||ncol(pr)!=4||any(!is.finite(pr))||any(pr<0|pr>1)||any(abs(rowSums(pr)-1)>1e-6))stop('Invalid multiclass probabilities')
  loss<- -log(pmax(pr[cbind(seq_len(nrow(d)),d$outcome)],1e-12))
  cl<-vapply(1:4,function(k)wm(loss[d$outcome==k],w[d$outcome==k]),numeric(1))
  v<-c(multiclass_logloss=wm(loss,w),macro_class_logloss=if(all(is.finite(cl)))mean(cl)else NA_real_)
  for(k in 1:4){m<-review_metric_vector(as.numeric(d$outcome==k),pr[,k],w);names(m)<-paste0('class',k,'_',names(m));v<-c(v,m)}
  names(v)<-paste(model,names(v),sep='|');out<-c(out,v)
 };out
}
review_pregnancy_uncertainty <- function(d,preds) {
 point<-review_pregnancy_vector(d,preds,d$wt)
 z<-review_bootstrap('neonatal','pregnancy_metrics',point,function(b)review_pregnancy_vector(d,preds,d$wt*rescale_mult(d,SEED+700000L+b)),
  spec=list(data=review_vectors(d[,.(id,year,psu,strata,wt,outcome)]),predictions=preds))
 tab<-copy(z$intervals);parts<-tstrsplit(tab$target,'|',fixed=TRUE);tab[,`:=`(model=parts[[1]],quantity=parts[[2]])]
 publication_table(tab,'neonatal','Table_pregnancy_uncertainty','Pregnancy-outcome performance uncertainty',
  'Pointwise PSU-bootstrap intervals conditional on the fixed out-of-fold predictions. They do not refit the fold models or include model-selection uncertainty. Classes: 1 live birth, 2 stillbirth, 3 miscarriage, 4 abortion. Macro-class log loss averages class-specific weighted log loss equally.')
 review_scope('neonatal','Pregnancy classification and conditional uncertainty','executed_secondary','Four outcome classes, macro and overall log loss, per-class metrics; fixed out-of-fold prediction uncertainty. Shared representation and full training-refit uncertainty remain unimplemented.')
}
review_sibling_uncertainty <- function(a,r,B) {
 # Preserve correlation across age bands and survey contrasts by transforming
 # each complete replicate, not by averaging endpoints of age-specific CIs.
 point<-sibling_standardised(a)
 boot<-r[,sibling_standardised(.SD),by=replicate]
 quantities<-c('equal_age_standardised_rate_per_1000','probability_15_to_50')
 long<-melt(boot,id.vars=c('replicate','year','sex','method','estimate_status'),measure.vars=quantities,variable.name='quantity',value.name='value')
 ci<-long[,{v<-value[is.finite(value)];ok<-length(v)>=ceiling(.95*B);.(lower=if(ok)quantile(v,.025)else NA_real_,upper=if(ok)quantile(v,.975)else NA_real_,successful=length(v),requested=B)},by=.(year,sex,method,quantity)]
 out<-merge(melt(point,id.vars=c('year','sex','method','estimate_status'),measure.vars=quantities,variable.name='quantity',value.name='estimate'),ci,by=c('year','sex','method','quantity'))
 publication_table(out,'neonatal','Table_sibling_standardised_uncertainty','Uncertainty in age-standardised sibling mortality',
  'Pointwise PSU percentile intervals from jointly transformed complete seven-age-band replicate vectors. Conditional on reported dates, observed sibships and visibility assumptions; does not resolve omitted/invisible sibships or date-imputation uncertainty.')
 years<-sort(unique(point$year));ref<-min(years)
 contrasts<-rbindlist(lapply(setdiff(years,ref),function(yr){
  x<-merge(long[year==yr],long[year==ref],by=c('replicate','sex','method','quantity'),suffixes=c('_later','_reference'))
  z<-x[,{v<-value_later-value_reference;v<-v[is.finite(v)];ok<-length(v)>=ceiling(.95*B);.(lower=if(ok)quantile(v,.025)else NA_real_,upper=if(ok)quantile(v,.975)else NA_real_,successful=length(v),requested=B)},by=.(sex,method,quantity)]
  pt<-merge(out[year==yr,.(sex,method,quantity,later=estimate)],out[year==ref,.(sex,method,quantity,reference=estimate)],by=c('sex','method','quantity'))
  pt[,`:=`(estimate=later-reference,year=yr,reference_year=ref)];merge(pt,z,by=c('sex','method','quantity'))
 }))
 publication_table(contrasts,'neonatal','Table_sibling_year_contrasts','Secondary sibling-mortality contrasts against the earliest round',
  'Pointwise paired-replicate contrasts with independent survey-round PSU draws. No simultaneous/multiplicity adjustment; interpret as exploratory, conditional on reporting assumptions.')
 review_scope('neonatal','Sibling mortality and standardised uncertainty','executed_secondary','Age-specific and standardised rates/probabilities plus exploratory year contrasts; date and omission uncertainty excluded.')
}
