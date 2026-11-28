TIMEVALID <- c('b4','b0','maternal_birth_age','bord','b11','first_birth','prior_loss','birth_month','birth_year','v438')
fit_prep <- function(d,vars) {
 vars<-intersect(unique(vars),names(d));spec<-list();columns<-character()
 for(v in vars){x<-d[[v]]
  if(all(is.na(x)))next
  if(is.character(x)||is.factor(x)||is.logical(x)){
   z<-as.character(x);z[is.na(z)]<-'__missing__';lev<-sort(unique(z));if(length(lev)<2)next
   # Retain substantive labels; regularisation handles rare categories.
   lev<-unique(c(lev,'__missing__','__novel__'));spec[[v]]<-list(type='cat',levels=lev)
  }else{z<-as.numeric(x);med<-median(z,na.rm=TRUE);z[!is.finite(z)]<-med;s<-sd(z);if(!is.finite(s)||s==0)next;spec[[v]]<-list(type='num',median=med,mean=mean(z),sd=s)}
 };structure(list(spec=spec),class='dhs_prep')
}
bake <- function(prep,d) {
 xs<-lapply(names(prep$spec),function(v){s<-prep$spec[[v]];x<-if(v%in%names(d))d[[v]]else rep(NA,nrow(d));if(s$type=='num'){z<-as.numeric(x);miss<-!is.finite(z);z[miss]<-s$median;r<-cbind((z-s$mean)/s$sd,as.numeric(miss));colnames(r)<-c(v,paste0(v,'_missing'));r}else{z<-as.character(x);z[is.na(z)]<-'__missing__';z[!z%in%s$levels]<-'__novel__';r<-outer(z,s$levels,'==')*1;colnames(r)<-paste0(v,'=',s$levels);r}})
 if(!length(xs))stop('No usable predictors');m<-do.call(cbind,xs);storage.mode(m)<-'double';m
}
folds <- function(d,k=5,seed=SEED) {set.seed(seed);u<-unique(d[,.(psu,strata)]);u[,fold:={v<-rep(sample.int(k),length.out=.N);v[sample.int(.N)]},by=strata];u$fold[match(d$psu,u$psu)]}
rescale_mult <- function(d,seed=NULL) {
 if(!is.null(seed))set.seed(seed);u<-if(all(grepl('^[12][0-9]{3}:',d$psu)))survey_frame()[year%in%as.integer(sub(':.*','',unique(d$psu)))]else unique(d[,.(psu,strata)]);stopifnot(all(d$psu%in%u$psu));u[,mult:={n<-.N;if(n==1)1 else as.numeric(tabulate(sample.int(n,n-1,replace=TRUE),nbins=n))*n/(n-1)},by=strata];u$mult[match(d$psu,u$psu)]
}
clamp <- function(p) pmin(pmax(as.numeric(p),1e-8),1-1e-8)
metrics <- function(y,p,w) {
 p<-clamp(p);o<-data.table(y=y,p=p,w=w)[is.finite(y)&is.finite(w)&w>0];y<-o$y;p<-o$p;w<-o$w
 z<-o[,.(pos=sum(w*y),neg=sum(w*(1-y))),by=p][order(p)];tp<-sum(z$pos);tn<-sum(z$neg)
 auc<-if(tp>0&&tn>0)sum(z$pos*(cumsum(z$neg)-z$neg/2))/(tp*tn)else NA_real_
 z<-z[order(-p)];ap<-if(tp>0)sum(z$pos/tp*cumsum(z$pos)/cumsum(z$pos+z$neg))else NA_real_
 lp<-qlogis(p);cal<-tryCatch(suppressWarnings(glm(y~lp,weights=w/mean(w),family=quasibinomial())),error=function(e)NULL)
 data.table(n=length(y),events=sum(y),effective_n=neff(w),prevalence=wm(y,w),brier=wm((y-p)^2,w),logloss=-wm(y*log(p)+(1-y)*log1p(-p),w),auroc=auc,average_precision=ap,calibration_intercept=if(is.null(cal))NA_real_ else coef(cal)[1],calibration_slope=if(is.null(cal))NA_real_ else coef(cal)[2])
}
fit_tree <- function(x,y,w,cfg) {
 withCallingHandlers(gbm::gbm.fit(x=tree_frame(x),y=y,distribution='bernoulli',w=w/sum(w)*length(w),n.trees=cfg$trees,interaction.depth=cfg$depth,n.minobsinnode=cfg$leaf,shrinkage=cfg$rate,bag.fraction=1,verbose=FALSE),warning=function(w)if(grepl('has no variation',conditionMessage(w),fixed=TRUE))invokeRestart('muffleWarning'))
}
pred_tree <- function(m,x) clamp(predict(m,tree_frame(x),n.trees=m$n.trees,type='response'))
train_tree <- function(d,vars,cfg,w=NULL) {p<-fit_prep(d,vars);m<-fit_tree(bake(p,d),d$y,if(is.null(w))weights_round(d)else w,cfg);list(prep=p,model=m)}
predict_tree <- function(m,d) pred_tree(m$model,bake(m$prep,d))
prediction_calibration <- function(d,preds) {
 rbindlist(lapply(names(preds),function(model_name){
  t<-copy(d[,.(y,wt,psu,strata)]);t[,p:=preds[[model_name]]]
  br<-unique(quantile(t$p,seq(0,1,.1)))
  t[,bin:=if(length(br)>1)cut(p,br,include.lowest=TRUE)else factor(1)]
  tab<-t[,.(observed=wm(y,wt),predicted=wm(p,wt),n=.N),by=bin]
  # Assign outside data.table's column scope: n is the bin count, not a model.
  set(tab,j='model',value=rep(model_name,nrow(tab)))
  tab
 }))
}
prediction_subgroups <- function(d,preds) {
 groups<-intersect(c('state','v190','v106','b4','v025'),names(d))
 rbindlist(lapply(groups,function(group_name)rbindlist(lapply(names(preds),function(model_name){
  q<-copy(d[,.(y,wt,psu)]);q[,`:=`(p=preds[[model_name]],level=as.character(d[[group_name]]))]
  tab<-q[,{z<-metrics(y,p,wt);ok<-sum(y)>=20&&sum(1-y)>=20&&uniqueN(psu)>=10
   if(!ok)for(nm in setdiff(names(z),c('n','events')))z[,(nm):=NA_real_]
   z[,reportable:=ok];z},by=level]
  set(tab,j='group',value=rep(group_name,nrow(tab)))
  set(tab,j='model',value=rep(model_name,nrow(tab)))
  tab
 }))),fill=TRUE)
}
report_predictions <- function(d,preds,sap,tag='primary') {
 if(is.null(names(preds))||any(!nzchar(names(preds)))||anyDuplicated(names(preds)))stop('Predictions require unique model names')
 z<-rbindlist(lapply(names(preds),function(model_name)cbind(model=model_name,metrics(d$y,preds[[model_name]],d$wt))));write_csv(z,file.path(OUT,sap,paste0(tag,'_performance.csv')))
 cal<-prediction_calibration(d,preds)
 cal[,model:=factor(model,levels=names(preds))]
 write_csv(cal,file.path(OUT,sap,paste0(tag,'_calibration.csv')));save_plot(ggplot(cal,aes(predicted,observed,color=model,group=model))+geom_abline(slope=1,intercept=0,lty=2,color='grey50')+geom_line()+geom_point()+coord_equal()+labs(x='Predicted probability',y='Observed survey-weighted proportion',color='Model',title='Calibration in held-out data'),sap,paste0(tag,'_calibration'))
 sg<-prediction_subgroups(d,preds);write_csv(sg,file.path(OUT,sap,paste0(tag,'_subgroups.csv')))
 saveRDS(list(keys=d[,.(id,psu,strata)],predictions=preds),file.path(BASE,'cache',paste0(sap,'_',tag,'_predictions.rds')));z
}
tree_frame <- function(x) {
 if(is.data.frame(x))return(x);nm<-colnames(x);if(is.null(nm)){colnames(x)<-paste0('x',seq_len(ncol(x)));nm<-colnames(x)};cat<-grepl('=',nm,fixed=TRUE);groups<-unique(sub('=.*','',nm[cat]));out<-as.data.frame(x[,!cat,drop=FALSE]);for(g in groups){ix<-which(startsWith(nm,paste0(g,'=')));lev<-sub(paste0('^',g,'='),'',nm[ix]);out[[g]]<-factor(lev[max.col(x[,ix,drop=FALSE],ties.method='first')],levels=lev)};out
}
