# Discrete-time hazards: 28 daily intervals, then 11 monthly intervals.
# Interval-censored month-reported deaths enter their reported month; censoring
# within a monthly interval uses a constant-hazard fractional exposure likelihood.
HAZ_END <- c(1:28,60,seq(90,330,30),365);HAZ_START<-c(0,head(HAZ_END,-1));HAZ_TASK<-c(rep(1,28),rep(2,11))
survival_cohort <- function(audit=FALSE) {
 d<-copy(read_cache('births'));d[,y:=neonatal]
 recent<-d[is.finite(age_month)&age_month>=0&age_month<60]
 eligible<-recent[is.finite(wt)&wt>0&!is.na(neonatal)&!is.na(alive)]
 if(any(!is.finite(eligible$age_days)|eligible$age_days<0))stop('Invalid administrative follow-up in Neonatal survival cohort')
 if(anyDuplicated(eligible$id))stop('Duplicate birth IDs in Neonatal survival cohort')
 if(audit){
  flow_add('neonatal','Reported live births within the 60-month window',recent)
  counts<-recent[,.(reported_births=.N,invalid_weight=sum(!is.finite(wt)|wt<=0),
   ambiguous_neonatal=sum(is.na(neonatal)),unknown_survival=sum(is.na(alive)),
   eligible=sum(is.finite(wt)&wt>0&!is.na(neonatal)&!is.na(alive))),by=year]
  publication_table(counts,'neonatal','Table_cohort_exclusions','Birth cohort eligibility by round',
   'Exclusion-reason counts may overlap. Eligible births satisfy all gates. Unknown neonatal timing is not silently classified as survival.')
 }
 eligible
}
hazard_response <- function(d) {
 n<-nrow(d);t<-length(HAZ_END);event<-matrix(0,n,t);exposure<-matrix(0,n,t);C<-pmin(pmax(d$age_days,0),365);eventbin<-rep(NA_integer_,n)
 dd<-!d$alive&!is.na(d$day_death)&d$day_death<365;eventbin[dd]<-findInterval(d$day_death[dd],HAZ_START)
 mm<-!d$alive&d$b6>=201&d$b6<=211;eventbin[mm]<-28+(d$b6[mm]-200)
 observed_event<-which(!is.na(eventbin));C[observed_event]<-pmax(C[observed_event],HAZ_END[eventbin[observed_event]])
 for(j in seq_len(t)){exposure[,j]<-pmin(pmax((C-HAZ_START[j])/(HAZ_END[j]-HAZ_START[j]),0),1);before<-!is.na(eventbin)&eventbin<j;exposure[before,j]<-0;hit<-which(eventbin==j);if(length(hit)){exposure[hit,j]<-1;event[hit,j]<-1}}
 list(event=event,exposure=exposure)
}
haz_init <- function(p,shared,seed) {set.seed(seed);m<-list(W1=matrix(rnorm(p*16,sd=sqrt(2/p)),p,16),b1=rep(0,16),W2=matrix(rnorm(32,sd=.1),16,2),time=rep(-5,39));mask<-matrix(1,16,2);if(!shared){mask[1:8,2]<-0;mask[9:16,1]<-0};m$W2<-m$W2*mask;list(model=m,mask=mask)}
haz_forward <- function(m,x,drop=0) {a<-sweep(x%*%m$W1,2,m$b1,'+');mask<-if(drop>0)matrix(rbinom(length(a),1,1-drop)/(1-drop),nrow(a))else matrix(1,nrow(a),ncol(a));h<-pmax(a,0)*mask;eta<-sweep((h%*%m$W2)[,HAZ_TASK,drop=FALSE],2,m$time,'+');list(p=plogis(eta),a=a,h=h,mask=mask)}
haz_gradient <- function(m,x,event,exposure,w,drop,mask) {
 f<-haz_forward(m,x,drop);p<-pmin(pmax(f$p,1e-8),1-1e-8);surv<-exp(exposure*log1p(-p));g<-exposure*p;hit<-event==1;g[hit]<- -exposure[hit]*p[hit]*surv[hit]/pmax(1-surv[hit],1e-10);g<-g*w
 for(k in 1:2){ix<-which(HAZ_TASK==k);den<-sum(w*rowSums(exposure[,ix,drop=FALSE]>0));g[,ix]<-g[,ix]/max(den,1e-10)/2}
 gh<-cbind(rowSums(g[,HAZ_TASK==1,drop=FALSE]),rowSums(g[,HAZ_TASK==2,drop=FALSE]));dh<-(gh%*%t(m$W2))*f$mask*(f$a>0)
 list(W1=crossprod(x,dh)+.0001*m$W1,b1=colSums(dh),W2=(crossprod(f$h,gh)+.0001*m$W2)*mask,time=colSums(g))
}
censor_survival <- function(development,t) {a<-data.table(age=development$age_days,w=weights_round(development));a<-a[,.(w=sum(w)),by=age][order(age)];cs<-c(0,cumsum(a$w));1-cs[findInterval(t-1e-8,a$age)+1]/sum(a$w)}
ipcw_scores <- function(d,p,development) {
 G28<-max(censor_survival(development,28),1e-6);s<-rep(0,nrow(d));complete<-d$age_days>=28;event<-d$neonatal==1;gt<-pmax(censor_survival(development,pmax(d$day_death[event],0)),1e-6);s[event]<-(1-p[event])^2/gt;s[!event&complete]<-p[!event&complete]^2/G28;s
}
haz_risk <- function(m,x) {p<-haz_forward(m,x)$p;1-exp(rowSums(log1p(-pmin(p[,1:28,drop=FALSE],1-1e-10))))}
haz_fit <- function(d,vars,cfg,shared=TRUE,val=NULL,seed=SEED) {
 compiled<-load_hazard_accelerator();pp<-fit_prep(d,vars);x<-bake(pp,d);resp<-hazard_response(d);w<-weights_round(d);init<-haz_init(ncol(x),shared,seed);m<-init$model;opt<-list(m=lapply(m,function(z)z*0),v=lapply(m,function(z)z*0),t=0);best<-Inf;bestm<-m;bestr<-1L;hist<-list();vx<-if(!is.null(val))bake(pp,val)else NULL
 # Start at training-only empirical interval hazards with modest smoothing.
 for(j in seq_len(39))m$time[j]<-qlogis((sum(w*resp$event[,j])+1e-5)/(sum(w*resp$exposure[,j])+2e-5))
 for(ep in seq_len(cfg$rounds)){if(ep==1||ep%%10==0)log_msg('survival ',if(shared)'shared'else'separate',' epoch ',ep,'/',cfg$rounds);ix<-sample.int(nrow(d));if(compiled){update<-hazard_epoch_cpp(m,x,resp$event,resp$exposure,w,init$mask,cfg$lr,cfg$drop,opt,ix);m<-update$model;opt<-update$opt}else{for(i in split(ix,ceiling(seq_along(ix)/64))){g<-haz_gradient(m,x[i,,drop=FALSE],resp$event[i,,drop=FALSE],resp$exposure[i,,drop=FALSE],w[i],cfg$drop,init$mask);opt$t<-opt$t+1;opt$m<-Map(function(a,b).9*a+.1*b,opt$m,g);opt$v<-Map(function(a,b).999*a+.001*b*b,opt$v,g);m<-Map(function(a,u,v)a-cfg$lr*(u/(1-.9^opt$t))/(sqrt(v/(1-.999^opt$t))+1e-8),m,opt$m,opt$v);m$W2<-m$W2*init$mask}}
 loss<-if(is.null(val))NA_real_ else wm(ipcw_scores(val,haz_risk(m,vx),d),val$wt);hist[[ep]]<-data.table(epoch=ep,validation_ipcw_brier=loss);if(is.null(val)){bestm<-m;bestr<-ep}else{if(loss<best-1e-7){best<-loss;bestm<-m;bestr<-ep};if(ep-bestr>=30)break}}
 list(prep=pp,model=bestm,rounds=bestr,loss=best,history=rbindlist(hist),config=cfg,shared=shared)
}
haz_predict <- function(m,d) haz_risk(m$model,bake(m$prep,d))
run_neonatal <- function() {
 sap<-'neonatal';start_sap(sap);review_scope_defaults(sap);review_provenance(sap);neonatal_scope_register();d<-survival_cohort(audit=TRUE);flow_add(sap,'Live births in preceding 60 months with ascertainable death timing',d);cohort_table(d,sap);tr<-d[year<2024];te<-d[year==2024];flow_add(sap,'Development births through 2018',tr);flow_add(sap,'Held-out 2024 test (parallel branch)',te);review_missingness(d,TIMEVALID,sap);eventtab<-d[,.(births=.N,neonatal_deaths=sum(neonatal),postneonatal_deaths=sum(postneo==1,na.rm=TRUE),administratively_censored_28=sum(age_days<28&neonatal==0)),by=year];publication_table(eventtab,sap,'Table_event_risk_sets','Infant risk sets and events','Daily neonatal and monthly postneonatal intervals share a birth-level survey weight. Person-period rows are not independent sample-size gains.')
 g<-CJ(lr=c(.0001,.001),drop=c(.1,.3));if(PROFILE=='integration')g<-g[1];cfgs<-list();preds<-list();seedstats<-list()
 for(shared in c(TRUE,FALSE)){label<-if(shared)'shared'else'separate';tune<-list();for(j in seq_len(nrow(g))){cfg<-c(as.list(g[j]),list(rounds=NN_MAX));m<-haz_fit(tr[year<2018],TIMEVALID,cfg,shared,tr[year==2018]);tune[[j]]<-cbind(g[j],rounds=m$rounds,loss=m$loss)};a<-rbindlist(tune);write_csv(a,file.path(OUT,sap,paste0(label,'_tuning.csv')));cfgs[[label]]<-as.list(a[which.min(loss)]);ps<-matrix(NA_real_,nrow(te),N_SEEDS);for(seed in seq_len(N_SEEDS)){m<-haz_fit(tr,TIMEVALID,cfgs[[label]],shared,seed=SEED+seed);ps[,seed]<-haz_predict(m,te);saveRDS(m,file.path(BASE,'cache',paste0(sap,'_',PROFILE,'_',label,'_',seed,'.rds')));seedstats[[paste(label,seed)]]<-data.table(model=label,seed=seed,IPCW_Brier=wm(ipcw_scores(te,ps[,seed],tr),te$wt))};preds[[label]]<-rowMeans(ps)}
 write_csv(rbindlist(seedstats),file.path(OUT,sap,'seed_performance.csv'));scores<-lapply(preds,function(p)ipcw_scores(te,p,tr));diff<-scores$shared-scores$separate;boot<-vapply(seq_len(B_EVAL),function(b)wm(diff,te$wt*rescale_mult(te,SEED+b)),numeric(1));publication_table(data.table(estimate=wm(diff,te$wt),lower=quantile(boot,.025),upper=quantile(boot,.975),comparison='Shared minus separate 28-day IPCW Brier'),sap,'Table_primary_contrast','Neonatal survival primary contrast','Censoring survival is the development-weighted empirical administrative follow-up distribution. Validity requires the stated independent censoring assumption. This interval conditions on fitted models and the censoring distribution.')
 cc<-te$age_days>=28;review_report_predictions(te[cc],lapply(preds,function(p)p[cc]),sap,'complete28_sensitivity');publication_table(data.table(model=names(scores),IPCW_Brier=vapply(scores,wm,numeric(1),w=te$wt)),sap,'Table_performance','28-day inverse-censoring-weighted Brier score')
 # Save primary predictions with their exact outcomes/design for subsequent review.
 refit_atomic_write(file.path(BASE,'cache',paste0('neonatal_',PROFILE,'_primary_predictions.rds')),
  function(path)saveRDS(list(data=te[,.(id,year,psu,strata,wt,y,age_days,day_death,neonatal)],predictions=preds,
   signature=neonatal_signature(d,cfgs,copy(survey_frame())[,.(year,psu,strata)])),path,version=2))
 run_neonatal_ensemble_refits(d,cfgs)
 # A failed secondary calibration must not erase successful primary inference.
 stale<-list.files(file.path(OUT,sap),pattern='^(Table_recalibration_coefficients\\.|Table_recalibrated_performance\\.|recalibrated_complete28_sensitivity_)',full.names=TRUE)
 neonatal_archive(stale,'Previous secondary recalibration artifacts superseded')
 recalibration_error<-tryCatch({neonatal_recalibration_sensitivity(d,cfgs,preds);NULL},error=function(e)conditionMessage(e))
 neonatal_scope_register(if(is.null(recalibration_error))'executed_secondary'else'failed_secondary',
  if(is.null(recalibration_error))'Correction fitted on 2018 only; original primary contrast unchanged'else recalibration_error)
 if(!is.null(recalibration_error))log_msg('neonatal secondary recalibration warning: ',recalibration_error)
 review_provenance(sap,data=d,config=cfgs)
 review_scope(sap,'No-height and recalibration training-refit uncertainty','separate_run_required','Run survival_sensitivities after the primary run. Each full-profile secondary refit uses five seeds; 500 replicates are requested.')
 review_finish_sap(sap,'Neonatal primary pipeline completed; see implementation_scope.csv. Wider protocol benchmarks and sensitivities remain incomplete. Recalibration is secondary; pregnancy/sibling modules require separate runs.',analysis_status='executed_secondary_incomplete')
}

load_hazard_accelerator <- function() {
 if(exists('hazard_epoch_cpp',mode='function'))return(TRUE)
 if(Sys.getenv('ML_COMPILED_HAZARD','auto')=='no')return(FALSE)
 if(!requireNamespace('Rcpp',quietly=TRUE)||!requireNamespace('RcppArmadillo',quietly=TRUE))return(FALSE)
 old<-Sys.getenv('R_MAKEVARS_USER',unset=NA_character_);on.exit(if(is.na(old))Sys.unsetenv('R_MAKEVARS_USER')else Sys.setenv(R_MAKEVARS_USER=old))
 if(Sys.info()[['sysname']]=='Darwin'&&file.exists(file.path(R.home('lib'),'libgfortran.5.dylib')))Sys.setenv(R_MAKEVARS_USER=file.path(ROOT,'config','Makevars.hazard'))
 ok<-tryCatch({Rcpp::sourceCpp(file.path(ROOT,'src','hazard_epoch.cpp'),cacheDir=file.path(BASE,'cache','cpp'),env=.GlobalEnv);TRUE},error=function(e){warning('Compiled acceleration unavailable; using validated R reference: ',conditionMessage(e));FALSE});ok
}
