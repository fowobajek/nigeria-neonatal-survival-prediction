html_escape <- function(x) {x<-gsub('&','&amp;',as.character(x),fixed=TRUE);x<-gsub('<','&lt;',x,fixed=TRUE);gsub('>','&gt;',x,fixed=TRUE)}
publication_table <- function(d,sap,name,title,note='') {
 write_csv(d,file.path(OUT,sap,paste0(name,'.csv')));x<-copy(as.data.table(d));for(v in names(x))if(is.numeric(x[[v]]))x[,(v):=ifelse(is.na(get(v)),'—',formatC(get(v),format='fg',digits=4))]
 h<-paste0('<!doctype html><meta charset="utf-8"><style>body{font:14px Georgia;margin:40px;max-width:1300px}table{border-collapse:collapse;width:100%;font-size:12px}th,td{padding:7px;text-align:left;vertical-align:top}th{border-top:2px solid;border-bottom:1px solid}tr:last-child td{border-bottom:2px solid}caption{text-align:left;font-weight:bold;padding:12px 0}.note{font-size:12px}</style><h1>',html_escape(title),'</h1>',if(PROFILE=='integration')'<p><b>INTEGRATION RUN — NOT FINAL INFERENCE</b></p>'else'',knitr::kable(x,format='html',escape=TRUE),'<p class="note">',html_escape(note),'</p>')
 writeLines(h,file.path(OUT,sap,paste0(name,'.html')))
 writeLines(as.character(knitr::kable(x,format='latex',booktabs=TRUE,escape=TRUE,caption=title)),file.path(OUT,sap,paste0(name,'.tex')))
}
cohort_table <- function(d,sap) {
 a<-d[,.(children=.N,events=sum(y),PSUs=uniqueN(psu),states=uniqueN(na.omit(state)),effective_n=neff(wt),weighted_percent=100*wm(y,wt)),by=year]
 publication_table(a,sap,'Table_1_cohort','Analytic cohort by survey round','Effective n is the Kish weight-only effective sample size; it does not include design effects from clustering. Counts are unweighted; proportions are survey weighted.')
}
missing_table <- function(d,vars,sap) {
 z<-rbindlist(lapply(intersect(vars,names(d)),function(v)d[,.(variable=v,n=.N,missing=sum(is.na(get(v))),percent_missing=100*mean(is.na(get(v)))),by=year]));write_csv(z,file.path(OUT,sap,'covariate_missingness.csv'))
}
mark_status <- function(sap,status,detail) {write_csv(data.table(study=sap,profile=PROFILE,status=status,detail=detail,time=as.character(Sys.time())),file.path(OUT,sap,'status.csv'))}
start_sap <- function(sap) {p<-file.path(OUT,sap,'cohort_flow.csv');if(file.exists(p))unlink(p);mark_status(sap,'running','See run log for current stage')}
review_vectors <- function(d) setNames(lapply(names(d),function(n)d[[n]]),names(d))
review_code_files <- function() c(file.path(ROOT,'run.R'), list.files(file.path(ROOT,'R'), pattern='[.]R$', full.names=TRUE))
review_archive <- function(files,sap,reason) {
 files<-files[file.exists(files)];if(!length(files))return(invisible(NULL))
 root<-file.path(BASE,'output','superseded',PROFILE,sap);dir.create(root,recursive=TRUE,showWarnings=FALSE)
 dest<-tempfile('review_',tmpdir=root);if(!dir.create(dest))stop('Cannot create review archive')
 for(f in files)if(!file.rename(f,file.path(dest,basename(f))))stop('Cannot archive ',f)
 writeLines(reason,file.path(dest,'reason.txt'));log_msg(sap,' archived ',length(files),' files: ',reason)
}
review_provenance <- function(sap,module='primary',data=NULL,config=NULL) {
 files<-review_code_files();pkgs<-c('data.table','gbm','glmnet','Rcpp','RcppArmadillo')
 meta<-list(module=module,profile=PROFILE,time_UTC=format(Sys.time(),tz='UTC',usetz=TRUE),
  R=R.version.string,packages=setNames(vapply(pkgs,function(p)if(requireNamespace(p,quietly=TRUE))as.character(utils::packageVersion(p))else NA_character_,character(1)),pkgs),
  source_hashes=tools::md5sum(files),seed=SEED,seeds=N_SEEDS,cores=CORES,
  evaluation_replicates=B_EVAL,training_refits=if(sap=='neonatal'&&PROFILE=='full')500L else B_REFIT,
  data_hash=if(is.null(data))NA_character_ else refit_hash(review_vectors(data)),config=config)
 path<-file.path(OUT,sap,paste0(module,'_provenance.rds'))
 refit_atomic_write(path,function(p)saveRDS(meta,p,version=2))
 writeLines(capture.output(sessionInfo()),file.path(OUT,sap,paste0(module,'_sessionInfo.txt')))
 write_csv(data.table(module=module,profile=PROFILE,data_hash=meta$data_hash,seed=SEED,seeds=N_SEEDS,
  evaluation_replicates=B_EVAL,training_refits=if(PROFILE=='full')meta$training_refits else B_REFIT,
  time_UTC=meta$time_UTC),file.path(OUT,sap,paste0(module,'_run_configuration.csv')))
 invisible(meta)
}
review_scope <- function(sap,module,status,detail) {
 path<-file.path(OUT,sap,'implementation_scope.csv')
 a<-if(file.exists(path))fread(path)else data.table(module=character(),status=character(),detail=character())
 keep<-which(a$module!=module);a<-a[keep]
 a<-rbindlist(list(a,data.table(module=module,status=status,detail=detail)),use.names=TRUE,fill=TRUE)
 write_csv(a,path);invisible(a)
}
review_scope_defaults <- function(sap) {
 omissions <- c('Penalised-hazard and survival-boosting benchmarks','Postneonatal predictive validation and integrated survival Brier','Recall-window, geographic and censoring-model sensitivities','Shared pregnancy representation and sibling five-year-window sensitivity')
 for(m in omissions) review_scope(sap,m,'not_implemented','This wider protocol item has no corresponding result.')
 review_scope(sap,'Primary analysis','running','See model status and diagnostic exports.')
}
review_validate_bootstrap <- function(rows,B,targets) {
 x<-copy(as.data.table(rows));required<-c('replicate',targets,'error')
 if(!setequal(names(x),required))stop('Invalid review checkpoint columns')
 if(!is.numeric(x$replicate)||any(!is.finite(x$replicate))||any(x$replicate!=floor(x$replicate)|x$replicate<1|x$replicate>B)||anyDuplicated(x$replicate))stop('Invalid review replicate IDs')
 if(any(!vapply(x[,..targets],is.numeric,logical(1)))||any(is.infinite(as.matrix(x[,..targets]))))stop('Invalid review estimates')
 x<-x[,..required];x[,`:=`(replicate=as.integer(replicate),error=as.character(error))];setorder(x,replicate);x
}
review_bootstrap <- function(sap,tag,point,one,spec,B=B_EVAL,cores=CORES) {
 stopifnot(is.numeric(point),length(point)>0L,!is.null(names(point)),!anyDuplicated(names(point)),
  !any(names(point)%in%c('replicate','error')),length(B)==1L,B>=2,B==floor(B),
  length(cores)==1L,is.finite(cores),cores>=1,cores==floor(cores))
 # Non-estimable original targets are never made reportable by resampling.
 targets<-names(point)[is.finite(point)];if(!length(targets))stop('No estimable review targets')
 signature<-refit_hash(list(version=1L,spec=spec,targets=targets,point=point,seed=SEED,B=B,profile=PROFILE,
  frame=review_vectors(survey_frame()),code=tools::md5sum(review_code_files()),R=R.version.string,
  one=deparse(one,control='keepInteger')))
 path<-file.path(OUT,sap,paste0(tag,'_bootstrap.rds'));empty<-as.data.table(setNames(c(list(integer()),rep(list(numeric()),length(targets)),list(character())),c('replicate',targets,'error')))
 rows<-empty
 if(file.exists(path)){
  old<-tryCatch(readRDS(path),error=function(e)NULL)
  if(is.list(old)&&identical(old$signature,signature))rows<-tryCatch(review_validate_bootstrap(old$rows,B,targets),error=function(e)NULL)else rows<-NULL
  if(is.null(rows)){review_archive(path,sap,'Review data/code/settings changed or checkpoint invalid');rows<-empty}
 }
 good<-if(nrow(rows))rowSums(is.finite(as.matrix(rows[,..targets])))==length(targets)else logical()
 todo<-setdiff(seq_len(B),rows$replicate[good]);cores<-if(.Platform$OS.type=='windows')1L else max(1L,cores)
 worker<-function(b){
  data.table::setDTthreads(1L);set.seed(SEED+700000L+b)
  err<-NA_character_;v<-tryCatch({z<-one(b);if(!is.numeric(z)||!all(targets%in%names(z)))stop('Review target schema changed');z[targets]},error=function(e){err<<-conditionMessage(e);setNames(rep(NA_real_,length(targets)),targets)})
  if(any(!is.finite(v))&&is.na(err))err<-'One or more targets non-estimable in this replicate'
  as.data.table(c(list(replicate=b),as.list(v),list(error=err)))
 }
 old_threads<-getDTthreads();on.exit(setDTthreads(old_threads),add=TRUE)
 for(batch in split(todo,ceiling(seq_along(todo)/cores))){
  ans<-if(cores==1L)lapply(batch,worker)else parallel::mclapply(batch,worker,mc.cores=cores,mc.set.seed=FALSE)
  ans<-lapply(seq_along(ans),function(j){if(is.data.frame(ans[[j]]))return(ans[[j]]);as.data.table(c(list(replicate=batch[j]),setNames(rep(list(NA_real_),length(targets)),targets),list(error='Worker did not return a result')))})
  rows<-review_validate_bootstrap(rbindlist(c(list(rows[!replicate%in%batch]),ans),use.names=TRUE),B,targets)
  refit_atomic_write(path,function(p)saveRDS(list(signature=signature,rows=rows),p,version=2))
  if(max(batch)%%max(cores,25L)<cores||max(batch)==B)log_msg(sap,' ',tag,' bootstrap ',max(batch),'/',B)
 }
 result<-rbindlist(lapply(names(point),function(k){
  v<-if(k%in%targets)rows[[k]]else numeric();v<-v[is.finite(v)];ok<-is.finite(point[[k]])&&length(v)>=ceiling(.95*B)
  data.table(target=k,estimate=point[[k]],lower=if(ok)quantile(v,.025)else NA_real_,upper=if(ok)quantile(v,.975)else NA_real_,
   successful=length(v),requested=B,interval_status=if(!is.finite(point[[k]]))'point_not_estimable'else if(ok)'pointwise'else'insufficient_refits')
 }))
 write_csv(result,file.path(OUT,sap,paste0(tag,'_intervals.csv')))
 write_csv(rows[,.(replicate,error)],file.path(OUT,sap,paste0(tag,'_bootstrap_diagnostics.csv')))
 invisible(list(intervals=result,rows=rows))
}
review_metric_vector <- function(y,p,w) {
 if(!any(is.finite(w)&w>0))return(setNames(rep(NA_real_,7),c('brier','logloss','auroc','average_precision','prevalence','calibration_intercept','calibration_slope')))
 a<-metrics(y,p,w);unlist(a[,.(brier,logloss,auroc,average_precision,prevalence,calibration_intercept,calibration_slope)],use.names=TRUE)
}
review_prediction_intervals <- function(d,preds,sap,tag='primary',B=B_EVAL,groups=c('state','v190','v106','b4','v025')) {
 groups<-intersect(groups,names(d));cells<-list(overall=seq_len(nrow(d)))
 labels<-data.table(cell='overall',group='overall',level='all')
 for(g in groups)for(v in unique(as.character(d[[g]]))){
  ix<-which(if(is.na(v))is.na(d[[g]])else !is.na(d[[g]])&as.character(d[[g]])==v)
  if(sum(d$y[ix])<20||sum(1-d$y[ix])<20||uniqueN(d$psu[ix])<10)next
  id<-paste0('cell',length(cells)+1L);cells[[id]]<-ix;labels<-rbind(labels,data.table(cell=id,group=g,level=v))
 }
 catalog<-CJ(cell=names(cells),model=names(preds),metric=names(review_metric_vector(d$y,preds[[1]],d$wt)))
 catalog[,target:=paste0('t',seq_len(.N))]
 score<-function(w){
  vals<-list()
  for(cell in names(cells))for(model in names(preds)){
   ix<-cells[[cell]];v<-review_metric_vector(d$y[ix],preds[[model]][ix],w[ix])
   vals[[paste(cell,model,sep='|')]]<-v
  }
  setNames(vapply(seq_len(nrow(catalog)),function(j)vals[[paste(catalog$cell[j],catalog$model[j],sep='|')]][[catalog$metric[j]]],numeric(1)),catalog$target)
 }
 point<-score(d$wt);ans<-review_bootstrap(sap,paste0(tag,'_metric'),point,
  function(b)score(d$wt*rescale_mult(d,SEED+700000L+b)),
  spec=list(data=review_vectors(d[,.(id,year,psu,strata,wt,y)]),cells=cells,predictions=preds,catalog=as.data.frame(catalog)),B=B)
 out<-merge(merge(catalog,ans$intervals,by='target'),labels,by='cell');out[,inference:='Pointwise rescaled PSU interval conditional on fitted predictions; no multiplicity correction']
 write_csv(out,file.path(OUT,sap,paste0(tag,'_metric_intervals.csv')))
 review_scope(sap,paste(tag,'metric uncertainty'),if(all(out$interval_status=='pointwise'))'executed_secondary'else'executed_with_nonestimable_metrics','Pointwise fixed-prediction intervals; sparse original subgroups suppressed. No model-selection or training uncertainty.')
 invisible(out)
}
review_report_predictions <- function(d,preds,sap,tag='primary') {
 z<-report_predictions(d,preds,sap,tag)
 # Fail fast if a future reporting edit reintroduces the n/model scoping bug.
 cal<-fread(file.path(OUT,sap,paste0(tag,'_calibration.csv')))
 sg<-fread(file.path(OUT,sap,paste0(tag,'_subgroups.csv')))
 if(!setequal(cal$model,names(preds))||!setequal(sg$model,names(preds))||anyDuplicated(sg[,.(model,group,level)]))stop('Prediction reporting labels are invalid')
 if(any(cal[,.(n=sum(n)),by=model]$n!=nrow(d)))stop('Calibration denominators do not reconcile')
 review_prediction_intervals(d,preds,sap,tag);z
}
review_missingness <- function(d,vars,sap) {
 missing_table(d,vars,sap)
 a<-rbindlist(lapply(intersect(vars,names(d)),function(v){
  x<-d[[v]];miss<-if(is.numeric(x))!is.finite(x)else is.na(x)
  structural<-if(v=='b11'&&'first_birth'%in%names(d))miss&d$first_birth%in%TRUE else rep(FALSE,nrow(d))
  data.table(year=d$year,missing=miss,structural=structural)[,.(variable=v,n=.N,missing=sum(missing),
   structural_first_birth=sum(structural),unclassified_missing=sum(missing&!structural),all_missing=all(missing)),by=year]
 }))
 a[,interpretation:=ifelse(variable%in%c('h31b','h31c','m13','m14'),'Questionnaire routing may explain missingness; unclassified is not automatically item nonresponse',
  ifelse(all_missing,'Entire round unavailable in this analytic cohort; questionnaire/design reason must be verified','First-birth interval is structural; other missingness is not assumed random'))]
 publication_table(a,sap,'Table_missingness_applicability','Covariate missingness and applicability',
  'Only missing preceding intervals in identified first births are automatically classified as structural. Other routing/design causes are not guessed. Primary encoding uses training medians plus indicators or categorical missing levels; no full-cohort imputation is used.')
}
review_flow_figure <- function(sap) {
 path<-file.path(OUT,sap,'cohort_flow.csv');if(!file.exists(path))return(invisible(NULL));d<-fread(path);if(!nrow(d))return(invisible(NULL))
 labels<-vapply(seq_len(nrow(d)),function(i)paste(c(strwrap(sub(' (parallel branch)','',d$stage[i],fixed=TRUE),width=43),
  paste0('n = ',format(d$n[i],big.mark=','),' | PSUs = ',d$psus[i])),collapse='\n'),character(1))
 # Measure text on the same graphics system used to draw it; no separate
 # Graphviz renderer/font metrics can clip the raster export.
 grDevices::pdf(NULL);grid::grid.newpage()
 widths<-vapply(labels,function(x)grid::convertWidth(grid::grobWidth(grid::textGrob(x,gp=grid::gpar(fontsize=12))), 'inches',valueOnly=TRUE),numeric(1))+.5
 heights<-(lengths(strsplit(labels,'\n'))*.22)+.35;grDevices::dev.off()
 dev<-which(grepl('Development',d$stage));test<-which(grepl('Held-out',d$stage));branch<-length(dev)==1&&length(test)==1&&dev>1&&test==dev+1L
 level<-seq_len(nrow(d));if(branch)level[test]<-level[dev]
 width<-max(7,max(widths)+1,if(branch)2*max(widths[c(dev,test)])+1.5 else 0)
 step<-max(heights)+.55;height<-max(2,max(level)*step+.5)
 x<-rep(width/2,nrow(d));if(branch){x[dev]<-width/4;x[test]<-3*width/4}
 y<-height-.35-(level-.5)*step
 edges<-if(nrow(d)>1)cbind(seq_len(nrow(d)-1),2:nrow(d))else matrix(integer(),ncol=2)
 if(branch){edges<-edges[!(edges[,1]==dev&edges[,2]==test),,drop=FALSE];edges<-rbind(edges,c(dev-1,test))}
 for(ext in c('pdf','png','svg')){
  file<-file.path(OUT,sap,paste0('Figure_cohort_flow.',ext))
  switch(ext,pdf=grDevices::pdf(file,width=width,height=height),
   png=grDevices::png(file,width=width,height=height,units='in',res=300,type=if(capabilities('cairo'))'cairo'else'quartz'),
   svg=grDevices::svg(file,width=width,height=height))
  tryCatch({grid::grid.newpage()
   if(nrow(edges))for(j in seq_len(nrow(edges))){a<-edges[j,1];b<-edges[j,2];grid::grid.lines(x=grid::unit(c(x[a],x[b]),'in'),y=grid::unit(c(y[a]-heights[a]/2,y[b]+heights[b]/2),'in'),arrow=grid::arrow(length=grid::unit(.10,'in'),type='closed'),gp=grid::gpar(col='#40545e'))}
   for(j in seq_along(labels)){grid::grid.roundrect(x=grid::unit(x[j],'in'),y=grid::unit(y[j],'in'),width=grid::unit(widths[j],'in'),height=grid::unit(heights[j],'in'),r=grid::unit(.08,'in'),gp=grid::gpar(fill='#e6f1f6',col='#263b44'));grid::grid.text(labels[j],x=grid::unit(x[j],'in'),y=grid::unit(y[j],'in'),gp=grid::gpar(fontsize=12))}
  },finally=grDevices::dev.off())
 }
 # Prior DOT is not the source of these new exports.
 old<-file.path(OUT,sap,'Figure_cohort_flow.dot');review_archive(old,sap,'Flow rendered with measured grid labels; former DOT superseded')
}
review_finish_sap <- function(sap,detail='Primary pipeline executed; consult implementation_scope.csv for remaining work.',analysis_status=NULL) {
 err<-tryCatch({review_flow_figure(sap);NULL},error=function(e)conditionMessage(e))
 write_csv(data.table(artifact='cohort_flow',rendered=is.null(err),renderer='grid_measured_labels',error=if(is.null(err))NA_character_ else err),file.path(OUT,sap,'reporting_status.csv'))
 status<-if(!is.null(analysis_status))analysis_status else if(PROFILE=='integration')'integration_only'else'executed_secondary_incomplete'
 if(!is.null(err)){detail<-paste(detail,'Diagram error:',err);if(is.null(analysis_status))status<-'executed_reporting_incomplete'}
 review_scope(sap,'Primary analysis',status,detail);mark_status(sap,status,detail)
}
