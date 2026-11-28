# Standard direct age-specific sibling-history estimator: weighted deaths divided
# by weighted person-years, not the proportion of siblings dead. Reference:
# UN DESA Technical Paper 2019/2; Feehan & Borges 2021 (PMID 34251434).
sibling_long <- function(year) {
 if(year==2024){r<-raw(year,'SR');z<-cbind(design_fields(r,year),data.table(mother=key(year,r$caseid),sibling=getn(r,'mmidx'),interview=getn(r,'v008')));for(v in c('mm1','mm2','mm3','mm4','mm7','mm8','mm9'))z[,(v):=getn(r,v)];return(z)}
 r<-raw(year,'IR');base<-cbind(design_fields(r,year),data.table(mother=key(year,r$caseid),interview=getn(r,'v008')));indices<-sub('^mm1\\$','',grep('^mm1\\$',names(r),value=TRUE));rbindlist(lapply(indices,function(j){z<-copy(base);z[,sibling:=as.integer(j)];for(v in c('mm1','mm2','mm3','mm4','mm7','mm8','mm9'))z[,(v):=getn(r,paste0(v,'$',j))];z[!is.na(mm1)|!is.na(mm2)]}))
}
sibling_visibility <- function(d) {
 d<-copy(d)[mm1%in%1:2&mm2%in%0:1]
 # Missing MM3 is not evidence that a surviving sister is outside the frame.
 # Recover completed age from DHS-supplied birth/interview CMC where possible.
 d[,reported_age_valid:=is.finite(mm3)&mm3>=0&mm3<95]
 d[,cmc_valid:=is.finite(mm4)&is.finite(interview)&mm4>0&mm4<=interview]
 d[,age_for_visibility:=ifelse(reported_age_valid,mm3,ifelse(cmc_valid,floor((interview-mm4)/12),NA_real_))]
 d[,age_reconstructed:=mm2==1&mm1==2&!reported_age_valid&cmc_valid]
 d[,frame:=mm2==1&mm1==2&age_for_visibility>=15&age_for_visibility<50]
 # Count reporters before restricting siblings to those with usable exposure dates.
 # An unresolved sister affects every report's visibility in that sibship.
 d[,visibility_resolved:=!anyNA(frame),by=mother]
 d[,eligible_sisters_plus_respondent:=if(anyNA(frame))NA_real_ else sum(frame)+1,by=mother]
 d[,visibility:=eligible_sisters_plus_respondent-as.integer(frame)]
 d
}
sibling_exposure <- function(d,window=84) {
 d<-sibling_visibility(d)
 audit<-d[,.(reports=.N,reconstructed_female_ages=sum(age_reconstructed),
  unresolved_female_eligibility=sum(is.na(frame)),reports_with_unresolved_visibility=sum(!visibility_resolved),
  invalid_birth_date=sum(!cmc_valid),invalid_death_date=sum(mm2==0&(!is.finite(mm8)|mm8<mm4|mm8>interview),na.rm=TRUE)),by=year]
 d<-d[cmc_valid&mm4<interview];d<-d[mm2==1|(is.finite(mm8)&mm8>=mm4&mm8<=interview)]
 z<-rbindlist(lapply(seq(15,45,5),function(a){
  r<-copy(d);r[,start:=pmax(interview-window,mm4+a*12)]
  r[,end:=pmin(interview,mm4+(a+5)*12,ifelse(mm2==0,mm8+1,Inf))]
  r[,death:=as.integer(mm2==0&mm8>=start&mm8<interview&mm8<mm4+(a+5)*12)]
  r[,exposure:=(end-start)/12]
  r[exposure>0,.(year,mother,psu,strata,wt,sex=ifelse(mm1==1,'Male','Female'),age=a,
   deaths=death,person_years=exposure,visibility)]
 }))
 attr(z,'visibility_audit')<-audit;z
}
sibling_rates <- function(z,mult=NULL) {
 if(is.null(mult))mult<-rep(1,nrow(z));z<-copy(z)
 stopifnot(length(mult)==nrow(z),all(is.finite(z$wt)&z$wt>0),all(is.finite(mult)&mult>=0))
 z[,ww:=wt*mult]
 rbindlist(lapply(c('direct','visibility_sensitivity'),function(m){
  z[,w:=ww/if(m=='direct')1 else visibility]
  ans<-z[,{
   ok<-all(is.finite(w)&w>=0)&sum(w*person_years)>0
   D<-if(isTRUE(ok))sum(w*deaths)else NA_real_;E<-if(isTRUE(ok))sum(w*person_years)else NA_real_
   .(weighted_deaths=D,weighted_person_years=E,rate_per_1000=1000*D/E,
     reported_deaths=sum(deaths),unresolved_visibility=sum(!is.finite(visibility)),
     estimate_status=if(isTRUE(ok))'estimable'else'not_estimable_missing_visibility_or_exposure')
  },by=.(year,sex,age)]
  set(ans,j='method',value=rep(m,nrow(ans)));ans
 }))
}
sibling_standardised <- function(a) {
 a[,{
  complete<-setequal(age,seq(15,45,5))&&.N==7L&&all(is.finite(rate_per_1000))
  .(equal_age_standardised_rate_per_1000=if(complete)mean(rate_per_1000)else NA_real_,
    probability_15_to_50=if(complete)1-exp(-5*sum(rate_per_1000/1000))else NA_real_,
    estimate_status=if(complete)'estimable'else'not_estimable_incomplete_age_bands')
 },by=.(year,sex,method)]
}
run_sibling_extension <- function() {
 sap<-'neonatal';d<-rbindlist(lapply(c(2008,2013,2018,2024),sibling_long),fill=TRUE)
 z<-sibling_exposure(d)
 publication_table(attr(z,'visibility_audit'),sap,'Table_sibling_visibility_audit','Sibling reporter eligibility audit',
  'Missing or special-code current female ages are reconstructed from supplied birth/interview CMC where available. Unresolved eligibility makes the entire sibship visibility uncertain; it is not set to zero. DHS date imputation uncertainty is not propagated.')
 a<-sibling_rates(z);B<-if(PROFILE=='full')B_EVAL else 30
 suff<-rbindlist(lapply(c('direct','visibility_sensitivity'),function(m){
  q<-copy(z);q[,w:=wt/if(m=='direct')1 else visibility]
  q[,.(D=sum(w*deaths),E=sum(w*person_years)),by=.(year,psu,strata,sex,age)][,method:=m]
 }))
 boot<-lapply(seq_len(B),function(b){
  if(b==1L||b%%25L==0L)log_msg('neonatal sibling bootstrap ',b,'/',B)
  q<-copy(suff);q[,mult:=rescale_mult(q,SEED+b)]
  q[,.(rate_per_1000=1000*sum(D*mult)/sum(E*mult)),by=.(year,sex,age,method)][,replicate:=b]
 })
 r<-rbindlist(boot,use.names=TRUE)
 ci<-r[,{good<-is.finite(rate_per_1000);ok<-sum(good)>=ceiling(.95*B)
  .(lower=if(ok)quantile(rate_per_1000[good],.025)else NA_real_,
    upper=if(ok)quantile(rate_per_1000[good],.975)else NA_real_,successful_bootstraps=sum(good),requested_bootstraps=B)
 },by=.(year,sex,age,method)]
 a<-merge(a,ci,by=c('year','sex','age','method'))
 publication_table(a,sap,'Table_sibling_age_specific_rates','Adult sibling-history mortality rates, seven years before interview',
  'Deaths and person-years use respondent weights. Visibility sensitivity assumes current eligible female reporters and complete reporting; invisible sibships and migration remain unidentified. Unresolved eligibility is explicitly non-estimable. Intervals require at least 95% finite bootstrap draws. Date imputation uncertainty is excluded.')
 review_sibling_uncertainty(a,r,B)
 std<-sibling_standardised(a)
 publication_table(std,sap,'Table_sibling_standardised','Adult rates under a common age standard',
  'Equal weights across all seven five-year age bands, separately by sex. Incomplete age bands prohibit a standardised estimate; missing bands are not dropped. Probabilities assume constant within-band hazards.')
 review_provenance(sap,'sibling_survival',suff,list(window_months=84,bootstrap_draws=B))
 save_plot(ggplot(a[method=='direct'],aes(age,rate_per_1000,color=factor(year)))+geom_line()+geom_point()+facet_wrap(~sex)+labs(x='Age-band lower bound',y='Deaths per 1000 person-years',color='Survey year'),sap,'Figure_sibling_age_specific_rates',9,5)
 write_csv(data.table(module='sibling_survival',status=if(all(a$estimate_status=='estimable')&&all(a$successful_bootstraps>=ceiling(.95*B)))'executed_pending_scientific_review'else'executed_with_nonestimable_cells',time_UTC=format(Sys.time(),tz='UTC',usetz=TRUE)),file.path(OUT,sap,'sibling_extension_status.csv'))
}
run_sibling_survival_extension <- run_sibling_extension
