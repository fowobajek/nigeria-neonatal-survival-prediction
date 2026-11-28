# Refresh Neonatal survival source crosswalks without running the other SAP audits.
run_reproductive_audit_extension <- function() {
 sap<-'neonatal';gr<-raw(2024,'GR');nr<-raw(2024,'NR');kr<-raw(2024,'KR')
 grkey<-key(gr$caseid,getn(gr,'pidx'));nrkey<-key(nr$caseid,getn(nr,'pidx'))
 if(anyDuplicated(grkey)||anyDuplicated(nrkey))stop('Non-unique GR/NR pregnancy-record keys')
 idx<-match(nrkey,grkey);if(anyNA(idx))stop('NR records do not all match GR')
 g<-data.table(mother=key(2024,gr$caseid),pidx=getn(gr,'pidx'),midx=getn(gr,'midx'),
  cmc=getn(gr,'p3'),outcome=getn(gr,'p32'),plurality=getn(gr,'p0'),age_month=getn(gr,'v008')-getn(gr,'p3'))
 in_window<-is.finite(g$age_month)&g$age_month>=0&g$age_month<60
 recent_records<-sum(in_window);g<-g[in_window&outcome%in%1:4]
 g[,pregnancy_key:=ifelse(plurality>0,key(mother,cmc,'multiple'),key(mother,pidx,'single'))]
 if(anyNA(g$pregnancy_key))stop('Unresolved plurality prevents pregnancy grouping')
 g[,mixed_outcomes:=uniqueN(outcome)>1,by=pregnancy_key];pg<-g[!duplicated(pregnancy_key)]
 n<-c(nrow(gr),recent_records,nrow(g),nrow(pg),sum(pg$mixed_outcomes),sum(!pg$mixed_outcomes),
  nrow(nr),sum(getn(nr,'m15')==getn(gr,'m15')[idx],na.rm=TRUE))
 publication_table(data.table(source=c('GR all outcome records','GR records at 0–59 completed months',
  'Recent records with outcome code 1–4','Grouped recent pregnancies','Mixed-outcome pregnancies excluded',
  'Eligible pregnancy-model rows','NR records uniquely linked to GR','NR/GR delivery-setting agreements where both recorded'),n=n),
  sap,'Table_pregnancy_crosswalk','Pregnancy and care source overlap',
  'The model and audit use the same nonnegative 0–59-month window and outcome codes 1–4. Multiple-fetus records are grouped within mother and month. Mixed-outcome pregnancies are excluded from classification. NR and GR overlap and are not counted as separate pregnancies.')
 a<-data.table(k=key(gr$caseid,getn(gr,'midx')),index=getn(gr,'midx'),cmc=getn(gr,'p3'),outcome=getn(gr,'p32'))
 a<-a[outcome==1&is.finite(index)];ambiguous<-a[,.(n=.N),by=k][n>1,k]
 unique_a<-a[!k%in%ambiguous]
 b<-data.table(k=key(kr$caseid,getn(kr,'midx')),index=getn(kr,'midx'),cmc=getn(kr,'b3'))
 j<-match(b$k,unique_a$k);matched<-is.finite(b$index)&!is.na(j)
 publication_table(data.table(KR_records=nrow(b),linked_uniquely=sum(matched),
  ambiguous_GR_keys=length(ambiguous),KR_with_ambiguous_key=sum(b$k%in%ambiguous),
  KR_missing_care_index=sum(!is.finite(b$index)),KR_unmatched=sum(!matched),
  date_comparisons=sum(matched&is.finite(b$cmc)&is.finite(unique_a$cmc[j])),
  date_disagreements=sum(matched&b$cmc!=unique_a$cmc[j],na.rm=TRUE)),sap,'Table_livebirth_crosswalk',
  'KR–GR live-birth care-index crosswalk','MIDX is a care index, not an assumed equality of BIDX and PIDX. Ambiguous keys are reported and excluded from unique linkage; all KR records remain in the audit denominator.')
 sr<-raw(2024,'SR');z<-data.table(sex=getn(sr,'mm1'),alive=getn(sr,'mm2'),birth=getn(sr,'mm4'),death=getn(sr,'mm8'),interview=getn(sr,'v008'))
 tab<-z[,.(reported_siblings=.N,valid_sex_reports=if(sex[1]%in%1:2).N else 0L,
  surviving_reports=sum(alive==1,na.rm=TRUE),deceased_reports=sum(alive==0,na.rm=TRUE),
  known_birth_CMC=sum(is.finite(birth)&birth>0&birth<=interview,na.rm=TRUE),
  valid_death_CMC=sum(alive==0&is.finite(death)&death>=birth&death<=interview,na.rm=TRUE)),by=sex]
 publication_table(tab,sap,'Table_sibling_reporting','2024 sibling reporting completeness',
  'Reporting counts only, not mortality rates. Date-validity rules align with the separate sibling-survival extension; that extension reports exposure, visibility, standardisation and uncertainty.')
 review_provenance(sap,'reproductive_audit',g,list(pregnancy_rows=sum(!pg$mixed_outcomes),sibling_audit=review_vectors(tab)))
 review_scope(sap,'Reproductive source overlap and reporting audit','executed_secondary','Current GR/NR/KR/SR crosswalks; explicit date, outcome and ambiguity rules; no duplicate-person pooling.')
}
