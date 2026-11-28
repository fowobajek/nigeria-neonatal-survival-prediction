suppressPackageStartupMessages({library(data.table);library(haven);library(ggplot2);library(survey);library(jsonlite)})
options(survey.lonely.psu='adjust', survey.adjust.domain.lonely=TRUE, warn=1)
PROFILE <- Sys.getenv('ML_PROFILE','full')
stopifnot(PROFILE %in% c('full','integration'))
SEED <- 20261117L;set.seed(SEED)
B_EVAL <- if(PROFILE=='full') 1000L else 30L
B_REFIT <- if(PROFILE=='full') 200L else 2L
N_SEEDS <- if(PROFILE=='full') 5L else 1L
NN_MAX <- if(PROFILE=='full') 300L else 5L
TUNE_N <- if(PROFILE=='full') 30L else 2L
CORES <- as.integer(Sys.getenv('ML_CORES','3'))
data.table::setDTthreads(CORES)
YEARS <- c(1990,2003,2008,2013,2018,2024)
log_msg <- function(...) message(format(Sys.time(),'%H:%M:%S '),...)
write_csv <- function(x,path) {dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE);fwrite(as.data.table(x),path,na='NA')}
wm <- function(x,w) {i<-is.finite(x)&is.finite(w)&w>0;if(!any(i))return(NA_real_);sum(x[i]*w[i])/sum(w[i])}
neff <- function(w) sum(w)^2/sum(w^2)
num <- function(x) as.numeric(haven::zap_labels(x))
getn <- function(d,v) if(v %in% names(d)) num(d[[v]]) else rep(NA_real_,nrow(d))
getlab <- function(d,v) if(v %in% names(d)) as.character(haven::as_factor(d[[v]])) else rep(NA_character_,nrow(d))
state_name <- function(x) {x<-tools::toTitleCase(tolower(trimws(x)));x[grepl('abuja|^fct',x,ignore.case=TRUE)]<-'FCT';x}
key <- function(...) do.call(paste,c(list(...),sep=':'))
assert_unique <- function(d,cols,label) {if(anyDuplicated(d[,..cols]))stop('Non-unique ',label,' key: ',paste(cols,collapse=','));invisible(TRUE)}
join_safe <- function(x,y,by,label) {assert_unique(y,by,label);n<-nrow(x);z<-merge(x,y,by=by,all.x=TRUE,sort=FALSE,suffixes=c('','.joined'));stopifnot(nrow(z)==n);z}
weights_round <- function(d,w='wt') {a<-d[[w]];a/ave(a,d$year,FUN=sum)/length(unique(d$year))}
flow_add <- function(sap,stage,d) {r<-data.table(stage=stage,n=nrow(d),psus=uniqueN(d$psu),events=if('y'%in%names(d))sum(d$y==1,na.rm=TRUE)else NA_integer_);p<-file.path(OUT,sap,'cohort_flow.csv');fwrite(r,p,append=file.exists(p));invisible(r)}
save_plot <- function(p,sap,name,w=7,h=5) {if(PROFILE=='integration')p<-p+labs(caption=paste(p$labels$caption,'INTEGRATION RUN — not final inference'));for(ext in c('pdf','png'))ggsave(file.path(OUT,sap,paste0(name,'.',ext)),p,device=if(ext=='pdf')grDevices::cairo_pdf else 'png',width=w,height=h,dpi=600,bg='white',limitsize=FALSE)}
theme_set(theme_bw(base_size=11)+theme(panel.grid.minor=element_blank(),plot.title=element_text(face='bold'),legend.position='bottom'))
