#!/usr/bin/env Rscript
# Run from the repository root. Reads licensed data only from the local filesystem.
ROOT <- normalizePath(".", mustWork = TRUE)
for (module in c("settings","survey","models","checkpoints","reporting","validation",
                 "survival","extension_reporting","reproductive_audit","sibling_survival",
                 "pregnancy_models","survival_sensitivities")) {
  source(file.path(ROOT, "R", paste0(module, ".R")))
}
stages <- commandArgs(trailingOnly = TRUE)
possible <- c("primary","reproductive_audit","sibling_survival","pregnancy_models","survival_sensitivities")
if (!length(stages)) stages <- possible
if (anyDuplicated(stages) || !all(stages %in% c(possible, "prepare")) ||
    ("prepare" %in% stages && length(stages) > 1)) {
  stop("Choose prepare alone or a sequence of: ", paste(possible,collapse=", "))
}
input_dir <- normalizePath(Sys.getenv("DHS_DATA_DIR", "data"), mustWork = TRUE)
available <- list.files(input_dir, recursive = TRUE, full.names = TRUE)
manifest <- fread(file.path(ROOT, "input_files.csv"))
raw_tables <- new.env(parent = emptyenv())
for (i in seq_len(nrow(manifest))) {
  row <- manifest[i]
  path <- available[toupper(basename(available)) == toupper(row$file)]
  if (length(path) != 1L) stop("Expected exactly one licensed file named ", row$file)
  requested <- strsplit(row$fields, " ", fixed=TRUE)[[1]]
  header <- names(read_sav(path, n_max=0))
  selected <- header[match(requested, tolower(header))]
  if (anyNA(selected)) stop("Missing expected field(s) in ", row$file, ": ",
                             paste(requested[is.na(selected)], collapse=", "))
  x <- as.data.table(read_sav(path, col_select=tidyselect::all_of(selected)))
  setnames(x, tolower(names(x)))
  assign(paste(row$year,row$recode), x, envir=raw_tables)
}
raw <- function(y,r) copy(get(paste(y,r), envir=raw_tables, inherits=FALSE))
# Check the actual IR sampling frame against the BR outcomes before any model fits.
frame08 <- unique(design_fields(raw(2008, "IR"), 2008)[, .(psu, strata)])
birth08 <- unique(design_fields(raw(2008, "BR"), 2008)[, .(psu, strata)])
stopifnot(uniqueN(frame08$strata) == 74L, !anyDuplicated(frame08$psu),
          nrow(fsetdiff(birth08, frame08)) == 0L)
message("Verified 74 state-by-residence strata and the 2008 birth-to-frame PSU mapping.")
births <- rbindlist(lapply(YEARS,make_birth), fill=TRUE)
read_cache <- function(name) {stopifnot(identical(name,"births")); copy(births)}
if (identical(stages,"prepare")) {
  d <- survival_cohort()
  print(d[, .(births=.N, neonatal_deaths=sum(neonatal)), by=year])
  print(survey_frame()[, .(strata=uniqueN(strata),psus=uniqueN(psu)), by=year])
} else {
  # Isolate outputs when inputs, study code, settings or software change.
  versions <- vapply(c("data.table","haven","gbm","glmnet","Rcpp","RcppArmadillo"),function(p)
    if(requireNamespace(p,quietly=TRUE))as.character(packageVersion(p)) else "absent",character(1))
  code <- c(review_code_files(),file.path(ROOT,"src","hazard_epoch.cpp"),file.path(ROOT,"input_files.csv"))
  input_paths <- vapply(manifest$file,function(n) available[toupper(basename(available))==toupper(n)],character(1))
  stamp <- refit_hash(list(code=unname(tools::md5sum(code)),data=unname(tools::md5sum(input_paths)),
                           profile=PROFILE,R=R.version.string,packages=versions,
                           compiled=Sys.getenv("ML_COMPILED_HAZARD","auto")))
  BASE <- file.path(Sys.getenv("NEONATAL_WORK_DIR","work"),stamp)
  OUT <- file.path(BASE,"output",PROFILE)
  dir.create(file.path(BASE,"cache"),recursive=TRUE,showWarnings=FALSE)
  dir.create(file.path(OUT,"neonatal"),recursive=TRUE,showWarnings=FALSE)
  for(stage in stages) {
    if (stage=="primary") {run_neonatal(); next}
    log_msg("Starting ",stage)
    status_path <- file.path(OUT,"neonatal",paste0(stage,"_extension_status.csv"))
    record <- function(status,detail="")write_csv(data.table(module=stage,status=status,detail=detail,
      time_UTC=format(Sys.time(),tz="UTC",usetz=TRUE)),status_path)
    record("running")
    tryCatch(get(paste0("run_",stage,"_extension"))(),error=function(e){
      record("failed",conditionMessage(e));stop(e)
    })
    record("executed_pending_scientific_review")
    review_extension_manifest("neonatal")
  }
  message("Outputs: ",normalizePath(file.path(OUT,"neonatal")))
}
