# Shared R12 host reporting helper. Never flatten/list-coerce testthat results.
write_test_report <- function(result, directory) {
  stopifnot(dir.exists(directory))
  rds <- file.path(directory,"testthat.rds")
  csv <- file.path(directory,"results.csv")
  schema <- file.path(directory,"report-schema.tsv")
  if(any(file.exists(c(rds,csv,schema)))) stop("refuse to overwrite evidence")
  saveRDS(result,rds) # Preserve complete results before any CSV processing.
  d <- as.data.frame(result)
  required <- c("file","context","test","nb","failed","skipped","error",
                "warning","user","system","real","passed")
  if(anyDuplicated(names(d)) || !all(required %in% names(d)))
    stop("unknown testthat result schema")
  scalar <- vapply(d,function(x)is.atomic(x)&&is.null(dim(x))&&length(x)==nrow(d),logical(1))
  if(!all(scalar[required])) stop("required diagnostic columns are not scalar")
  # Preserve every scalar column; nested result objects remain verbatim in RDS.
  utils::write.table(data.frame(column=names(d),type=vapply(d,typeof,""),
    in_csv=unname(scalar)),schema,sep="\t",quote=TRUE,row.names=FALSE)
  s <- d[,scalar,drop=FALSE]
  if(!nrow(s)||anyNA(s[,required,drop=FALSE])||
     anyDuplicated(s[,c("file","context","test"),drop=FALSE]))
    stop("missing or ambiguous required diagnostics")
  counts <- c("nb","failed","skipped","error","warning","passed")
  for(k in counts) {
    x<-s[[k]]
    if(!(is.numeric(x)||is.logical(x))||any(!is.finite(x)|x<0|x!=floor(x)))
      stop("invalid diagnostic count: ",k)
  }
  tmp <- tempfile(tmpdir=directory)
  on.exit(unlink(tmp),add=TRUE)
  utils::write.csv(s,tmp,row.names=FALSE)
  if(!file.rename(tmp,csv))stop("cannot commit scalar CSV")
  s
}
