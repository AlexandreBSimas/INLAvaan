# Read-only compiler receipt; no overrides, no suppression of package-check NOTE.
args<-commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L)
out<-args[1];dir.create(out,recursive=TRUE,showWarnings=FALSE)
keys<-c("CC","CFLAGS","CPPFLAGS","CXX","CXXFLAGS","CXX17","CXX17FLAGS","CXX17STD","LDFLAGS")
R<-file.path(R.home("bin"),"R")
sink(file.path(out,"R-compiler-config.txt"),split=TRUE)
print(sessionInfo())
for(k in keys) {
  cat("\n",k,":\n",sep="")
  print(system2(R,c("CMD","config",k),stdout=TRUE,stderr=TRUE))
}
print(Sys.getenv(c("R_MAKEVARS_USER","R_MAKEVARS_SITE","CC","CXX","CFLAGS","CXXFLAGS","CPPFLAGS","LDFLAGS")))
files<-unique(c(file.path(R.home("etc"),"Makeconf"),file.path(R.home("etc"),"Makevars.site"),
  Sys.getenv("R_MAKEVARS_USER"),Sys.getenv("R_MAKEVARS_SITE"),
  path.expand("~/.R/Makevars"),path.expand(paste0("~/.R/Makevars-",R.version$platform))))
for(f in files[nzchar(files)&file.exists(files)]) {
  cat("\nCONFIG FILE ",f,"\n",sep="")
  a<-readLines(f,warn=FALSE)
  i<-grep("mno-omit-leaf-frame-pointer|^CXX|^CFLAGS|^CPPFLAGS|^LDFLAGS|^CC[[:space:]]*=",a)
  cat(paste(i,a[i],sep=": "),sep="\n")
}
sink()
