# Minimal independent C++17 compilation control. Use only when centrally
# authorized, same R installation and environment; not an INLAvaan check rerun.
args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)==1L)
root<-normalizePath(args[1],mustWork=FALSE);stopifnot(!file.exists(root))
dir.create(root,recursive=TRUE);pkg<-file.path(root,"ivcflagprobe");dir.create(pkg)
dir.create(file.path(pkg,"src"));dir.create(file.path(pkg,"R"))
writeLines(c("Package: ivcflagprobe","Type: Package","Title: Compiler Flag Probe",
  "Version: 0.0.1","Authors@R: person('Reference','Probe',email='probe@example.invalid',role=c('aut','cre'))",
  "Description: Minimal compiler flag control for a development diagnostic.",
  "License: GPL (>= 3)","SystemRequirements: C++17","NeedsCompilation: yes"),file.path(pkg,"DESCRIPTION"))
writeLines("useDynLib(ivcflagprobe)",file.path(pkg,"NAMESPACE"))
writeLines("CXX_STD = CXX17",file.path(pkg,"src","Makevars"))
writeLines("extern \"C\" void ivcflagprobe_dummy(void) {}",file.path(pkg,"src","probe.cpp"))
writeLines("NULL",file.path(pkg,"R","probe.R"))
lib<-file.path(root,"library");dir.create(lib)
r<-file.path(R.home("bin"),"R")
status<-system2(r,c("CMD","INSTALL",paste0("--library=",shQuote(lib)),shQuote(pkg)),
  stdout=file.path(root,"minimal-install.log"),stderr=file.path(root,"minimal-install.log"))
writeLines(as.character(status),file.path(root,"status.txt"))
if(status!=0L)quit(status=status)
