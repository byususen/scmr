library(scmr); a <- new.env(parent=globalenv())
for (nm in c("config","io","evaluate","summarize","run")) sys.source(system.file("simulation",paste0(nm,".R"),package="scmr"),a)
path <- tempfile("study-"); cfg <- a$article_config("smoke",path,scenarios="global",n_obs=75L,n_new=3L,G=1L,n_active=1L,n_inactive=1L,nfolds=3L)
txt <- list(); h <- a$article_hash
a$article_hash <- function(o) { t <- deparse(o, control=c("keepNA","keepInteger","digits17")); txt[[length(txt)+1]] <<- t; h(o) }
o1 <- a$article_open(cfg); o2 <- a$article_open(cfg); cat(o1,"\n",o2,"\n")
r <- try(a$article_open(within(cfg, resume <- FALSE))); print(r)
for (k in 2:length(txt)) { n <- min(length(txt[[1]]),length(txt[[k]])); i <- which(txt[[1]][1:n]!=txt[[k]][1:n]); cat(k,length(txt[[1]]),length(txt[[k]]),"differences",length(i),"\n"); for(j in head(i,4)) cat(" A:",txt[[1]][j],"\n B:",txt[[k]][j],"\n") }
cat(tempdir(), dir.exists(o1), dir.exists(path), "\n"); print(list.files(path))
