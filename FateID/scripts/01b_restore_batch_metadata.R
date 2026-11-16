base<-"/home/cyf/LGE_review/fate_experiments_20260923/RGCMSN3203_IPCMSN9935_MSNref_harmonyTheta1_adaptFALSE/prepared_allcells"
p<-file.path(base,"prepared","fateid_inputs.rds")
inp<-readRDS(p); md<-inp$metadata
stopifnot(!("batch" %in% colnames(md)),all(grepl("^(new|previous)_",md$sample)))
md$batch<-ifelse(grepl("^new_",md$sample),"new","previous")
inp$metadata<-md
saveRDS(inp,p)
write.csv(as.data.frame(table(group=md$group,batch=md$batch)),file.path(base,"prepared","batch_counts_repaired.csv"),row.names=FALSE)
cat("batch repaired:",paste(names(table(md$batch)),table(md$batch),collapse="; "),"
")