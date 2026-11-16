root <- "/home/cyf/LGE_review/hirechical_anno"
out <- "/home/cyf/LGE_review/fate_experiments_20260923/RGCMSN3203_IPCMSN9935_MSNref_harmonyTheta1_adaptFALSE/prepared_allcells"
paths <- c(RGC="/home/cyf/LGE_review/fate_experiments_20260923/RGCMSN3203_IPCMSN9935_MSNref_harmonyTheta1_adaptFALSE/inputs/RGC_MSN_only_3203.rds",IPC="/home/cyf/LGE_review/fate_experiments_20260923/RGCMSN3203_IPCMSN9935_MSNref_harmonyTheta1_adaptFALSE/inputs/IPC_MSN_only_9935.rds",D1="/home/cyf/LGE_review/hirechical_anno/final_versions_0901_real/D1_MSN_0901.rds",D2="/home/cyf/LGE_review/hirechical_anno/final_versions_0901_real/D2_MSN_0901.rds")
seed <- 12345L
n_early <- 1500L
n_terminal <- 750L
all_cells <- TRUE
fate_levels <- c("D1 striosome","D1 matrix","D2 striosome","D2 matrix")
