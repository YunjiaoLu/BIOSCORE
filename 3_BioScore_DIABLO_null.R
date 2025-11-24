library(mixOmics)
library(data.table)
library(missForest)
library(parallel)
library(BiocParallel) # To enable MulticoreParam function
library(xtable)

db_clinique <- as.data.table(
		read.table("data/db_clinique.txt",
		header = TRUE)
)
db_muta_vaf <- as.data.table(
	read.table("data/db_muta_vaf.txt",
		header = TRUE)
)	
db_prot <- as.data.table(
	read.table("data/db_prot.txt",
		header = TRUE)
)
db_diag <- as.data.table(
	read.table("data/db_diag.txt",
		header = TRUE)	
)
setkey(db_muta_vaf, PATIENT) # sort the table by variable PATIENT
setkey(db_clinique, PATIENT)
setkey(db_diag, PATIENT)
db_diag$RELECTURE_BOM_MF[db_diag$RELECTURE_BOM_MF=="0/1"] <- 1
db_diag$RELECTURE_BOM_MF[db_diag$RELECTURE_BOM_MF=="3"] <- 2
Var_Y <- "FIBROSE"
if (Var_Y == "BOM") {
	# Using BM RELECTURE as Y variable
	db_diag <- db_diag[RELECTURE_BOM_cat %in% c("ET", "MFP", "preMF"),]
	Y <- as.factor(db_diag$RELECTURE_BOM_cat)
}else if(Var_Y == "FINAL"){
	# Using Final diagnose of the adjudication commitee as Y variable
	db_diag <- db_diag[NMP_FINAL %in% c("MFP", "PreMF", "TE")]
	Y <- as.factor(db_diag$NMP_FINAL)
}else if(Var_Y == "FIBROSE"){
	# Using niveau de fibrose(fibrosis level) as Y variable
	db_diag <- db_diag[RELECTURE_BOM_MF %in% c("0", "1", "2", "3")]
	Y <- as.factor(db_diag$RELECTURE_BOM_MF)
}



PATIENT_id <- db_diag$PATIENT[is.element(db_diag$PATIENT, db_prot$PATIENT)]
db_clin <- db_clinique[PATIENT %in% PATIENT_id]
db_muta_vaf <- db_muta_vaf[PATIENT %in% PATIENT_id]
db_prot <- db_prot[PATIENT %in% PATIENT_id]
db_diag <- db_diag[PATIENT %in% PATIENT_id]
rownames(db_clin) <- db_clin$PATIENT
db_clin[, PATIENT:=NULL]
db_clin[, CENTRE:=NULL]
db_clin[, NMP_FINAL:=NULL]
rownames(db_muta_vaf) <- db_muta_vaf$PATIENT
db_muta_vaf[, PATIENT:=NULL]
rownames(db_prot) <- db_prot$PATIENT
db_prot[, PATIENT:=NULL]

db_clin <- as.data.frame(db_clin)
db_clin_imp <-missForest(db_clin)
db_muta_vaf <- as.data.frame(db_muta_vaf)
db_prot <- as.data.frame(db_prot)


# Créer K/NRAS : 1 si KRAS OU NRAS muté, 0 sinon
db_muta_vaf$KNRAS_VAF <- ifelse(db_muta_vaf$KRAS_VAF > 0, db_muta_vaf$KRAS_VAF,
  ifelse(db_muta_vaf$NRAS_VAF > 0, db_muta_vaf$NRAS_VAF, 0))
#db_muta_vaf$KNRAS <- ifelse(db_muta_vaf$KRAS > 0 | db_muta_vaf$NRAS > 0, 1, 0)
# Créer SPLICE : 1 si U2AF1 OU ZRSR2 muté, 0 sinon  
db_muta_vaf$SPLICE_VAF <- ifelse(db_muta_vaf$U2AF1_VAF > 0, db_muta_vaf$U2AF1_VAF,
  ifelse(db_muta_vaf$ZRSR2_VAF > 0, db_muta_vaf$ZRSR2_VAF, 0))
#db_muta_vaf$SPLICE_VAF <- ifelse(db_muta_vaf$U2AF1 > 0 | db_muta_vaf$ZRSR2 > 0, 1, 0)


db_muta_vaf <- db_muta_vaf[, colnames(db_muta_vaf)[!(colnames(db_muta_vaf) %in% c("KRAS_VAF", "NRAS_VAF", "U2AF1_VAF", "ZRSR2_VAF"))]]
db_muta_vaf <- db_muta_vaf[, colnames(db_muta_vaf)[apply(db_muta_vaf, 2, var)!=0]]
thresh_nonzero <- dim(db_muta_vaf)[1] - 3
var_nearzero <- rownames(nearZeroVar(db_muta_vaf, thresh_nonzero)$Metrics) # only one mutation among all patients
db_muta_vaf <- db_muta_vaf[, colnames(db_muta_vaf)[!is.element(colnames(db_muta_vaf), var_nearzero)]]


X <- list(clin = db_clin_imp$ximp,
	muta = db_muta_vaf,
	prot = db_prot)
rownames(db_diag) <- db_diag$PATIENT

if (Var_Y == "BOM") {
	# Using BM RELECTURE as Y variable
	Y <- as.factor(db_diag$RELECTURE_BOM_cat)
}else if(Var_Y == "FINAL"){
	# Using Final diagnose of the adjudication commitee as Y variable
	Y <- as.factor(db_diag$NMP_FINAL)
}else if(Var_Y == "FIBROSE"){
	# Using niveau de fibrose(fibrosis level) as Y variable
	Y <- as.factor(db_diag$RELECTURE_BOM_MF)
}

set.seed(113) # for reproducibility
test.keepX <- list(clin = seq(1, 15, 1),
                   muta = seq(1, dim(X[[2]])[2], 1),
                   prot = seq(1, 20, 1))
##############################
# DIABLO_full - the results should be close to clustering
##############################
design <- matrix(1, ncol = length(X), nrow = length(X), 
                dimnames = list(names(X), names(X)))
diag(design) <- 0

start.time <- Sys.time()
tune_diablo_bs_maha <- tune.block.splsda(X, Y, ncomp = 2,
	test.keepX = test.keepX, design = design,
	validation = 'Mfold', folds = 10, nrepeat = 10,
	dist = c("mahalanobis.dist"),
	BPPARAM = SnowParam(workers = 10),
	progressBar = TRUE)
end.time <- Sys.time()
print(paste0("Excecution time: ", end.time - start.time))
saveRDS(tune_diablo_bs_maha, paste0("data/tune_diablo_design1_mahalanobis_", Var_Y, ".RDS"))

# tune_diablo_bs_centro <- tune.block.splsda(X, Y, ncomp = 2,
# 	test.keepX = test.keepX, design = design,
# 	validation = 'Mfold', folds = 10, nrepeat = 1,
# 	dist = c("centroids.dist"),
# 	BPPARAM = MulticoreParam(detectCores()-2),
# 	progressBar = TRUE)
# 	
# saveRDS(tune_diablo_bs_centro, "data/tune_diablo_design1_centro.RDS")

################ Centroid distance - design = 1 ##################
# tune_diablo_bs <- readRDS("data/tune_diablo_design1_centro.RDS")
# list.keepX <- tune_diablo_bs$choice.keepX
# 
# diablo_bs <- block.splsda(X, Y, ncomp = 2, 
#                             keepX = list.keepX, design = design)
# 
# perf_diablo_bs <- perf(diablo_bs, validation = 'Mfold', folds = 10,
# 	nrepeat = 5, dist = 'centroids.dist')
# selectVar(diablo_bs, block = 'clin', comp = 1)
# selectVar(diablo_bs, block = 'muta', comp = 1)
# selectVar(diablo_bs, block = 'prot', comp = 1)
# 
# # Plot of the error rates based on weighted vote
# pdf(file = "graphs/diablo_perf.pdf")
# plot(perf_diablo_bs)
# dev.off()
# pdf(file = "graphs/diablo_diagnose_comp1.pdf")
# 	plotDiablo(diablo_bs, ncomp = 1)
# dev.off()
# pdf(file = "graphs/diablo_diagnose_comp2.pdf")
# 	plotDiablo(diablo_bs, ncomp = 2)
# dev.off()
# pdf(file = "graphs/diablo_Indiv.pdf")
# plotIndiv(diablo_bs, ind.names = FALSE, legend = TRUE, 
#           title = 'TCGA, DIABLO comp 1 - 2')
# dev.off()
# pdf(file = "graphs/diablo_Arrow.pdf")
# plotArrow(diablo_bs, ind.names = FALSE, legend = TRUE, 
#           title = 'TCGA, DIABLO comp 1 - 2')
# dev.off()
# pdf(file = "graphs/diablo_Var.pdf")
# plotVar(diablo_bs, var.names = TRUE, style = 'graphics', legend = TRUE, 
#         pch = c(16, 17, 15), cex = c(0.5,0.5,0.5), 
#         col = c('darkorchid', 'brown1', 'lightgreen'),
#         title = 'TCGA, DIABLO comp 1 - 2')
# dev.off()
# pdf(file = "graphs/diablo_variable_importance_comp1.pdf")
# plotLoadings(diablo_bs, comp = 1, contrib = 'max', method = 'median')
# dev.off()
# pdf(file = "graphs/diablo_variable_importance_comp2.pdf")
# plotLoadings(diablo_bs, comp = 2, contrib = 'max', method = 'median')
# dev.off()
# pdf(file = "graphs/diablo_auc_muta.pdf")
# auc.diablo_bs <- auroc(diablo_bs, roc.block = "muta", roc.comp = 2,
#                    print = FALSE)
# dev.off()
# pdf(file = "graphs/diablo_auc_prot.pdf")
# auc.diablo_bs <- auroc(diablo_bs, roc.block = "prot", roc.comp = 2,
#                    print = FALSE)
# dev.off()
# pdf(file = "graphs/diablo_auc_clin.pdf")
# auc.diablo_bs <- auroc(diablo_bs, roc.block = "clin", roc.comp = 2,
#                    print = FALSE)
# dev.off() 
################ Mahalanobis distance - design = 1 ##################
tune_diablo_bs <- readRDS(paste0("data/tune_diablo_design1_mahalanobis_", Var_Y, ".RDS"))
list.keepX <- tune_diablo_bs$choice.keepX

diablo_bs <- block.splsda(X, Y, ncomp = 2, 
                            keepX = list.keepX, design = design)

perf_diablo_bs <- perf(diablo_bs, validation = 'Mfold', folds = 10,
	nrepeat = 5, dist = 'mahalanobis.dist')

WeightedVote_ER <- perf_diablo_bs$WeightedVote.error.rate$mahalanobis.dist
write.txt(xtable(WeightedVote_ER, digits = 4), type = "latex",
	file = paste0("data/WeightedVote_ER_design1_", Var_Y, ".txt")
)
# Plot of the error rates based on weighted vote
pdf(file = paste0("graphs/", Var_Y, "/DIABLO_", Var_Y, "_design1/diablo_perf.pdf"))
plot(perf_diablo_bs)
dev.off()

pdf(file = paste0("graphs/", Var_Y, "/DIABLO_", Var_Y, "_design1/graphs/diablo_diagnose_comp1.pdf"))
	plotDiablo(diablo_bs, ncomp = 1)
dev.off()
pdf(file = paste0("graphs/", Var_Y, "/DIABLO_", Var_Y, "_design1/diablo_diagnose_comp2.pdf"))
	plotDiablo(diablo_bs, ncomp = 2)
dev.off()
pdf(file = paste0("graphs/", Var_Y, "/DIABLO_", Var_Y, "_design1/diablo_Indiv.pdf"))
plotIndiv(diablo_bs, ind.names = FALSE, legend = TRUE, 
          title = 'TCGA, DIABLO comp 1 - 2')
dev.off()
pdf(file = paste0("graphs/", Var_Y, "/DIABLO_", Var_Y, "_design1/diablo_Arrow.pdf"))
plotArrow(diablo_bs, ind.names = FALSE, legend = TRUE, 
          title = 'TCGA, DIABLO comp 1 - 2')
dev.off()
pdf(file = paste0("graphs/", Var_Y, "/DIABLO_", Var_Y, "_design1/diablo_Var.pdf"))
plotVar(diablo_bs, var.names = TRUE, style = 'graphics', legend = TRUE, 
        pch = c(16, 17, 15), cex = c(0.5,0.5,0.5), 
        col = c('darkorchid', 'brown1', 'lightgreen'),
        title = 'TCGA, DIABLO comp 1 - 2')
dev.off()
pdf(file = paste0("graphs/", Var_Y, "/DIABLO_", Var_Y, "_design1/diablo_variable_importance_comp1.pdf"))
plotLoadings(diablo_bs, comp = 1, contrib = 'max', method = 'mean')
dev.off()
pdf(file = paste0("graphs/", Var_Y, "/DIABLO_", Var_Y, "_design1/diablo_variable_importance_comp2.pdf"))
plotLoadings(diablo_bs, comp = 2, contrib = 'max', method = 'mean')
dev.off()
pdf(file = paste0("graphs/", Var_Y, "/DIABLO_", Var_Y, "_design1/diablo_auc_muta.pdf"))
auc.diablo_bs <- auroc(diablo_bs, roc.block = "muta", roc.comp = 2,
                   print = FALSE)
dev.off()
pdf(file = paste0("graphs/", Var_Y, "/DIABLO_", Var_Y, "_design1/diablo_auc_prot.pdf"))
auc.diablo_bs <- auroc(diablo_bs, roc.block = "prot", roc.comp = 2,
                   print = FALSE)
dev.off()
pdf(file = paste0("graphs/", Var_Y, "/DIABLO_", Var_Y, "_design1/diablo_auc_clin.pdf"))
auc.diablo_bs <- auroc(diablo_bs, roc.block = "clin", roc.comp = 2,
                   print = FALSE)
dev.off() 



##############################
# DIABLO_null - the results should be close to lasso
##############################
design <- matrix(0, ncol = length(X), nrow = length(X), 
                dimnames = list(names(X), names(X)))
diag(design) <- 0

start.time <- Sys.time()
tune_diablo_bs_maha <- tune.block.splsda(X, Y, ncomp = 2,
	test.keepX = test.keepX, design = design,
	validation = 'Mfold', folds = 10, nrepeat = 10,
	dist = "mahalanobis.dist",
	BPPARAM = SnowParam(workers = 10),
	progressBar = TRUE)
end.time <- Sys.time()
print(paste0("Excecution time (10 workers): ", end.time - start.time))
saveRDS(tune_diablo_bs_maha, paste0("data/tune_diablo_design0_mahalanobis_", Var_Y, ".RDS"))

# start.time <- Sys.time()
# tune_diablo_bs_centro <- tune.block.splsda(X, Y, ncomp = 2,
# 	test.keepX = test.keepX, design = design,
# 	validation = 'Mfold', folds = 10, nrepeat = 1,
# 	dist = c("centroids.dist"),
# 	BPPARAM = MulticoreParam(detectCores()-2),
# 	progressBar = TRUE)
# end.time <- Sys.time()
# print(paste0("Excecution time (12 workers): ", end.time - start.time))
# saveRDS(tune_diablo_bs_centro, "data/tune_diablo_design0_centro.RDS")

# ################ Centroid distance - design = 0 ##################
# tune_diablo_bs <- readRDS("data/tune_diablo_design0_centro.RDS")
# list.keepX <- tune_diablo_bs$choice.keepX
# 
# diablo_bs <- block.splsda(X, Y, ncomp = 2, 
#                             keepX = list.keepX, design = design)
# 
# perf_diablo_bs <- perf(diablo_bs, validation = 'Mfold', folds = 10,
# 	nrepeat = 5, dist = 'centroids.dist')
# selectVar(diablo_bs, block = 'clin', comp = 1)
# selectVar(diablo_bs, block = 'muta', comp = 1)
# selectVar(diablo_bs, block = 'prot', comp = 1)
# 
# # Plot of the error rates based on weighted vote
# pdf(file = "graphs/diablo_perf.pdf")
# plot(perf_diablo_bs)
# dev.off()
# 
# pdf(file = "graphs/diablo_diagnose_comp1.pdf")
# 	plotDiablo(diablo_bs, ncomp = 1)
# dev.off()
# pdf(file = "graphs/diablo_diagnose_comp2.pdf")
# 	plotDiablo(diablo_bs, ncomp = 2)
# dev.off()
# pdf(file = "graphs/diablo_Indiv.pdf")
# plotIndiv(diablo_bs, ind.names = FALSE, legend = TRUE, 
#           title = 'TCGA, DIABLO comp 1 - 2')
# dev.off()
# pdf(file = "graphs/diablo_Arrow.pdf")
# plotArrow(diablo_bs, ind.names = FALSE, legend = TRUE, 
#           title = 'TCGA, DIABLO comp 1 - 2')
# dev.off()
# pdf(file = "graphs/diablo_Var.pdf")
# plotVar(diablo_bs, var.names = TRUE, style = 'graphics', legend = TRUE, 
#         pch = c(16, 17, 15), cex = c(0.5,0.5,0.5), 
#         col = c('darkorchid', 'brown1', 'lightgreen'),
#         title = 'TCGA, DIABLO comp 1 - 2')
# dev.off()
# pdf(file = "graphs/diablo_variable_importance_comp1.pdf")
# plotLoadings(diablo_bs, comp = 1, contrib = 'max', method = 'median')
# dev.off()
# pdf(file = "graphs/diablo_variable_importance_comp2.pdf")
# plotLoadings(diablo_bs, comp = 2, contrib = 'max', method = 'median')
# dev.off()
# pdf(file = "graphs/diablo_auc_muta.pdf")
# auc.diablo_bs <- auroc(diablo_bs, roc.block = "muta", roc.comp = 2,
#                    print = FALSE)
# dev.off()
# pdf(file = "graphs/diablo_auc_prot.pdf")
# auc.diablo_bs <- auroc(diablo_bs, roc.block = "prot", roc.comp = 2,
#                    print = FALSE)
# dev.off()
# pdf(file = "graphs/diablo_auc_clin.pdf")
# auc.diablo_bs <- auroc(diablo_bs, roc.block = "clin", roc.comp = 2,
#                    print = FALSE)
# dev.off() 

################ Mahalanobis distance - design = 0 ##################
tune_diablo_bs <- readRDS(paste0("data/tune_diablo_design0_mahalanobis_", Var_Y, ".RDS"))
list.keepX <- tune_diablo_bs$choice.keepX

diablo_bs <- block.splsda(X, Y, ncomp = 2, 
                            keepX = list.keepX, design = design)

perf_diablo_bs <- perf(diablo_bs, validation = 'Mfold', folds = 10,
	nrepeat = 5, dist = 'mahalanobis.dist')

# Plot of the error rates based on weighted vote
pdf(file = paste0("graphs/", Var_Y, "/DIABLO_", Var_Y, "_design0/diablo_perf.pdf"))
plot(perf_diablo_bs)
dev.off()
pdf(file = paste0("graphs/", Var_Y, "/DIABLO_", Var_Y, "_design0/diablo_diagnose_comp1.pdf"))
	plotDiablo(diablo_bs, ncomp = 1)
dev.off()
pdf(file = paste0("graphs/", Var_Y, "/DIABLO_", Var_Y, "_design0/diablo_diagnose_comp2.pdf"))
	plotDiablo(diablo_bs, ncomp = 2)
dev.off()
pdf(file = paste0("graphs/", Var_Y, "/DIABLO_", Var_Y, "_design0/diablo_Indiv.pdf"))
plotIndiv(diablo_bs, ind.names = FALSE, legend = TRUE, 
          title = 'TCGA, DIABLO comp 1 - 2')
dev.off()
pdf(file = paste0("graphs/", Var_Y, "/DIABLO_", Var_Y, "_design0/diablo_Arrow.pdf"))
plotArrow(diablo_bs, ind.names = FALSE, legend = TRUE, 
          title = 'TCGA, DIABLO comp 1 - 2')
dev.off()
pdf(file = paste0("graphs/", Var_Y, "/DIABLO_", Var_Y, "_design0/diablo_Var.pdf"))
plotVar(diablo_bs, var.names = TRUE, style = 'graphics', legend = TRUE, 
        pch = c(16, 17, 15), cex = c(0.5,0.5,0.5), 
        col = c('darkorchid', 'brown1', 'lightgreen'),
        title = 'TCGA, DIABLO comp 1 - 2')
dev.off()
pdf(file = paste0("graphs/", Var_Y, "/DIABLO_", Var_Y, "_design0/diablo_variable_importance_comp1.pdf"))
plotLoadings(diablo_bs, comp = 1, contrib = 'max', method = 'mean')
dev.off()
pdf(file = paste0("graphs/", Var_Y, "/DIABLO_", Var_Y, "_design0/diablo_variable_importance_comp2.pdf"))
plotLoadings(diablo_bs, comp = 2, contrib = 'max', method = 'mean')
dev.off()
pdf(file = paste0("graphs/", Var_Y, "/DIABLO_", Var_Y, "_design0/diablo_auc_muta.pdf"))
auc.diablo_bs <- auroc(diablo_bs, roc.block = "muta", roc.comp = 2,
                   print = FALSE)
dev.off()
pdf(file = paste0("graphs/", Var_Y, "/DIABLO_", Var_Y, "_design0/diablo_auc_prot.pdf"))
auc.diablo_bs <- auroc(diablo_bs, roc.block = "prot", roc.comp = 2,
                   print = FALSE)
dev.off()
pdf(file = paste0("graphs/", Var_Y, "/DIABLO_", Var_Y, "_design0/diablo_auc_clin.pdf"))
auc.diablo_bs <- auroc(diablo_bs, roc.block = "clin", roc.comp = 2,
                   print = FALSE)
dev.off() 

WeightedVote_ER <- perf_diablo_bs$WeightedVote.error.rate$mahalanobis.dist
write.txt(xtable(WeightedVote_ER, digits = 4), type = "latex",
	file = "data/WeightedVote_ER_design0_", Var_Y, ".txt")
)


# #############################
# # Summary models
# #############################
# summary_er <- data.frame(
#   Models = c(rep(c("PLSDA", "sPLSDA"), each = 3), "DIABLO full", "DIABLO null"),
#   Block = c(rep(c("Mutation", "Clinic", "Protein"), times = 2), NA, NA),
#   Value = c(0.4112573,0.4316667,0.532426,0.4447953,0.3727266,0.5295343, 
#   0.342273, 0.3126419)
# )
# pdf(file="graphs/summary_error_rate.pdf")
# ggplot(summary_er, aes(x = Models, y = Value, fill = Block)) +
#   geom_bar(stat = "identity", position = "dodge") +
#   labs(fill = "block") +
#   theme_minimal()
# dev.off()