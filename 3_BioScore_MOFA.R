library(mixOmics)
library(data.table)
library(missForest)
library(parallel)
library(BiocParallel) # To enable MulticoreParam function
library(xtable)

svd_score <- function(df){
	svd_decom <- svd(df)
	svd_score <- df %*% svd_decom$v[,1]
	mean_score <- apply(df, 1, mean)
	if (cor(mean_score, svd_score)<0){
		svd_score <- -svd_score
	}
	return(svd_score)
}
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
db_diag$FIBROSE_POUR_DIABLO[db_diag$FIBROSE_POUR_DIABLO=="0/1"] <- 1
db_diag$FIBROSE_POUR_DIABLO[db_diag$FIBROSE_POUR_DIABLO=="3"] <- 2
Var_Y <- "FINAL"
if (Var_Y == "BOM") {
	# Using BM RELECTURE as Y variable
	db_diag <- db_diag[RELECTURE_BOM2 %in% c("TE", "MFP", "preMF"),]
	Y <- as.factor(db_diag$RELECTURE_BOM2)
}else if(Var_Y == "FINAL"){
	# Using Final diagnose of the adjudication commitee as Y variable
	db_diag <- db_diag[NMP_FINAL %in% c("MFP", "PreMF", "TE")]
	Y <- as.factor(db_diag$NMP_FINAL)
}else if(Var_Y == "FIBROSE"){
	# Using niveau de fibrose(fibrosis level) as Y variable
	db_diag <- db_diag[FIBROSE_POUR_DIABLO %in% c("0", "1", "2")]
	Y <- as.factor(db_diag$FIBROSE_POUR_DIABLO)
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

# ###### Manually select variables ########
# db_clin_sel <- db_clin_imp$ximp[, c("MESURE_RATE", "NFS_HB_VAL", "NFS_MYELEMIE_VAL", "CD34_CIRCULANTES_VALEUR", "NFS_PLAQUETTES_VAL")]
# db_muta_sel <- db_muta_vaf[, c("ASXL1_VAF", "JAK2_DRIVER", "CALR_DRIVER", "MPL_DRIVER", "SRSF2_VAF")]
# db_prot_sel <- db_prot[, c("CCL4", "CXCL1", "VEGF.A", "CXCL4.PF4", "EGF",
# 	"IL.1RA", "S100A9", "Osteoprotegerin", "CD25", "Osteopontin", "YKL.40", "CXCL10", "IL1b",
# 	"S100A8_A9", "FGF.23", "TIMP.1")]
# X <- list(clin = db_clin_sel,
# 	muta = db_muta_sel,
# 	prot = db_prot_sel)
# rownames(db_diag) <- db_diag$PATIENT	
# 

###### Manually select variables + group protein data into three ######
db_clin_sel <- db_clin_imp$ximp[, c("MESURE_RATE", "NFS_HB_VAL", "NFS_MYELEMIE_VAL", "CD34_CIRCULANTES_VALEUR", "NFS_PLAQUETTES_VAL")]
db_muta_sel <- db_muta_vaf[, c("ASXL1_VAF", "JAK2_DRIVER", "CALR_DRIVER", "MPL_DRIVER", "SRSF2_VAF")]

# G1 <- c("TIMP.1", "IL1b")
# G2 <- c("CXCL1", "VEGF.A", "CXCL4.PF4", "EGF")
# G3 <-c("IL.1RA", "S100A9", "Osteoprotegerin", "CD25", "Osteopontin",
# 	"YKL.40", "CXCL10", "S100A8_A9", "FGF.23", "CCL4")    
# db_prot_scaled <- apply(db_prot, 2, function(x) {(x - mean(x))/sd(x)})
# 
# Var_G1 <- db_prot_scaled[, G1]
# Var_G2 <- db_prot_scaled[, G2]
# Var_G3 <- db_prot_scaled[, G3]
# db_prot_grouped <- data.frame(matrix(nrow = dim(db_prot_scaled)[1], ncol = 3))
# colnames(db_prot_grouped) <- c("Var_G1", "Var_G2", "Var_G3")
# db_prot_grouped[,"Var_G1"] <- apply(Var_G1, 1, mean)
# db_prot_grouped[,"Var_G2"] <- apply(Var_G2, 1, mean)
# db_prot_grouped[,"Var_G3"] <- apply(Var_G3, 1, mean)

G1 <- c("TIMP.1", "IL1b", "CCL4", "IL.1RA", "CXCL10")
G2 <- c("CXCL1", "VEGF.A", "CXCL4.PF4", "EGF", "IL.8", "Dkk.1", "CCL24")
G3 <-c("S100A9", "Osteoprotegerin", "CD25", "Osteopontin",
	"YKL.40", "S100A8_A9", "FGF.23", "IL.4")
db_prot_scaled <- apply(db_prot, 2, function(x) {(x - mean(x))/sd(x)})

Var_G1 <- db_prot_scaled[, G1]
Var_G2 <- db_prot_scaled[, G2]
Var_G3 <- db_prot_scaled[, G3]

db_prot_grouped <- data.frame(matrix(nrow = dim(db_prot_scaled)[1], ncol = 3))
colnames(db_prot_grouped) <- c("Var_G1", "Var_G2", "Var_G3")

db_prot_grouped[,"Var_G1"] <- svd_score(Var_G1)
db_prot_grouped[,"Var_G2"] <- svd_score(Var_G2)
db_prot_grouped[,"Var_G3"] <- svd_score(Var_G3)


X <- list(clin = db_clin_sel,
	muta = db_muta_sel,
	prot = db_prot_grouped)
rownames(db_diag) <- db_diag$PATIENT	


# ##### Variable selection by diablo ########
# X <- list(clin = db_clin_imp$ximp,
# 	muta = db_muta_vaf,
# 	prot = db_prot)
# rownames(db_diag) <- db_diag$PATIENT

if (Var_Y == "BOM") {
	# Using BM RELECTURE as Y variable
	Y <- as.factor(db_diag$RELECTURE_BOM2)
}else if(Var_Y == "FINAL"){
	# Using Final diagnose of the adjudication commitee as Y variable
	Y <- as.factor(db_diag$NMP_FINAL)
}else if(Var_Y == "FIBROSE"){
	# Using niveau de fibrose(fibrosis level) as Y variable
	Y <- as.factor(db_diag$FIBROSE_POUR_DIABLO)
}

set.seed(113) # for reproducibility
test.keepX <- list(clin = seq(1, dim(X[[1]])[2], 1),
                   muta = seq(1, dim(X[[2]])[2], 1),
                   prot = seq(1, dim(X[[3]])[2], 1))
##############################
# DIABLO_full - the results should be close to clustering
##############################
design <- matrix(1, ncol = length(X), nrow = length(X), 
                dimnames = list(names(X), names(X)))
diag(design) <- 0

# start.time <- Sys.time()
# tune_diablo_bs_maha <- tune.block.splsda(X, Y, ncomp = 2,
# 	test.keepX = test.keepX, design = design,
# 	validation = 'Mfold', folds = 10, nrepeat = 1,
# 	dist = c("mahalanobis.dist"),
# 	progressBar = TRUE)
# end.time <- Sys.time()

start.time <- Sys.time()
tune_diablo_bs_maha <- tune.block.splsda(X, Y, ncomp = 2,
	test.keepX = test.keepX, design = design,
	validation = 'Mfold', folds = 10, nrepeat = 10,
	dist = c("mahalanobis.dist"),
	BPPARAM = SnowParam(workers = 10),
	progressBar = TRUE)
end.time <- Sys.time()
print(paste0("Excecution time: ", end.time - start.time))
saveRDS(tune_diablo_bs_maha, paste0("data/tune_diablo_design1_mahalanobis_", Var_Y, "_manuelv_groupprot.RDS"))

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
tune_diablo_bs <- readRDS(paste0("data/tune_diablo_design1_mahalanobis_", Var_Y, "_manuelv_groupprot.RDS"))
list.keepX <- tune_diablo_bs$choice.keepX
ncomp_keep = tune_diablo_bs$choice.ncomp$ncomp
list.keepX <- lapply(list.keepX, function(x) {x[1:ncomp_keep]})
diablo_bs <- block.splsda(X, Y, ncomp = tune_diablo_bs$choice.ncomp$ncomp, 
                            keepX = list.keepX, design = design)

perf_diablo_bs <- perf(diablo_bs, validation = 'Mfold', folds = 10,
	nrepeat = 5, dist = 'mahalanobis.dist')

WeightedVote_ER <- perf_diablo_bs$WeightedVote.error.rate$mahalanobis.dist
print(xtable(WeightedVote_ER, digits = 4, type="latex"), file=paste0("data/WeightedVote_ER_design1_manuelv_groupprot_", Var_Y, ".tex"))

pdf(file = paste0("graphs/", Var_Y, "/DIABLO_", Var_Y, "_design1/diablo_tune.pdf"))
	plot(tune_diablo_bs, sd = TRUE)
dev.off()   

pdf(file = paste0("graphs/", Var_Y, "/DIABLO_", Var_Y, "_design1/diablo_perf.pdf"))
plot(perf_diablo_bs)
dev.off()

pdf(file = paste0("graphs/", Var_Y, "/DIABLO_", Var_Y, "_design1/diablo_diagnose_comp1.pdf"))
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
pdf(file = paste0("graphs/", Var_Y, "/DIABLO_", Var_Y, "_design1/heatmap_comp1.pdf"))
	cimDiablo(diablo_bs, color.blocks = c('darkorchid', 'brown1', 'lightgreen'), 
		comp = 1, margin=c(8,20), legend.position = "right")
dev.off()
pdf(file = paste0("graphs/", Var_Y, "/DIABLO_", Var_Y, "_design1/heatmap_comp2.pdf"))
	cimDiablo(diablo_bs, color.blocks = c('darkorchid', 'brown1', 'lightgreen'), 
		comp = 2, margin=c(8,20), legend.position = "right")
dev.off()

if(ncomp_keep == 3){
	pdf(file = paste0("graphs/", Var_Y, "/DIABLO_", Var_Y, "_design1/diablo_Indiv_comp23.pdf"), width = 10, height = 8)
		plotIndiv(diablo_bs, ind.names = FALSE, legend = TRUE, asp = 1, comp = c(2,3), 
			  title = 'DIABLO comp 2 - 3')
	dev.off()
	
	pdf(file = paste0("graphs/", Var_Y, "/DIABLO_", Var_Y, "_design1/diablo_arrow_comp23.pdf"),  width = 10, height = 8)
		plotArrow(diablo_bs, ind.names = FALSE, legend = TRUE, asp = 1, comp = c(2,3),
			  title = 'DIABLO comp 2 - 3')
	dev.off()
	
	pdf(file = paste0("graphs/", Var_Y, "/DIABLO_", Var_Y, "_design1/diablo_var_comp23.pdf"))
		plotVar(diablo_bs, var.names = TRUE, style = 'graphics', legend = TRUE, 
			pch = c(16, 17, 15), cex = c(0.5,0.5,0.5), 
			col = c('darkorchid', 'brown1', 'lightgreen'), comp = c(2,3),
			title = 'DIABLO comp 1 - 2')
	dev.off()
	pdf(file = paste0("graphs/", Var_Y, "/DIABLO_", Var_Y, "_design1/diablo_variable_importance_comp3.pdf"))
		plotLoadings(diablo_bs, comp = 3, contrib = 'max', method = 'mean', 
          title = 'DIABLO comp 3')
	dev.off()
	
	pdf(file = paste0("graphs/", Var_Y, "/DIABLO_", Var_Y, "_design1/heatmap_comp3.pdf"))
		cimDiablo(diablo_bs, color.blocks = c('darkorchid', 'brown1', 'lightgreen'), 
			comp = 3, margin=c(8,20), legend.position = "right")
	dev.off()
}
