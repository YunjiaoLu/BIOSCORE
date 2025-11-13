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
#db_diag <- db_diag[RELECTURE_BOM_MF %in% c(0,1,2,3),]
db_diag <- db_diag[RELECTURE_BOM_cat %in% c("ET", "MFP", "preMF"),]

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
var_nearzero <- rownames(nearZeroVar(db_muta_vaf,81)$Metrics) # only one mutation among all patients
db_muta_vaf <- db_muta_vaf[, colnames(db_muta_vaf)[!is.element(colnames(db_muta_vaf), var_nearzero)]]


X <- list(clin = db_clin_imp$ximp,
	muta = db_muta_vaf,
	prot = db_prot)
rownames(db_diag) <- db_diag$PATIENT
Y <- as.factor(db_diag$RELECTURE_BOM_cat)


set.seed(113) # for reproducibility
test.keepX <- list(clin = seq(1, 15, 1),
                   muta = seq(1, 11, 1),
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
saveRDS(tune_diablo_bs_maha, "data/tune_diablo_design1_mahalanobis.RDS")

tune_diablo_bs_centro <- tune.block.splsda(X, Y, ncomp = 2,
	test.keepX = test.keepX, design = design,
	validation = 'Mfold', folds = 10, nrepeat = 1,
	dist = c("centroids.dist"),
	BPPARAM = MulticoreParam(detectCores()-2),
	progressBar = TRUE)
	
saveRDS(tune_diablo_bs_centro, "data/tune_diablo_design1_centro.RDS")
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
saveRDS(tune_diablo_bs_maha, "data/tune_diablo_design0_mahalanobis.RDS")

start.time <- Sys.time()
tune_diablo_bs_centro <- tune.block.splsda(X, Y, ncomp = 2,
	test.keepX = test.keepX, design = design,
	validation = 'Mfold', folds = 10, nrepeat = 1,
	dist = c("centroids.dist"),
	BPPARAM = MulticoreParam(detectCores()-2),
	progressBar = TRUE)
end.time <- Sys.time()
print(paste0("Excecution time (12 workers): ", end.time - start.time))
	

saveRDS(tune_diablo_bs_centro, "data/tune_diablo_design0_centro.RDS")


diablo_bs <- block.plsda(X, Y, ncomp = 2, design = design)
# diablo doesnt accept categorical variables

# > names(perf_diablo_bs)
#  [1] "error.rate"                     "error.rate.sd"                 
#  [3] "error.rate.all"                 "error.rate.per.class"          
#  [5] "error.rate.per.class.sd"        "error.rate.per.class.all"      
#  [7] "predict"                        "class"                         
#  [9] "features"                       "AveragedPredict.class"         
# [11] "AveragedPredict.error.rate"     "AveragedPredict.error.rate.sd" 
# [13] "AveragedPredict.error.rate.all" "WeightedPredict.class"         
# [15] "WeightedPredict.error.rate"     "WeightedPredict.error.rate.sd" 
# [17] "WeightedPredict.error.rate.all" "MajorityVote"                  
# [19] "MajorityVote.error.rate"        "MajorityVote.error.rate.sd"    
# [21] "MajorityVote.error.rate.all"    "WeightedVote"                  
# [23] "WeightedVote.error.rate"        "WeightedVote.error.rate.sd"    
# [25] "WeightedVote.error.rate.all"    "weights"                       
# [27] "meth"                           "call"                          
# [29] "crit"                           "choice.ncomp"   
#perf.diablo.tcga$error.rate  # Lists the different types of error rates


################ Centroid distance - design = 1 ##################
tune_diablo_bs <- readRDS("data/tune_diablo_design1_centro.RDS")
list.keepX <- tune_diablo_bs$choice.keepX

diablo_bs <- block.splsda(X, Y, ncomp = 2, 
                            keepX = list.keepX, design = design)

perf_diablo_bs <- perf(diablo_bs, validation = 'Mfold', folds = 10,
	nrepeat = 5, dist = 'centroids.dist')
selectVar(diablo_bs, block = 'clin', comp = 1)
selectVar(diablo_bs, block = 'muta', comp = 1)
selectVar(diablo_bs, block = 'prot', comp = 1)

# Plot of the error rates based on weighted vote
pdf(file = "graphs/diablo_perf.pdf")
plot(perf_diablo_bs)
dev.off()
pdf(file = "graphs/diablo_diagnose_comp1.pdf")
	plotDiablo(diablo_bs, ncomp = 1)
dev.off()
pdf(file = "graphs/diablo_diagnose_comp2.pdf")
	plotDiablo(diablo_bs, ncomp = 2)
dev.off()
pdf(file = "graphs/diablo_Indiv.pdf")
plotIndiv(diablo_bs, ind.names = FALSE, legend = TRUE, 
          title = 'TCGA, DIABLO comp 1 - 2')
dev.off()
pdf(file = "graphs/diablo_Arrow.pdf")
plotArrow(diablo_bs, ind.names = FALSE, legend = TRUE, 
          title = 'TCGA, DIABLO comp 1 - 2')
dev.off()
pdf(file = "graphs/diablo_Var.pdf")
plotVar(diablo_bs, var.names = TRUE, style = 'graphics', legend = TRUE, 
        pch = c(16, 17, 15), cex = c(0.5,0.5,0.5), 
        col = c('darkorchid', 'brown1', 'lightgreen'),
        title = 'TCGA, DIABLO comp 1 - 2')
dev.off()
pdf(file = "graphs/diablo_variable_importance_comp1.pdf")
plotLoadings(diablo_bs, comp = 1, contrib = 'max', method = 'median')
dev.off()
pdf(file = "graphs/diablo_variable_importance_comp2.pdf")
plotLoadings(diablo_bs, comp = 2, contrib = 'max', method = 'median')
dev.off()
pdf(file = "graphs/diablo_auc_muta.pdf")
auc.diablo_bs <- auroc(diablo_bs, roc.block = "muta", roc.comp = 2,
                   print = FALSE)
dev.off()
pdf(file = "graphs/diablo_auc_prot.pdf")
auc.diablo_bs <- auroc(diablo_bs, roc.block = "prot", roc.comp = 2,
                   print = FALSE)
dev.off()
pdf(file = "graphs/diablo_auc_clin.pdf")
auc.diablo_bs <- auroc(diablo_bs, roc.block = "clin", roc.comp = 2,
                   print = FALSE)
dev.off() 
################ Mahalanobis distance - design = 1 ##################
tune_diablo_bs <- readRDS("data/tune_diablo_design1_mahalanobis.RDS")
list.keepX <- tune_diablo_bs$choice.keepX

diablo_bs <- block.splsda(X, Y, ncomp = 2, 
                            keepX = list.keepX, design = design)

perf_diablo_bs <- perf(diablo_bs, validation = 'Mfold', folds = 10,
	nrepeat = 5, dist = 'mahalanobis.dist')

WeightedVote_ER <- perf_diablo_bs$WeightedVote.error.rate$mahalanobis.dist
print(xtable(WeightedVote_ER, digits = 4), type = "latex")

# Plot of the error rates based on weighted vote
pdf(file = "graphs/diablo_perf.pdf")
plot(perf_diablo_bs)
dev.off()

pdf(file = "graphs/diablo_diagnose_comp1.pdf")
	plotDiablo(diablo_bs, ncomp = 1)
dev.off()
pdf(file = "graphs/diablo_diagnose_comp2.pdf")
	plotDiablo(diablo_bs, ncomp = 2)
dev.off()
pdf(file = "graphs/diablo_Indiv.pdf")
plotIndiv(diablo_bs, ind.names = FALSE, legend = TRUE, 
          title = 'TCGA, DIABLO comp 1 - 2')
dev.off()
pdf(file = "graphs/diablo_Arrow.pdf")
plotArrow(diablo_bs, ind.names = FALSE, legend = TRUE, 
          title = 'TCGA, DIABLO comp 1 - 2')
dev.off()
pdf(file = "graphs/diablo_Var.pdf")
plotVar(diablo_bs, var.names = TRUE, style = 'graphics', legend = TRUE, 
        pch = c(16, 17, 15), cex = c(0.5,0.5,0.5), 
        col = c('darkorchid', 'brown1', 'lightgreen'),
        title = 'TCGA, DIABLO comp 1 - 2')
dev.off()
pdf(file = "graphs/diablo_variable_importance_comp1.pdf")
plotLoadings(diablo_bs, comp = 1, contrib = 'max', method = 'mean')
dev.off()
pdf(file = "graphs/diablo_variable_importance_comp2.pdf")
plotLoadings(diablo_bs, comp = 2, contrib = 'max', method = 'mean')
dev.off()
pdf(file = "graphs/diablo_auc_muta.pdf")
auc.diablo_bs <- auroc(diablo_bs, roc.block = "muta", roc.comp = 2,
                   print = FALSE)
dev.off()
pdf(file = "graphs/diablo_auc_prot.pdf")
auc.diablo_bs <- auroc(diablo_bs, roc.block = "prot", roc.comp = 2,
                   print = FALSE)
dev.off()
pdf(file = "graphs/diablo_auc_clin.pdf")
auc.diablo_bs <- auroc(diablo_bs, roc.block = "clin", roc.comp = 2,
                   print = FALSE)
dev.off() 


################ Centroid distance - design = 0 ##################
tune_diablo_bs <- readRDS("data/tune_diablo_design0_centro.RDS")
list.keepX <- tune_diablo_bs$choice.keepX

diablo_bs <- block.splsda(X, Y, ncomp = 2, 
                            keepX = list.keepX, design = design)

perf_diablo_bs <- perf(diablo_bs, validation = 'Mfold', folds = 10,
	nrepeat = 5, dist = 'centroids.dist')
selectVar(diablo_bs, block = 'clin', comp = 1)
selectVar(diablo_bs, block = 'muta', comp = 1)
selectVar(diablo_bs, block = 'prot', comp = 1)

# Plot of the error rates based on weighted vote
pdf(file = "graphs/diablo_perf.pdf")
plot(perf_diablo_bs)
dev.off()

pdf(file = "graphs/diablo_diagnose_comp1.pdf")
	plotDiablo(diablo_bs, ncomp = 1)
dev.off()
pdf(file = "graphs/diablo_diagnose_comp2.pdf")
	plotDiablo(diablo_bs, ncomp = 2)
dev.off()
pdf(file = "graphs/diablo_Indiv.pdf")
plotIndiv(diablo_bs, ind.names = FALSE, legend = TRUE, 
          title = 'TCGA, DIABLO comp 1 - 2')
dev.off()
pdf(file = "graphs/diablo_Arrow.pdf")
plotArrow(diablo_bs, ind.names = FALSE, legend = TRUE, 
          title = 'TCGA, DIABLO comp 1 - 2')
dev.off()
pdf(file = "graphs/diablo_Var.pdf")
plotVar(diablo_bs, var.names = TRUE, style = 'graphics', legend = TRUE, 
        pch = c(16, 17, 15), cex = c(0.5,0.5,0.5), 
        col = c('darkorchid', 'brown1', 'lightgreen'),
        title = 'TCGA, DIABLO comp 1 - 2')
dev.off()
pdf(file = "graphs/diablo_variable_importance_comp1.pdf")
plotLoadings(diablo_bs, comp = 1, contrib = 'max', method = 'median')
dev.off()
pdf(file = "graphs/diablo_variable_importance_comp2.pdf")
plotLoadings(diablo_bs, comp = 2, contrib = 'max', method = 'median')
dev.off()
pdf(file = "graphs/diablo_auc_muta.pdf")
auc.diablo_bs <- auroc(diablo_bs, roc.block = "muta", roc.comp = 2,
                   print = FALSE)
dev.off()
pdf(file = "graphs/diablo_auc_prot.pdf")
auc.diablo_bs <- auroc(diablo_bs, roc.block = "prot", roc.comp = 2,
                   print = FALSE)
dev.off()
pdf(file = "graphs/diablo_auc_clin.pdf")
auc.diablo_bs <- auroc(diablo_bs, roc.block = "clin", roc.comp = 2,
                   print = FALSE)
dev.off() 
################ Mahalanobis distance - design = 0 ##################
tune_diablo_bs <- readRDS("data/tune_diablo_design0_mahalanobis.RDS")
list.keepX <- tune_diablo_bs$choice.keepX

diablo_bs <- block.splsda(X, Y, ncomp = 2, 
                            keepX = list.keepX, design = design)

perf_diablo_bs <- perf(diablo_bs, validation = 'Mfold', folds = 10,
	nrepeat = 5, dist = 'mahalanobis.dist')

# Plot of the error rates based on weighted vote
pdf(file = "graphs/diablo_perf.pdf")
plot(perf_diablo_bs)
dev.off()
pdf(file = "graphs/diablo_diagnose_comp1.pdf")
	plotDiablo(diablo_bs, ncomp = 1)
dev.off()
pdf(file = "graphs/diablo_diagnose_comp2.pdf")
	plotDiablo(diablo_bs, ncomp = 2)
dev.off()
pdf(file = "graphs/diablo_Indiv.pdf")
plotIndiv(diablo_bs, ind.names = FALSE, legend = TRUE, 
          title = 'TCGA, DIABLO comp 1 - 2')
dev.off()
pdf(file = "graphs/diablo_Arrow.pdf")
plotArrow(diablo_bs, ind.names = FALSE, legend = TRUE, 
          title = 'TCGA, DIABLO comp 1 - 2')
dev.off()
pdf(file = "graphs/diablo_Var.pdf")
plotVar(diablo_bs, var.names = TRUE, style = 'graphics', legend = TRUE, 
        pch = c(16, 17, 15), cex = c(0.5,0.5,0.5), 
        col = c('darkorchid', 'brown1', 'lightgreen'),
        title = 'TCGA, DIABLO comp 1 - 2')
dev.off()
pdf(file = "graphs/diablo_variable_importance_comp1.pdf")
plotLoadings(diablo_bs, comp = 1, contrib = 'max', method = 'mean')
dev.off()
pdf(file = "graphs/diablo_variable_importance_comp2.pdf")
plotLoadings(diablo_bs, comp = 2, contrib = 'max', method = 'mean')
dev.off()
pdf(file = "graphs/diablo_auc_muta.pdf")
auc.diablo_bs <- auroc(diablo_bs, roc.block = "muta", roc.comp = 2,
                   print = FALSE)
dev.off()
pdf(file = "graphs/diablo_auc_prot.pdf")
auc.diablo_bs <- auroc(diablo_bs, roc.block = "prot", roc.comp = 2,
                   print = FALSE)
dev.off()
pdf(file = "graphs/diablo_auc_clin.pdf")
auc.diablo_bs <- auroc(diablo_bs, roc.block = "clin", roc.comp = 2,
                   print = FALSE)
dev.off() 

WeightedVote_ER <- perf_diablo_bs$WeightedVote.error.rate$mahalanobis.dist
print(xtable(WeightedVote_ER, digits = 4), type = "latex")


#############################
# Summary models
#############################
summary_er <- data.frame(
  Models = c(rep(c("PLSDA", "sPLSDA"), each = 3), "DIABLO full", "DIABLO null"),
  Block = c(rep(c("Mutation", "Clinic", "Protein"), times = 2), NA, NA),
  Value = c(0.4112573,0.4316667,0.532426,0.4447953,0.3727266,0.5295343, 
  0.342273, 0.3126419)
)
pdf(file="graphs/summary_error_rate.pdf")
ggplot(summary_er, aes(x = Models, y = Value, fill = Block)) +
  geom_bar(stat = "identity", position = "dodge") +
  labs(fill = "block") +
  theme_minimal()
dev.off()