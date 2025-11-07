library(mixOmics)
library(data.table)
library(missForest)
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
db_clin[, SEXE:=NULL]
db_clin[, LDH:=NULL]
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

##############################
# DIABLO_full - the results should be close to clustering
##############################
design <- matrix(0, ncol = length(X), nrow = length(X), 
                dimnames = list(names(X), names(X)))
diag(design) <- 0
diablo.tcga <- block.plsda(X, Y, ncomp = 2, design = design)
# diablo doesnt accept categorical variables
perf.diablo.tcga = perf(diablo.tcga, validation = 'Mfold', folds = 10, nrepeat = 10)

#perf.diablo.tcga$error.rate  # Lists the different types of error rates

# Plot of the error rates based on weighted vote
pdf(file = "graphs/diablo_perf.pdf")
plot(perf.diablo.tcga)
dev.off()
set.seed(113) # for reproducibility
test.keepX <- list(clin = seq(1, 13, 1),
                   muta = seq(1, 15, 1),
                   prot = seq(1, 20, 1))

tune.diablo.tcga <- tune.block.splsda(X, Y, ncomp = 2, 
                              test.keepX = test.keepX, design = design,
                              validation = 'Mfold', folds = 10, nrepeat = 50, 
                              dist = "max.dist",
			      progressBar = TRUE)

list.keepX <- tune.diablo.tcga$choice.keepX

diablo.tcga <- block.splsda(X, Y, ncomp = 2, 
                            keepX = list.keepX, design = design)
selectVar(diablo.tcga, block = 'clin', comp = 1)
selectVar(diablo.tcga, block = 'muta', comp = 1)
selectVar(diablo.tcga, block = 'prot', comp = 1)

pdf(file = "graphs/diablo_diagnose_comp1.pdf")
	plotDiablo(diablo.tcga, ncomp = 1)
dev.off()
pdf(file = "graphs/diablo_diagnose_comp2.pdf")
	plotDiablo(diablo.tcga, ncomp = 2)
dev.off()
pdf(file = "graphs/diablo_Indiv.pdf")
plotIndiv(diablo.tcga, ind.names = FALSE, legend = TRUE, 
          title = 'TCGA, DIABLO comp 1 - 2')
dev.off()
pdf(file = "graphs/diablo_Arrow.pdf")
plotArrow(diablo.tcga, ind.names = FALSE, legend = TRUE, 
          title = 'TCGA, DIABLO comp 1 - 2')
dev.off()
pdf(file = "graphs/diablo_Var.pdf")
plotVar(diablo.tcga, var.names = TRUE, style = 'graphics', legend = TRUE, 
        pch = c(16, 17, 15), cex = c(0.5,0.5,0.5), 
        col = c('darkorchid', 'brown1', 'lightgreen'),
        title = 'TCGA, DIABLO comp 1 - 2')
dev.off()
pdf(file = "graphs/diablo_auc.pdf")
auc.diablo.tcga <- auroc(diablo.tcga, roc.block = "miRNA", roc.comp = 2,
                   print = FALSE)
dev.off()
