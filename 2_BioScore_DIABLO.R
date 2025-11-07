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
rownames(db_muta_vaf) <- db_muta_vaf$PATIENT
db_muta_vaf[, PATIENT:=NULL]
rownames(db_prot) <- db_prot$PATIENT
db_prot[, PATIENT:=NULL]

db_clin <- as.data.frame(db_clin)
db_clin <-missForset(db_clin)
db_muta_vaf <- as.data.frame(db_muta_vaf)
db_prot <- as.data.frame(db_prot)

X <- list(clin = db_clin,
	muta = db_muta_vaf,
	prot = db_prot)
rownames(db_diag) <- db_diag$PATIENT
Y <- as.factor(db_diag$RELECTURE_BOM_cat)


##############################
# DIABLO_full - the results should be close to clustering
##############################
design <- matrix(0, ncol = length(X), nrow = length(X), 
                dimnames = list(names(X), names(X)))
diablo.tcga <- block.plsda(X, Y, ncomp = 2, design = design)
set.seed(123) # for reproducibility
test.keepX <- list(clin = seq(5, 15, 2),
                   muta = seq(5, 35, 5),
                   prot = seq(5, 20, 3))

tune.diablo.tcga <- tune.block.splsda(X, Y, ncomp = 2, 
                              test.keepX = test.keepX, design = design,
                              validation = 'Mfold', folds = 10, nrepeat = 1, 
                              BPPARAM = BiocParallel::SnowParam(workers = 2),
                              dist = "max.dist",
				progressBar = TRUE)

list.keepX <- tune.diablo.tcga$choice.keepX

# NA value in clinic data and near zero variance variables in NGS (group genes)
