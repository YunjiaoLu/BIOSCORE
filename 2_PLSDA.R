library(mixOmics)
library(data.table)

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
############################
# sPLS for NGS data
############################
Y <- as.factor(db_diag$RELECTURE_BOM_cat)
db_muta_vaf <- db_muta_vaf[PATIENT %in% db_diag$PATIENT]
X <- db_muta_vaf[, PATIENT:=NULL]

# Créer K/NRAS : 1 si KRAS OU NRAS muté, 0 sinon
db_muta_vaf <- as.data.frame(db_muta_vaf)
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

result.plsda.muta <- plsda(X,Y, ncomp = 3)
set.seed(30) # For reproducibility 
perf.plsda.muta <- perf(result.plsda.muta, validation = 'Mfold', folds = 3, 
                  progressBar = TRUE,  # Set to TRUE to track progress
                  nrepeat = 10)         # We suggest nrepeat = 50
#> names(perf.plsda.muta)
# [1] "error.rate"           "error.rate.sd"        "error.rate.all"      
# [4] "error.rate.class"     "error.rate.class.all" "predict"             
# [7] "class"                "choice.ncomp"         "call" 
                  
pdf(file = "graphs/plsda_perf.pdf")
	plot(perf.plsda.muta, sd = TRUE, legend.position = 'horizontal')
dev.off()

result.plsda.muta <- plsda(X,Y, ncomp = 2)
pdf(file = "graphs/plsda_muta_Indiv_comp12_noxylim.pdf")
	plotIndiv(result.plsda.muta, group = Y, ind.names = TRUE,
		legend = TRUE,
		title = 'PLS, comp 1 - 2'
	) # plot the samples
dev.off()
pdf(file = "graphs/plsda_muta_Indiv_comp12.pdf")
	plotIndiv(result.plsda.muta, group = Y, ind.names = TRUE,
		legend = TRUE,
		ylim = c(-3,4),
		title = 'PLS, comp 1 - 2'
	) # plot the samples
dev.off()
pdf(file = "graphs/plsda_muta_Indiv_comp23_noxylim.pdf")
	plotIndiv(result.plsda.muta, group = Y, ind.names = TRUE,
		legend = TRUE, comp = c(2,3),
		title = 'PLS, comp 2 - 3'
	) # plot the samples
dev.off()
pdf(file = "graphs/plsda_muta_Indiv_comp23.pdf")
	plotIndiv(result.plsda.muta, group = Y, ind.names = TRUE,
		legend = TRUE, comp = c(2,3),
		xlim = c(-5,2),
		title = 'PLS, comp 2 - 3'
	) # plot the samples
dev.off()

var_name_short <- substr(colnames(X), 1, nchar(colnames(X))-4)
pdf(file = "graphs/plsda_muta_Var_comp12.pdf")
	plotVar(result.plsda.muta, comp = c(1,2),
		var.names = list(var_name_short), cex = 3
	)
dev.off()
pdf(file = "graphs/plsda_muta_Var_comp23.pdf")
	plotVar(result.plsda.muta, comp = c(2,3),
		var.names = list(var_name_short), cex = 3
	)
dev.off()
pdf(file = "graphs/plsda_muta_loadings_comp1.pdf")
	plotLoadings(result.plsda.muta, method = 'mean', contrib = 'max',
	name.var = var_name_short, comp = 1)
dev.off()
pdf(file = "graphs/plsda_muta_loadings_comp2.pdf")
	plotLoadings(result.plsda.muta, method = 'mean', contrib = 'max',
	name.var = var_name_short, comp = 2)
dev.off()
pdf(file = "graphs/plsda_muta_loadings_comp3.pdf")
	plotLoadings(result.plsda.muta, method = 'mean', contrib = 'max',
	name.var = var_name_short, comp = 3)
dev.off()

test.keepX <- c(1:35)
test.keepX
##  [1]   1   2   3   4   5   6   7   8   9  10  20  30  40  50  60  70  80  90 100
# This chunk takes ~ 2 min to run
# Some convergence issues may arise but it is ok as this is run on CV folds
tune_splsda_bs <- tune.splsda(X, Y, ncomp = 2, validation = 'Mfold', 
                                 folds = 5, dist = 'centroids.dist', 
                                 test.keepX = test.keepX, nrepeat = 10)
                                 
head(tune_splsda_bs$error.rate)            
pdf(file = "graphs/splsda_perf.pdf")
	plot(tune_splsda_bs, sd = TRUE)
dev.off()   
############################
# sPLS for clinical data
############################
Y <- as.factor(db_diag$RELECTURE_BOM_cat)
db_clinique <- db_clinique[PATIENT %in% db_diag$PATIENT]
db_clinique[, PATIENT:=NULL]
db_clinique[, CENTRE:=NULL]
db_clinique[, NMP_FINAL:=NULL]
X <- db_clinique
result.plsda.muta <- plsda(X,Y, ncomp = 3)
set.seed(30) # For reproducibility 
perf.plsda.muta <- perf(result.plsda.muta, validation = 'Mfold', folds = 3, 
                  progressBar = TRUE,  # Set to TRUE to track progress
                  nrepeat = 10)         # We suggest nrepeat = 50
pdf(file = "graphs/plsda_perf.pdf")
	plot(perf.plsda.muta, sd = TRUE, legend.position = 'horizontal')
dev.off()

result.plsda.muta <- plsda(X,Y, ncomp = 2)
pdf(file = "graphs/plsda_muta_Indiv_comp12_noxylim.pdf")
	plotIndiv(result.plsda.muta, group = Y, ind.names = TRUE,
		legend = TRUE,
		title = 'PLS, comp 1 - 2'
	) # plot the samples
dev.off()

pdf(file = "graphs/plsda_muta_Var_comp12.pdf")
	plotVar(result.plsda.muta, comp = c(1,2),
		cex = 3
	)
dev.off()
pdf(file = "graphs/plsda_muta_loadings_comp1.pdf")
	plotLoadings(result.plsda.muta, method = 'mean', contrib = 'max',
	comp = 1)
dev.off()
pdf(file = "graphs/plsda_muta_loadings_comp2.pdf")
	plotLoadings(result.plsda.muta, method = 'mean', contrib = 'max',
	comp = 2)
dev.off()
############################
# sPLS for cytokine data
############################
db_prot <- db_prot[PATIENT %in% db_diag$PATIENT]
db_diag <- db_diag[PATIENT %in% db_prot$PATIENT]
db_prot[, PATIENT:=NULL]
X <- db_prot
Y <- as.factor(db_diag$RELECTURE_BOM_cat)
result.plsda.muta <- plsda(X,Y, ncomp = 3)
set.seed(30) # For reproducibility 
perf.plsda.muta <- perf(result.plsda.muta, validation = 'Mfold', folds = 3, 
                  progressBar = TRUE,  # Set to TRUE to track progress
                  nrepeat = 10)         # We suggest nrepeat = 50
pdf(file = "graphs/plsda_perf.pdf")
	plot(perf.plsda.muta, sd = TRUE, legend.position = 'horizontal')
dev.off()

result.plsda.muta <- plsda(X,Y, ncomp = 2)
pdf(file = "graphs/plsda_muta_Indiv_comp12_noxylim.pdf")
	plotIndiv(result.plsda.muta, group = Y, ind.names = TRUE,
		legend = TRUE,
		title = 'PLS, comp 1 - 2'
	) # plot the samples
dev.off()

pdf(file = "graphs/plsda_muta_Var_comp12.pdf")
	plotVar(result.plsda.muta, comp = c(1,2),
		cex = 3
	)
dev.off()

pdf(file = "graphs/plsda_muta_loadings_comp1.pdf")
	plotLoadings(result.plsda.muta, method = 'mean', contrib = 'max',
	comp = 1)
dev.off()
pdf(file = "graphs/plsda_muta_loadings_comp2.pdf")
	plotLoadings(result.plsda.muta, method = 'mean', contrib = 'max',
	comp = 2)
dev.off()

############################
# DIABLO
############################
