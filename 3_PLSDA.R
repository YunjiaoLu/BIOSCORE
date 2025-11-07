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
############################
# sPLS for clinical data
############################
Y <- as.factor(db_diag$RELECTURE_BOM_cat)
db_clinique <- db_clinique[PATIENT %in% db_diag$PATIENT]
db_clinique[, PATIENT:=NULL]
db_clinique[, CENTRE:=NULL]
db_clinique[, NMP_FINAL:=NULL]
X <- db_clinique
result.plsda.muta <- plsda(X,Y, ncomp = 2)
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

pdf(file = "graphs/plsda_muta_Var_comp12.pdf")
	plotVar(result.plsda.muta, comp = c(1,2),
		cex = 3
	)
dev.off()
pdf(file = "graphs/plsda_muta_Var_comp23.pdf")
	plotVar(result.plsda.muta, comp = c(2,3),
		var.names = list(var_name_short), cex = 3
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
pdf(file = "graphs/plsda_muta_loadings_comp3.pdf")
	plotLoadings(result.plsda.muta, method = 'mean', contrib = 'max',
	name.var = var_name_short, comp = 3)
dev.off()
############################
# sPLS for cytokine data
############################
db_prot <- db_prot[PATIENT %in% db_diag$PATIENT]
db_diag <- db_diag[PATIENT %in% db_prot$PATIENT]
db_prot[, PATIENT:=NULL]
X <- db_prot
Y <- as.factor(db_diag$RELECTURE_BOM_cat)
result.plsda.muta <- plsda(X,Y, ncomp = 2)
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

pdf(file = "graphs/plsda_muta_Var_comp12.pdf")
	plotVar(result.plsda.muta, comp = c(1,2),
		cex = 3
	)
dev.off()
pdf(file = "graphs/plsda_muta_Var_comp23.pdf")
	plotVar(result.plsda.muta, comp = c(2,3),
		var.names = list(var_name_short), cex = 3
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
pdf(file = "graphs/plsda_muta_loadings_comp3.pdf")
	plotLoadings(result.plsda.muta, method = 'mean', contrib = 'max',
	name.var = var_name_short, comp = 3)
dev.off()
############################
# DIABLO
############################
