library(mixOmics)
library(data.table)
set.seed(30) # For reproducibility 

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

db_diag$FIBROSE_POUR_DIABLO[db_diag$FIBROSE_POUR_DIABLO=="3"] <- 2
Var_Y <- "BOM"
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
	db_diag <- db_diag[FIBROSE_POUR_DIABLO %in% c("0", "1", "2")]
	Y <- as.factor(db_diag$FIBROSE_POUR_DIABLO)
}

# Create TN variable in db_muta_vaf
db_muta_vaf[, TN_DRIVER:=(JAK2_DRIVER == 0 & CALR_DRIVER == 0 & MPL_DRIVER ==0)]
############################
# sPLS for NGS data
############################
db_muta_vaf <- db_muta_vaf[PATIENT %in% db_diag$PATIENT]
db_muta_vaf[, PATIENT:=NULL]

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
thresh_nonzero <- dim(db_muta_vaf)[1] - 5
var_nearzero <- rownames(nearZeroVar(db_muta_vaf,thresh_nonzero)$Metrics) # only one mutation among all patients
db_muta_vaf <- db_muta_vaf[, colnames(db_muta_vaf)[!is.element(colnames(db_muta_vaf), var_nearzero)]]

X <- db_muta_vaf
result.plsda.muta <- plsda(X,Y, ncomp = 3)
perf.plsda.muta <- perf(result.plsda.muta, validation = 'Mfold', folds = 3, 
                  progressBar = TRUE,  # Set to TRUE to track progress
                  nrepeat = 10)         # We suggest nrepeat = 50
#> names(perf.plsda.muta)
# [1] "error.rate"           "error.rate.sd"        "error.rate.all"      
# [4] "error.rate.class"     "error.rate.class.all" "predict"             
# [7] "class"                "choice.ncomp"         "call" 
                  
pdf(file = paste0("graphs/", Var_Y, "/plsda_", Var_Y, "/NGS/plsda_perf.pdf"))
	plot(perf.plsda.muta, sd = TRUE, legend.position = 'horizontal')
dev.off()

result.plsda.muta <- plsda(X,Y, ncomp = 2)
perf.plsda.muta <- perf(result.plsda.muta, validation = 'Mfold', folds = 3, 
                  progressBar = TRUE,  # Set to TRUE to track progress
                  nrepeat = 10)         # We suggest nrepeat = 50
pdf(file = paste0("graphs/", Var_Y, "/plsda_", Var_Y, "/NGS/plsda_muta_Indiv_comp12_noxylim.pdf"))
	plotIndiv(result.plsda.muta, group = Y, ind.names = TRUE,
		legend = TRUE,
		title = 'PLS, comp 1 - 2'
	) # plot the samples
dev.off()

var_name_short <- substr(colnames(X), 1, nchar(colnames(X))-4)
pdf(file = paste0("graphs/", Var_Y, "/plsda_", Var_Y, "/NGS/plsda_muta_Var_comp12.pdf"))
	plotVar(result.plsda.muta, comp = c(1,2),
		var.names = list(var_name_short), cex = 3
	)
dev.off()
pdf(file = paste0("graphs/", Var_Y, "/plsda_", Var_Y, "/NGS/plsda_muta_loadings_comp1.pdf"))
	plotLoadings(result.plsda.muta, method = 'mean', contrib = 'max',
	name.var = var_name_short, comp = 1)
dev.off()
pdf(file = paste0("graphs/", Var_Y, "/plsda_", Var_Y, "/NGS/plsda_muta_loadings_comp2.pdf"))
	plotLoadings(result.plsda.muta, method = 'mean', contrib = 'max',
	name.var = var_name_short, comp = 2)
dev.off()

############ splsda ############
test.keepX <- c(1:dim(db_muta_vaf)[2])
test.keepX
tune_splsda_bs <- tune.splsda(X, Y, ncomp = 2, validation = 'Mfold', 
                                 folds = 5, dist = 'centroids.dist', 
                                 test.keepX = test.keepX, nrepeat = 10)
                                 
head(tune_splsda_bs$error.rate)            
pdf(file = paste0("graphs/", Var_Y, "/splsda_", Var_Y, "/NGS/splsda_tune.pdf"))
	plot(tune_splsda_bs, sd = TRUE)
dev.off()   

select_keepX <- tune_splsda_bs$choice.keepX
splsda_bs <- splsda(X, Y, ncomp = 2, keepX = select_keepX)
perf_splsda_bs <- perf(splsda_bs, folds = 5, validation = "Mfold", 
                  dist = "centroids.dist", progressBar = FALSE, nrepeat = 10)
                  
pdf(file = paste0("graphs/", Var_Y, "/splsda_", Var_Y, "/NGS/plsda_muta_Indiv_comp12_noxylim.pdf"))
	plotIndiv(splsda_bs, group = Y, ind.names = TRUE,
		legend = TRUE,
		title = 'PLS, comp 1 - 2'
	) # plot the samples
dev.off()

var_name_short <- substr(colnames(X), 1, nchar(colnames(X))-4)
pdf(file = paste0("graphs/", Var_Y, "/splsda_", Var_Y, "/NGS//plsda_muta_Var_comp12.pdf"))
	plotVar(splsda_bs, comp = c(1,2),
		var.names = list(var_name_short), cex = 3
	)
dev.off()
pdf(file = paste0("graphs/", Var_Y, "/splsda_", Var_Y, "/NGS/plsda_muta_loadings_comp1.pdf"))
	plotLoadings(splsda_bs, method = 'mean', contrib = 'max',
	name.var = var_name_short, comp = 1)
dev.off()
pdf(file = paste0("graphs/", Var_Y, "/splsda_", Var_Y, "/NGS/plsda_muta_loadings_comp2.pdf"))
	plotLoadings(splsda_bs, method = 'mean', contrib = 'max',
	name.var = var_name_short, comp = 2)
dev.off()

pdf(file = paste0("graphs/", Var_Y, "/splsda_", Var_Y, "/NGS/plsda_muta_variable_stability.pdf"),width = 12, height = 6)
par(mfrow=c(1,2))
# For component 1
stable.comp1 <- perf_splsda_bs$features$stable$comp1
names(stable.comp1) <- substr(names(stable.comp1), 1, nchar(names(stable.comp1))-4)
barplot(stable.comp1, xlab = '', 
        ylab = 'Stability frequency',
        main = 'Feature stability for comp = 1',
        las = 2,
        )

# For component 2
stable.comp2 <- perf_splsda_bs$features$stable$comp2
names(stable.comp2) <- substr(names(stable.comp2), 1, nchar(names(stable.comp2))-4)
barplot(stable.comp2, xlab = '', 
        ylab = 'Stability frequency',
        main = 'Feature stability for comp = 2',
        las = 2)
par(mfrow=c(1,1))
dev.off()

X_scaled <- apply(as.matrix(X), 2, function(x){(x - mean(x))/sd(x)})
X_proj <- as.matrix(X_scaled) %*% t(t(splsda_bs$loadings$X[, "comp1"]))
############################
# sPLS for clinical data
############################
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
pdf(file = paste0("graphs/", Var_Y, "/plsda_", Var_Y, "/CLINIC/plsda_perf.pdf"))
	plot(perf.plsda.muta, sd = TRUE, legend.position = 'horizontal')
dev.off()

result.plsda.muta <- plsda(X,Y, ncomp = 2)
pdf(file = paste0("graphs/", Var_Y, "/plsda_", Var_Y, "/CLINIC/plsda_muta_Indiv_comp12_noxylim.pdf"))
	plotIndiv(result.plsda.muta, group = Y, ind.names = TRUE,
		legend = TRUE,
		title = 'PLS, comp 1 - 2'
	) # plot the samples
dev.off()

pdf(file = paste0("graphs/", Var_Y, "/plsda_", Var_Y, "/CLINIC/plsda_muta_Var_comp12.pdf"))
	plotVar(result.plsda.muta, comp = c(1,2),
		cex = 3
	)
dev.off()
pdf(file = paste0("graphs/", Var_Y, "/plsda_", Var_Y, "/CLINIC/plsda_muta_loadings_comp1.pdf"))
	plotLoadings(result.plsda.muta, method = 'mean', contrib = 'max',
	comp = 1)
dev.off()
pdf(file = paste0("graphs/", Var_Y, "/plsda_", Var_Y, "/CLINIC/plsda_muta_loadings_comp2.pdf"))
	plotLoadings(result.plsda.muta, method = 'mean', contrib = 'max',
	comp = 2)
dev.off()

############ splsda ############
test.keepX <- c(1:15)
test.keepX
tune_splsda_bs <- tune.splsda(X, Y, ncomp = 2, validation = 'Mfold', 
                                 folds = 5, dist = 'centroids.dist', 
                                 test.keepX = test.keepX, nrepeat = 10)
                                 
head(tune_splsda_bs$error.rate)            
pdf(file = paste0("graphs/", Var_Y, "/splsda_", Var_Y, "/CLINIC/splsda_tune.pdf"))
	plot(tune_splsda_bs, sd = TRUE)
dev.off()   

select_keepX <- tune_splsda_bs$choice.keepX
splsda_bs <- splsda(X, Y, ncomp = 2, keepX = select_keepX)
perf_splsda_bs <- perf(splsda_bs, folds = 5, validation = "Mfold", 
                  dist = "centroids.dist", progressBar = FALSE, nrepeat = 10)

pdf(file = paste0("graphs/", Var_Y, "/splsda_", Var_Y, "/CLINIC/splsda_perf.pdf"))
	plot(perf_splsda_bs, sd = TRUE, legend.position = 'horizontal')
dev.off()          
pdf(file = paste0("graphs/", Var_Y, "/splsda_", Var_Y, "/CLINIC/plsda_muta_Indiv_comp12_noxylim.pdf"))
	plotIndiv(splsda_bs, group = Y, ind.names = TRUE,
		legend = TRUE,
		title = 'PLS, comp 1 - 2'
	) # plot the samples
dev.off()

pdf(file = paste0("graphs/", Var_Y, "/splsda_", Var_Y, "/CLINIC/plsda_muta_Var_comp12.pdf"))
	plotVar(splsda_bs, comp = c(1,2), cex = 3
	)
dev.off()
pdf(file = paste0("graphs/", Var_Y, "/splsda_", Var_Y, "/CLINIC/plsda_muta_loadings_comp1.pdf"))
	plotLoadings(splsda_bs, method = 'mean', contrib = 'max', comp = 1)
dev.off()
pdf(file = paste0("graphs/", Var_Y, "/splsda_", Var_Y, "/CLINIC/plsda_muta_loadings_comp2.pdf"))
	plotLoadings(splsda_bs, method = 'mean', contrib = 'max', comp = 2)
dev.off()
pdf(file = paste0("graphs/", Var_Y, "/splsda_", Var_Y, "/CLINIC/plsda_muta_variable_stability.pdf"), width = 12, height = 6)
par(mfrow=c(1,2))
# For component 1
stable.comp1 <- perf_splsda_bs$features$stable$comp1
barplot(stable.comp1, xlab = '', 
        ylab = 'Stability frequency',
        main = 'Feature stability for comp = 1',
        las = 2,
        cex.names = 0.65)

# For component 2
stable.comp2 <- perf_splsda_bs$features$stable$comp2
barplot(stable.comp2, xlab = '', 
        ylab = 'Stability frequency',
        main = 'Feature stability for comp = 2',
        las = 2,
        cex.names = 0.65)
par(mfrow=c(1,1))
dev.off()
############################
# sPLS for cytokine data
############################
db_prot <- db_prot[PATIENT %in% db_diag$PATIENT]
db_diag <- db_diag[PATIENT %in% db_prot$PATIENT]
db_prot[, PATIENT:=NULL]
X <- db_prot
if (Var_Y == "BOM") {
	# Using BM RELECTURE as Y variable
	Y <- as.factor(db_diag$RELECTURE_BOM_cat)
}else if(Var_Y == "FINAL"){
	# Using Final diagnose of the adjudication commitee as Y variable
	Y <- as.factor(db_diag$NMP_FINAL)
}else if(Var_Y == "FIBROSE"){
	# Using niveau de fibrose(fibrosis level) as Y variable
	Y <- as.factor(db_diag$FIBROSE_POUR_DIABLO)
}

result.plsda.muta <- plsda(X,Y, ncomp = 3)
set.seed(30) # For reproducibility 
perf.plsda.muta <- perf(result.plsda.muta, validation = 'Mfold', folds = 3, 
                  progressBar = TRUE,  # Set to TRUE to track progress
                  nrepeat = 10)         # We suggest nrepeat = 50
pdf(file = paste0("graphs/", Var_Y, "/plsda_", Var_Y, "/PROT/plsda_perf.pdf"))
	plot(perf.plsda.muta, sd = TRUE, legend.position = 'horizontal')
dev.off()

result.plsda.muta <- plsda(X,Y, ncomp = 2)
pdf(file = paste0("graphs/", Var_Y, "/plsda_", Var_Y, "/PROT/plsda_muta_Indiv_comp12_noxylim.pdf"))
	plotIndiv(result.plsda.muta, group = Y, ind.names = TRUE,
		legend = TRUE,
		title = 'PLS, comp 1 - 2'
	) # plot the samples
dev.off()

pdf(file = paste0("graphs/", Var_Y, "/plsda_", Var_Y, "/PROT/plsda_muta_Var_comp12.pdf"))
	plotVar(result.plsda.muta, comp = c(1,2),
		cex = 3
	)
dev.off()

pdf(file = paste0("graphs/", Var_Y, "/plsda_", Var_Y, "/PROT/plsda_muta_loadings_comp1.pdf"))
	plotLoadings(result.plsda.muta, method = 'mean', contrib = 'max',
	comp = 1)
dev.off()
pdf(file = paste0("graphs/", Var_Y, "/plsda_", Var_Y, "/PROT/plsda_muta_loadings_comp2.pdf"))
	plotLoadings(result.plsda.muta, method = 'mean', contrib = 'max',
	comp = 2)
dev.off()

############ splsda ############
test.keepX <- c(1:20)
test.keepX

tune_splsda_bs <- tune.splsda(X, Y, ncomp = 2, validation = 'Mfold', 
                                 folds = 5, 
                                 test.keepX = test.keepX, nrepeat = 50)
                                 
head(tune_splsda_bs$error.rate)            
pdf(file = paste0("graphs/", Var_Y, "/splsda_", Var_Y, "/PROT/splsda_tune.pdf"))
	plot(tune_splsda_bs, sd = TRUE)
dev.off()   

select_keepX <- tune_splsda_bs$choice.keepX
splsda_bs <- splsda(X, Y, ncomp = 2, keepX = select_keepX)
perf_splsda_bs <- perf(splsda_bs, folds = 5, validation = "Mfold", 
                  progressBar = FALSE, nrepeat = 10)

pdf(file = paste0("graphs/", Var_Y, "/splsda_", Var_Y, "/PROT/splsda_perf.pdf"))
	plot(perf_splsda_bs, sd = TRUE, legend.position = 'horizontal')
dev.off()          
pdf(file = paste0("graphs/", Var_Y, "/splsda_", Var_Y, "/PROT/splsda_muta_Indiv_comp12_noxylim.pdf"))
	plotIndiv(splsda_bs, group = Y, ind.names = TRUE,
		legend = TRUE,
		title = 'PLS, comp 1 - 2'
	) # plot the samples
dev.off()

pdf(file = paste0("graphs/", Var_Y, "/splsda_", Var_Y, "/PROT/splsda_muta_Var_comp12.pdf"))
	plotVar(splsda_bs, comp = c(1,2), cex = 3
	)
dev.off()
pdf(file = paste0("graphs/", Var_Y, "/splsda_", Var_Y, "/PROT/splsda_muta_loadings_comp1.pdf"))
	plotLoadings(splsda_bs, method = 'mean', contrib = 'max', comp = 1)
dev.off()
pdf(file = paste0("graphs/", Var_Y, "/splsda_", Var_Y, "/PROT/splsda_muta_loadings_comp2.pdf"))
	plotLoadings(splsda_bs, method = 'mean', contrib = 'max', comp = 2)
dev.off()
pdf(file = paste0("graphs/", Var_Y, "/splsda_", Var_Y, "/PROT/splsda_muta_variable_stability.pdf"), width = 12, height = 6)
par(mfrow=c(1,2))
# For component 1
stable.comp1 <- perf_splsda_bs$features$stable$comp1
barplot(stable.comp1, xlab = '', 
        ylab = 'Stability frequency',
        main = 'Feature stability for comp = 1',
        las = 2,
        cex.names = 0.65)

# For component 2
stable.comp2 <- perf_splsda_bs$features$stable$comp2
barplot(stable.comp2, xlab = '', 
        ylab = 'Stability frequency',
        main = 'Feature stability for comp = 2',
        las = 2,
        cex.names = 0.65)
par(mfrow=c(1,1))
dev.off()

############## Modular sPLS FINAL###############
G1 <- c("CCL24", "CCL4")
G2 <- c("IL.4", "CXCL1", "VEGF.A", "CXCL4.PF4", "EGF")
G3 <-c("IL.1RA", "S100A9", "Osteoprotegerin", "CD25", "Osteopontin",
	"YKL.40", "CXCL10", "IL1b", "S100A8_A9", "FGF.23", "TIMP.1")    
X_scaled <- apply(X, 2, function(x) {(x - mean(x))/sd(x)})

Var_G1 <- X_scaled[, G1]
Var_G2 <- X_scaled[, G2]
Var_G3 <- X_scaled[, G3]
X_grouped <- data.frame(matrix(nrow = dim(X_scaled)[1], ncol = 3))
colnames(X_grouped) <- c("Var_G1", "Var_G2", "Var_G3")
X_grouped[,"Var_G1"] <- apply(Var_G1, 1, mean)
X_grouped[,"Var_G2"] <- apply(Var_G2, 1, mean)
X_grouped[,"Var_G3"] <- apply(Var_G3, 1, mean)
result_plsda_prot_grouped <- plsda(X_grouped, Y, ncomp = 3)
perf_plsda_prot_grouped <- perf(result_plsda_prot_grouped, validation = 'Mfold', folds = 3, 
                  progressBar = TRUE,  # Set to TRUE to track progress
                  nrepeat = 10)         # We suggest nrepeat = 50
pdf(file = paste0("graphs/", Var_Y, "/plsda_", Var_Y, "/PROT/gplsda_muta_Indiv_comp12_noxylim.pdf"))
	plotIndiv(result_plsda_prot_grouped, group = Y, ind.names = TRUE,
		legend = TRUE,
		title = 'PLS, comp 1 - 2'
	) # plot the samples
dev.off()

pdf(file = paste0("graphs/", Var_Y, "/plsda_", Var_Y, "/PROT/gplsda_muta_Var_comp12.pdf"))
	plotVar(result_plsda_prot_grouped, comp = c(1,2),
		cex = 3
	)
dev.off()

pdf(file = paste0("graphs/", Var_Y, "/plsda_", Var_Y, "/PROT/gplsda_muta_loadings_comp1.pdf"))
	plotLoadings(result_plsda_prot_grouped, method = 'mean', contrib = 'max',
	comp = 1)
dev.off()
pdf(file = paste0("graphs/", Var_Y, "/plsda_", Var_Y, "/PROT/gplsda_muta_loadings_comp2.pdf"))
	plotLoadings(result_plsda_prot_grouped, method = 'mean', contrib = 'max',
	comp = 2)
dev.off()


############## Modular sPLS BOM ###############
G1 <- c("TIMP.1", "IL1b", "CCL4", "IL.1RA", "CXCL10")
G2 <- c("CXCL1", "VEGF.A", "CXCL4.PF4", "EGF", "IL.8", "Dkk.1", "CCL24")
G3 <-c("S100A9", "Osteoprotegerin", "CD25", "Osteopontin",
	"YKL.40", "S100A8_A9", "FGF.23", "IL.4")
G4 <- c("CCL24")    
db_prot_scaled <- apply(db_prot, 2, function(x) {(x - mean(x))/sd(x)})

Var_G1 <- db_prot_scaled[, G1]
Var_G2 <- db_prot_scaled[, G2]
Var_G3 <- db_prot_scaled[, G3]
Var_G4 <- db_prot_scaled[, G4]
db_prot_grouped <- data.frame(matrix(nrow = dim(db_prot_scaled)[1], ncol = 4))
colnames(db_prot_grouped) <- c("Var_G1", "Var_G2", "Var_G3", "Var_G4")
db_prot_grouped[,"Var_G1"] <- apply(Var_G1, 1, mean)
db_prot_grouped[,"Var_G2"] <- apply(Var_G2, 1, mean)
db_prot_grouped[,"Var_G3"] <- apply(Var_G3, 1, mean)
db_prot_grouped[,"Var_G4"] <- Var_G4


result_plsda_prot_grouped <- plsda(db_prot_grouped, Y, ncomp = 3)
perf_plsda_prot_grouped <- perf(result_plsda_prot_grouped, validation = 'Mfold', folds = 3, 
                  progressBar = TRUE,  # Set to TRUE to track progress
                  nrepeat = 10)         # We suggest nrepeat = 50
pdf(file = paste0("graphs/", Var_Y, "/plsda_", Var_Y, "/PROT/gplsda_muta_Indiv_comp12_noxylim.pdf"))
	plotIndiv(result_plsda_prot_grouped, group = Y, ind.names = TRUE,
		legend = TRUE,
		title = 'PLS, comp 1 - 2'
	) # plot the samples
dev.off()

pdf(file = paste0("graphs/", Var_Y, "/plsda_", Var_Y, "/PROT/gplsda_muta_Var_comp12.pdf"))
	plotVar(result_plsda_prot_grouped, comp = c(1,2),
		cex = 3
	)
dev.off()

pdf(file = paste0("graphs/", Var_Y, "/plsda_", Var_Y, "/PROT/gplsda_muta_loadings_comp1.pdf"))
	plotLoadings(result_plsda_prot_grouped, method = 'mean', contrib = 'max',
	comp = 1)
dev.off()
pdf(file = paste0("graphs/", Var_Y, "/plsda_", Var_Y, "/PROT/gplsda_muta_loadings_comp2.pdf"))
	plotLoadings(result_plsda_prot_grouped, method = 'mean', contrib = 'max',
	comp = 2)
dev.off()