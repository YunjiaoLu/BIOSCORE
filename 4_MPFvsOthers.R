########################################
# Response to Damien Luque paz's email on 3 December 2025
# Compare AUC using 1 - all variables, 2 - clinic variables (without CD34+), and 3 - clinic variables (without CD34+) and NGS data
# Using both sPLA-DA and LASSO	
# Parameters :
# 	Design matrix = 1 (justification: it respects better the agreement among the three datasets)
# 	Distance for clustering: Mahalanobis
########################################

############### Functions ##################
svd_score <- function(df){
	svd_decom <- svd(df)
	svd_score <- df %*% svd_decom$v[,1]
	mean_score <- apply(df, 1, mean)
	if (cor(mean_score, svd_score)<0){
		svd_score <- -svd_score
	}
	return(svd_score)
}

library(mixOmics)
library(glmnet)
library(data.table)
library(missForest)
library(parallel)
library(BiocParallel) # To enable MulticoreParam function
library(ROCR)
library(dplyr)
set.seed(30) # For reproducibility 

db_clinique <- as.data.table(
		read.table("data/db_clinique.txt",
		header = TRUE)
)
db_muta_vaf <- as.data.table(
	read.table("data/db_muta_vaf.txt",
		header = TRUE)
)
db_diag <- as.data.table(
	read.table("data/db_diag.txt",
		header = TRUE)	
)
db_prot <- as.data.table(
	read.table("data/db_prot.txt",
		header = TRUE)
)
setkey(db_muta_vaf, PATIENT) # sort the table by variable PATIENT
setkey(db_clinique, PATIENT)
setkey(db_diag, PATIENT)

Var_Y <- "FINAL"
if (Var_Y == "BOM") {
	# Using BOM RELECTURE as Y variable
	db_diag <- db_diag[RELECTURE_BOM2 %in% c("TE", "MFP", "preMF"),]
	Y <- as.factor(ifelse(db_diag$RELECTURE_BOM2=="MFP", 1, 0))
}else if(Var_Y == "FINAL"){
	# Using Final diagnose of the adjudication commitee as Y variable
	# Remove patients classified as NE by BOM sample review
	db_diag <- db_diag[db_diag$RELECTURE_BOM2 != "NE",]
	db_diag <- db_diag[NMP_FINAL %in% c("MFP", "PreMF", "TE")]
	Y <- as.factor(ifelse(db_diag$NMP_FINAL=="MFP", 1, 0))
}

### Split train and test set by proportional stratified sampling

# data block diagnose
train_diag <- db_diag %>% 
	group_by(NMP_FINAL) %>% 
	sample_frac(0.67)
test_diag <- subset(db_diag, subset = !is.element(db_diag$PATIENT, train_diag$PATIENT))

# data block clinique: remove CD34+
db_clinique <- subset(db_clinique, select = -CD34_CIRCULANTES_VALEUR)
db_clinique[, CENTRE:=NULL]
db_clinique[, NMP_FINAL:=NULL]
db_clinique$PATIENT <- as.factor(db_clinique$PATIENT)
db_clin_imp <-missForest(db_clinique)$ximp
db_clin_imp$PATIENT <- as.character(db_clin_imp$PATIENT)

train_clin <- subset(db_clin_imp, subset = is.element(db_clin_imp$PATIENT, train_diag$PATIENT))
test_clin <- subset(db_clin_imp, subset = is.element(db_clin_imp$PATIENT, test_diag$PATIENT))

# data block mutation
# Combien genes and remove genes with small variation
# Créer K/NRAS : 1 si KRAS OU NRAS muté, 0 sinon
db_muta_vaf <- as.data.frame(db_muta_vaf)
db_muta_vaf$KNRAS_VAF <- ifelse(db_muta_vaf$KRAS_VAF > 0, db_muta_vaf$KRAS_VAF,
  ifelse(db_muta_vaf$NRAS_VAF > 0, db_muta_vaf$NRAS_VAF, 0))
# Créer SPLICE : 1 si U2AF1 OU ZRSR2 muté, 0 sinon  
db_muta_vaf$SPLICE_VAF <- ifelse(db_muta_vaf$U2AF1_VAF > 0, db_muta_vaf$U2AF1_VAF,
  ifelse(db_muta_vaf$ZRSR2_VAF > 0, db_muta_vaf$ZRSR2_VAF, 0))
db_muta_vaf <- db_muta_vaf[, colnames(db_muta_vaf)[!(colnames(db_muta_vaf) %in% c("KRAS_VAF", "NRAS_VAF", "U2AF1_VAF", "ZRSR2_VAF"))]]

thresh_nonzero <- dim(db_muta_vaf)[1] - 6
var_nearzero <- rownames(nearZeroVar(db_muta_vaf,thresh_nonzero)$Metrics) # only one mutation among all patients
db_muta_vaf <- db_muta_vaf[, colnames(db_muta_vaf)[!is.element(colnames(db_muta_vaf), var_nearzero)]]

train_muta <- subset(db_muta_vaf, subset = is.element(db_muta_vaf$PATIENT, train_diag$PATIENT))
test_muta <- subset(db_muta_vaf, subset = is.element(db_muta_vaf$PATIENT, test_diag$PATIENT))

# data block protein
G1 <- c("TIMP.1", "IL1b", "CCL4", "IL.1RA", "CXCL10")
G2 <- c("CXCL1", "VEGF.A", "CXCL4.PF4", "EGF", "IL.8", "Dkk.1", "CCL24")
G3 <-c("S100A9", "Osteoprotegerin", "CD25", "Osteopontin",
	"YKL.40", "S100A8_A9", "FGF.23", "IL.4")
db_prot_scaled <- apply(subset(db_prot, select = -PATIENT), 2, function(x) {(x - mean(x))/sd(x)})

Var_G1 <- db_prot_scaled[, G1]
Var_G2 <- db_prot_scaled[, G2]
Var_G3 <- db_prot_scaled[, G3]
db_prot$PROT_G1 <-svd_score(Var_G1)
db_prot$PROT_G2 <-svd_score(Var_G2)
db_prot$PROT_G3 <-svd_score(Var_G3)

train_prot <- subset(db_prot, subset = is.element(db_prot$PATIENT, train_diag$PATIENT))
test_prot <- subset(db_prot, subset = is.element(db_prot$PATIENT, test_diag$PATIENT))

# merge to train and test dataset
data_train <- merge(merge(merge(
	train_diag, 
	train_clin, by = "PATIENT"), 
	train_muta, by = "PATIENT"), 
	train_prot, by = "PATIENT")
data_test <- as.data.frame(merge(merge(merge(
	test_diag, 
	test_clin, by = "PATIENT"), 
	test_muta, by = "PATIENT"), 
	test_prot, by = "PATIENT"))
############################
# sPLS for clinical data
############################

# Var_clin <- c("SEXE","AGE_DIAG", "NFS_HB_VAL", "NFS_PLAQUETTES_VAL", "NFS_GB_VAL", "NFS_PNN_VAL", 
# 	"NFS_PNE_VAL", "NFS_PNB_VAL", "NFS_LYMPHOCYTES_VAL", "NFS_MONOCYTES_VAL", "NFS_MYELEMIE_VAL", 
# 	"LDH", "MESURE_RATE", "MEDIANE_ELASTO")
Var_clin <- c("MESURE_RATE", "NFS_HB_VAL", "NFS_MYELEMIE_VAL", "NFS_PLAQUETTES_VAL")

X <- data_train[, Var_clin]
Y <- as.factor(ifelse(data_train[,"NMP_FINAL"]=="MFP", 1, 0))
tune_plsda1 <- tune.plsda(X, Y, ncomp = 3, folds = 10, nrepeat = 10, auc = TRUE)
mod_splsda1 <- plsda(X,Y, ncomp = 1)
perf_splsda1 <- perf(mod_splsda1, validation = 'Mfold', folds = 3, 
                  progressBar = TRUE,  # Set to TRUE to track progress
                  nrepeat = 10,
                  auc = TRUE)         # We suggest nrepeat = 50
                  
X_test <- as.data.frame(data_test)[, Var_clin]
Y_test <- as.factor(ifelse(data_test[,"NMP_FINAL"]=="MFP", 1, 0))

pred_splsda1 <- predict(mod_splsda1, X_test, dist = "mahalanobis.dist")
auroc(mod_splsda1, newdata = X_test, outcome.test = Y_test, plot = FALSE)
pred_ROCR <- prediction(predictions = pred_splsda1$predict[,2,1], labels = Y_test)
auc_ROCR <- performance(pred_ROCR, measure = "auc")@y.values[[1]]
conf_mat1 <- get.confusion_matrix(truth = Y_test, predicted = pred_splsda1$MajorityVote$mahalanobis.dist)
(conf_mat1[1,2] + conf_mat1[2,1])/sum(conf_mat1)
get.BER(conf_mat1)
############################
# Add NGS data
############################
# Var_muta <- c("JAK2_DRIVER", "CALR_DRIVER", "MPL_DRIVER", "TET2_VAF", "ASXL1_VAF",
# 	"DNMT3A_VAF", "SRSF2_VAF", "KNRAS_VAF")

Var_muta <- c("ASXL1_VAF", "JAK2_DRIVER", "CALR_DRIVER", "MPL_DRIVER", "SRSF2_VAF")

X <- list(clin = data_train[, Var_clin],
	muta = data_train[, Var_muta])

test.keepX <- list(clin = seq(1, dim(X[[1]])[2], 1),
                   muta = seq(1, dim(X[[2]])[2], 1))
                   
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
tune_diablo_bs <- tune.block.splsda(X, Y, ncomp = 3,
	test.keepX = test.keepX, design = design,
	validation = 'Mfold', folds = 10, nrepeat = 10,
	dist = c("mahalanobis.dist"),
	BPPARAM = SnowParam(workers = 10),
	progressBar = TRUE)
end.time <- Sys.time()
print(paste0("Excecution time: ", end.time - start.time))

list.keepX <- tune_diablo_bs$choice.keepX
# ncomp_keep = tune_diablo_bs$choice.ncomp$ncomp
ncomp_keep = 2
list.keepX <- lapply(list.keepX, function(x) {x[1:ncomp_keep]})
mod_diablo2 <- block.splsda(X, Y, ncomp = ncomp_keep, 
                            keepX = list.keepX, design = design)

perf_diablo2 <- perf(mod_diablo2, validation = 'Mfold', folds = 10,
	nrepeat = 5, dist = 'mahalanobis.dist', auc = TRUE)
perf_diablo2$auc
perf_diablo2$WeightedVote.error.rate
X_test2 <- list(clin = data_test[, Var_clin],
	muta = data_test[, Var_muta])
pred_diablo2 <- predict(mod_diablo2, X_test2, dist = "mahalanobis.dist")
auroc(mod_diablo2, newdata = X_test2, outcome.test = Y_test, plot = FALSE)


conf_mat2 <- get.confusion_matrix(truth = Y_test, predicted = pred_diablo2$WeightedVote$mahalanobis.dist[,"comp2"])
(conf_mat2[1,2] + conf_mat2[2,1])/sum(conf_mat2)
get.BER(conf_mat2)

############################
# Add protein data
############################
# Var_prot <- c("IL.1RA", "S100A9", "Osteoprotegerin", "CCL4", "CD25", "CXCL1", "Dkk.1", 
# 	"Osteopontin", "VEGF.A", "CCL24", "YKL.40", "CXCL10", "EGF", "IL.4", "IL.8", "IL1b", 
# 	"S100A8_A9", "FGF.23", "CXCL4.PF4", "TIMP.1")
Var_prot <- c("PROT_G1", "PROT_G2", "PROT_G3")
X3 <- list(clin = data_train[, Var_clin],
	muta = data_train[, Var_muta],
	prot = data_train[, Var_prot])
test.keepX <- list(clin = seq(1, dim(X3[[1]])[2], 1),
                   muta = seq(1, dim(X3[[2]])[2], 1),
                   prot = seq(1, dim(X3[[3]])[2], 1))
                   
design <- matrix(1, ncol = length(X3), nrow = length(X3), 
                dimnames = list(names(X3), names(X3)))
diag(design) <- 0

start.time <- Sys.time()
tune_diablo3 <- tune.block.splsda(X3, Y, ncomp = 3,
	test.keepX = test.keepX, design = design,
	validation = 'Mfold', folds = 10, nrepeat = 10,
	dist = c("mahalanobis.dist"),
	BPPARAM = SnowParam(workers = 10),
	progressBar = TRUE)
end.time <- Sys.time()
print(paste0("Excecution time: ", end.time - start.time))

list.keepX <- tune_diablo3$choice.keepX
# ncomp_keep = tune_diablo3$choice.ncomp$ncomp
ncomp_keep = 2
list.keepX <- lapply(list.keepX, function(x) {x[1:ncomp_keep]})
mod_diablo3 <- block.splsda(X3, Y, ncomp = ncomp_keep, 
                            keepX = list.keepX, design = design)

perf_diablo3 <- perf(mod_diablo3, validation = 'Mfold', folds = 10,
	nrepeat = 5, dist = 'mahalanobis.dist', auc = TRUE)
perf_diablo3$auc
perf_diablo3$WeightedVote.error.rate
conf_mat3 <- get.confusion_matrix(truth = Y, predicted = perf_diablo3$class[, "comp2"])

X_test3 <- list(clin = data_test[, Var_clin],
	muta = data_test[, Var_muta],
	prot = data_test[, Var_prot])
pred_diablo3 <- predict(mod_diablo3, X_test3, dist = "mahalanobis.dist")
auroc(mod_diablo3, newdata = X_test3, outcome.test = Y_test, plot = FALSE)
conf_mat3 <- get.confusion_matrix(truth = Y_test, predicted = pred_diablo3$WeightedVote$mahalanobis.dist[, "comp2"])
(conf_mat3[1,2] + conf_mat3[2,1])/sum(conf_mat3)
get.BER(conf_mat3)


########### LASSO #############
Var_clin <- c("MESURE_RATE", "NFS_HB_VAL", "NFS_MYELEMIE_VAL", "NFS_PLAQUETTES_VAL")
Var_muta <- c("ASXL1_VAF", "JAK2_DRIVER", "CALR_DRIVER", "MPL_DRIVER", "SRSF2_VAF")
# Var_prot <- c("IL.1RA", "S100A9", "Osteoprotegerin", "CCL4", "CD25", "CXCL1", "Dkk.1", 
# 	"Osteopontin", "VEGF.A", "CCL24", "YKL.40", "CXCL10", "EGF", "IL.4", "IL.8", "IL1b", 
# 	"S100A8_A9", "FGF.23", "CXCL4.PF4", "TIMP.1")
Var_prot <- c("PROT_G1", "PROT_G2", "PROT_G3")


Y <- as.factor(ifelse(data_train[,"NMP_FINAL"]=="MFP", 1, 0))
Y_test <- as.factor(ifelse(data_test[,"NMP_FINAL"]=="MFP", 1, 0))

# X <- data_train[, Var_clin]
# X_test <- data_test[, Var_clin]

# X <- data_train[, c(Var_clin, Var_muta)]
# X_test <- data_test[, c(Var_clin, Var_muta)]

X <- data_train[, c(Var_clin, Var_muta, Var_prot)]
X_test <- data_test[, c(Var_clin, Var_muta, Var_prot)]


reg1 <- glmnet(X, Y, family = "binomial") 
cv_reg1 <- cv.glmnet(as.matrix(X),Y, family = "binomial", type.measure = "class")

# plot(cv_reg1) 
coef(cv_reg1, s = "lambda.min")
Y_final <- predict(cv_reg1, newx = as.matrix(X), s = "lambda.min", type = "class")
table(Y,Y_final)

conf_mat <- get.confusion_matrix(truth = Y, predicted = Y_final)
round((conf_mat[1,2] + conf_mat[2,1])/sum(conf_mat), 4)
round(get.BER(conf_mat),4)

#pour AUC predict en numeric
X <- as.matrix(X)
Y_final_num <- predict(cv_reg1, newx = X, s = "lambda.min", type = "response")
pred <- prediction(Y_final_num, Y)
perf_roc <- performance(pred, "tpr", "fpr")
perf_auc <- performance(pred, "auc")
auc_value <- perf_auc@y.values[[1]]
print(paste("AUC =", round(auc_value, 4)))


Y_test_pred_class <- predict(cv_reg1, newx = as.matrix(X_test), s = "lambda.min", type = "class")
conf_mat <- get.confusion_matrix(truth = Y_test, predicted = Y_test_pred_class)
round((conf_mat[1,2] + conf_mat[2,1])/sum(conf_mat),4)
round(get.BER(conf_mat),4)

Y_test_pred <- predict(cv_reg1, newx = as.matrix(X_test), s = "lambda.min", type = "response")
pred <- prediction(Y_test_pred, Y_test)
perf_roc <- performance(pred, "tpr", "fpr")
perf_auc <- performance(pred, "auc")
auc_value <- perf_auc@y.values[[1]]
print(paste("AUC =", round(auc_value, 4)))



plot(perf_roc, col = "blue", lwd = 2, main = "ROC Curve - ROCR")
# optimisation spécificité
tpr <- perf_roc@y.values[[1]]
fpr <- perf_roc@x.values[[1]]
specificity <- 1 - fpr
thresholds <- perf_roc@alpha.values[[1]]
# Tableau Se / Sp
roc_table <- data.frame(
  Threshold = round(thresholds, 4),
  Sensitivity = round(tpr, 4),
  Specificity = round(specificity, 4)
)
