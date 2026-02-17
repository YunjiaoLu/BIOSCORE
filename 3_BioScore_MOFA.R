library(data.table)
library(MOFA2)
library(missForest)
library(parallel)
library(BiocParallel) # To enable MulticoreParam function
library(xtable)
library(mixOmics)
library(ggplot2)
library(gridExtra)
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
thresh_nonzero <- dim(db_muta_vaf)[1] - 2
var_nearzero <- rownames(nearZeroVar(db_muta_vaf, thresh_nonzero)$Metrics) # only one mutation among all patients
db_muta_vaf <- db_muta_vaf[, colnames(db_muta_vaf)[!is.element(colnames(db_muta_vaf), var_nearzero)]]

db_prot_sel <- db_prot[, c("CCL4", "CXCL1", "VEGF.A", "CXCL4.PF4", "EGF",
	"IL.1RA", "S100A9", "Osteoprotegerin", "CD25", "Osteopontin", "YKL.40", "CXCL10", "IL1b",
	"S100A8_A9", "FGF.23", "TIMP.1")]
# Proteomics: data log2 transformation
db_prot_log2 <- data.frame(matrix(NA, nrow = dim(db_prot_sel)[1], ncol = dim(db_prot_sel)[2]))

colnames(db_prot_log2) = paste0("LOG2_", colnames(db_prot_sel))
for (var_name in colnames(db_prot_sel)){
	db_prot_log2[, paste0("LOG2_", var_name)] <- log2(db_prot_sel[, var_name])
}
# Proteomics: remove sample median
for (var_name in colnames(db_prot_log2)){
	db_prot_log2_rmMed <- apply(db_prot_log2, 2, function(x) {x - median(x)}) 
}

for (var_name in colnames(db_clin)){
	pdf(file = paste0("graphs/hist_clin_", var_name, ".pdf"))
		hist(db_clin[, var_name])
	dev.off()
}
# Clinical data :
# gaussian variables: NFS_PLAQUETTES_VAL, NFS_PNN_VAL, NFS_MONOCYTES_VAL, NFS_HB_VAL, NFS_GB_VAL, MESURE_RATE, 
# binary variables: SEXE, LDH
# log2 transformation: NFS_PNE_VAL, NFS_PNB_VAL, NFS_MYELEMIE_VAL, NFS_LYMPHOCYTES_VAL, MEDIANE_ELASTO

db_clin_trans <- data.frame(matrix(NA, nrow = dim(db_clin)[1], ncol = dim(db_clin)[2] - 2))
vaf_clin_toTrans <- c("NFS_PNE_VAL", "NFS_PNB_VAL", "NFS_MYELEMIE_VAL", "NFS_LYMPHOCYTES_VAL", 
"MEDIANE_ELASTO", "CD34_CIRCULANTES_VALEUR")
colnames(db_clin_trans) <- c(paste0("LOG2_", vaf_clin_toTrans), 
	"NFS_PLAQUETTES_VAL", "NFS_PNN_VAL", "NFS_MONOCYTES_VAL", "NFS_HB_VAL", "NFS_GB_VAL", 
	"MESURE_RATE", "AGE_DIAG")
for (var_name in colnames(db_clin)){
	if (is.element(var_name, vaf_clin_toTrans)){
		db_clin_trans[, paste0("LOG2_", var_name)] <- db_clin[, var_name]
	}
	if ((!is.element(var_name, vaf_clin_toTrans)) & (!is.element(var_name, c("SEXE", "LDH")))){
		db_clin_trans[, var_name] <- db_clin[, var_name]
	}
}
for (var_name in vaf_clin_toTrans){
	pdf(file = paste0("graphs/hist_clin_log2_", var_name, ".pdf"))
		hist(log2(db_clin[, var_name]))
	dev.off()
}
db_clin_trans <- apply(db_clin_trans, 2, function(x) {(x-mean(x, na.rm=TRUE))/sd(x, na.rm=TRUE)})

db_muta_count <- apply(db_muta_vaf, 2, function(x) {x[x>0] = 1; return(x)})
data_bs <- list(clin = t(db_clin_trans),
	muta = t(db_muta_count),
	prot = t(db_prot_log2_rmMed))	

MOFAobject <- create_mofa(data_bs)
data_opts <- get_default_data_options(MOFAobject)
model_opts <- get_default_model_options(MOFAobject)
model_opts$num_factors <- 10
model_opts$likelihoods["muta"] = "bernoulli"
train_opts <- get_default_training_options(MOFAobject)
MOFAobject <- prepare_mofa(
  object = MOFAobject,
  data_options = data_opts,
  model_options = model_opts,
  training_options = train_opts
)
outfile = file.path("res/model.hdf5")
start_time = Sys.time()
MOFAobject.trained <- run_mofa(MOFAobject, outfile, use_basilisk=TRUE)
end_time <- Sys.time()
start_time - end_time
# time lapsed: 

# ############### Downstream analysis ##################
# Add metadata to the model 
# filepath <- file.path("res/model.hdf5")
# system.file("res", "model.hdf5", package = "MOFA2")
# MOFAobject.trained <- load_model(filepath)

sample_metadata <- data.frame(
  sample = samples_names(MOFAobject.trained)[[1]],
  LDH = db_clin$LDH,
  SEX = db_clin$SEXE
)
samples_metadata(MOFAobject) <- sample_metadata

# Correlation between factors
pdf(file ="graphs/MOFA/cor_factors.pdf")
plot_factor_cor(MOFAobject.trained)
dev.off()

# Plot variance decomposition
pdf(file = "graphs/MOFA/var_explained.pdf")
plot_variance_explained(MOFAobject.trained, max_r2=15)
dev.off()


pdf(file = "graphs/MOFA/var_total_explained.pdf")
plot_variance_explained(MOFAobject.trained, plot_total = T)[[2]]
dev.off()

########## Characterization of factor 1

pdf(file = "graphs/MOFA/weigth_plot_muta.pdf")
par(mfrow = c(2, 2))
plot_weights(MOFAobject.trained,
  view = "muta",
  factor = 1,
  nfeatures = 10,     # Number of features to highlight
  scale = TRUE,          # Scale weights from -1 to 1
  abs = FALSE             # Take the absolute value?
)
plot_weights(MOFAobject.trained,
  view = "muta",
  factor = 2,
  nfeatures = 10,     # Number of features to highlight
  scale = TRUE,          # Scale weights from -1 to 1
  abs = FALSE             # Take the absolute value?
)
plot_weights(MOFAobject.trained,
  view = "muta",
  factor = 3,
  nfeatures = 10,     # Number of features to highlight
  scale = TRUE,          # Scale weights from -1 to 1
  abs = FALSE             # Take the absolute value?
)
plot_weights(MOFAobject.trained,
  view = "muta",
  factor = 4,
  nfeatures = 4,     # Number of features to highlight
  scale = TRUE,          # Scale weights from -1 to 1
  abs = FALSE             # Take the absolute value?
)
dev.off()


pdf(file = "graphs/MOFA/weigth_plot_prot1.pdf")
plot_weight_prot1 <- plot_weights(MOFAobject.trained,
  view = "prot",
  factor = 1,
  nfeatures = 4,     # Number of features to highlight
  scale = TRUE,          # Scale weights from -1 to 1
  abs = FALSE             # Take the absolute value?
)
dev.off()
# Dimensionality of the factor matrix: 200 samples, 15 factors
MOFAobject.trained@expectations$Z$group1
# Dimensionality of the mRNA Weight matrix: 5000 features, 15 factors
MOFAobject.trained@expectations$W$muta

########## Pairwise features colored by diagnostics ###########
df_plot_factors <- cbind(MOFAobject.trained@expectations$Z$group1, db_diag)

p_fac12_NMP <- ggplot(df_plot_factors, aes(x=Factor1, y=Factor2, shape=NMP_FINAL, color=NMP_FINAL)) + 
    geom_point() +
    theme(aspect.ratio=1)
p_fac13_NMP <- ggplot(df_plot_factors, aes(x=Factor1, y=Factor3, shape=NMP_FINAL, color=NMP_FINAL)) + 
    geom_point() +
    theme(aspect.ratio=1)
p_fac23_NMP <- ggplot(df_plot_factors, aes(x=Factor2, y=Factor3, shape=NMP_FINAL, color=NMP_FINAL)) + 
    geom_point() +
    theme(aspect.ratio=1)

df_plot_factors1 <- df_plot_factors[is.element(df_plot_factors$RELECTURE_BOM2, c("MFP", "TE", "preMF")),]
p_fac12_REL <- ggplot(df_plot_factors1, aes(x=Factor1, y=Factor2, shape=RELECTURE_BOM2, color=RELECTURE_BOM2)) + 
    geom_point() +
    theme(aspect.ratio=1)
p_fac13_REL <- ggplot(df_plot_factors1, aes(x=Factor1, y=Factor3, shape=RELECTURE_BOM2, color=RELECTURE_BOM2)) + 
    geom_point() +
    theme(aspect.ratio=1)
p_fac23_REL <- ggplot(df_plot_factors1, aes(x=Factor2, y=Factor3, shape=RELECTURE_BOM2, color=RELECTURE_BOM2)) + 
    geom_point() +
    theme(aspect.ratio=1)

df_plot_factors2 <- df_plot_factors[is.element(df_plot_factors$FIBROSE_POUR_DIABLO, c("0", "1", "2")),]
p_fac12_FIB <- ggplot(df_plot_factors2, aes(x=Factor1, y=Factor2, shape=FIBROSE_POUR_DIABLO, color=FIBROSE_POUR_DIABLO)) + 
    geom_point() +
    theme(aspect.ratio=1)
p_fac13_FIB <- ggplot(df_plot_factors2, aes(x=Factor1, y=Factor3, shape=FIBROSE_POUR_DIABLO, color=FIBROSE_POUR_DIABLO)) + 
    geom_point() +
    theme(aspect.ratio=1)
p_fac23_FIB <- ggplot(df_plot_factors2, aes(x=Factor2, y=Factor3, shape=FIBROSE_POUR_DIABLO, color=FIBROSE_POUR_DIABLO)) + 
    geom_point() +
    theme(aspect.ratio=1)
ggsave(
   filename = "graphs/MOFA/pairwise_factors.pdf", 
   plot = marrangeGrob(
   	list(p_fac12_NMP, p_fac13_NMP, p_fac23_NMP, 
   		p_fac12_REL, p_fac13_REL, p_fac23_REL,
   		p_fac12_FIB, p_fac13_FIB, p_fac23_FIB), 
   	nrow=3, ncol=3), 
   width = 15, height = 9
)