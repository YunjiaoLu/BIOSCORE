library(readxl)
library(ggplot2)
library(dplyr)
library(dunn.test)
library(data.table)
library(xtable)

DataG <- read_xlsx("data/BIOSCORESMP_2025-08-27.xlsx")
# Exclusion 3 patients non MPN
DataG <- DataG[-(which(DataG$DIAGNOSTIC_FINAL=="Pas de NMP")), ]

Data_edited <- read_xlsx("data/Sankey_initial2.xlsx") # To read variable RELECTURE_BOM
Data_Fibrose <- read_xlsx("data/BIOSCORESMP_FIBROSE_DIABLO.xlsx") # To read variable Niveau Fibrose (reedited by Damien 21/11/2025)

table(DataG$DIAGNOSTIC_FINAL)
table(DataG$RELECTURE_BOM_MF)
table(DataG$RELECTURE_BOM)
table(DataG$NMP_FINAL,DataG$CENTRE)
DataG$NMP_FINAL[DataG$NMP_FINAL == "PréMF"] = "PreMF"

RELECTURE_BOM_cat <- rep("", dim(DataG)[1])
RELECTURE_BOM_cat[is.element(DataG$RELECTURE_BOM, c("inclassé", "inclassée", "Inclassée", "NE", "NF", "non contributif", "non contributif TE", "non contribtif TE/"))] <- "non_classified"
RELECTURE_BOM_cat[is.element(DataG$RELECTURE_BOM, c("préfib", "PréMF", "préMF", "Pré-MF", "plutôt MF pré-fibrotique", "inclassée plutôt MF pré-fibrotique", " inclassée plutôt MF",
                                                    "Inclassée plutôt MF préfib", "inclassée plutôt préMF", "inclassée plutôt MF préfib"))] <- "preMF"
RELECTURE_BOM_cat[is.element(DataG$RELECTURE_BOM, c("inclassée plutôt TE GEBOM", "TE", "TE+MASTOCYTOSE"))] <- "ET"
RELECTURE_BOM_cat[is.element(DataG$RELECTURE_BOM, c("MF"))] <- "MFP"
DataG$RELECTURE_BOM_cat <- RELECTURE_BOM_cat

variables_clin <- c("PATIENT",
                    "CENTRE",
                    "NMP_FINAL",
                    "SEXE",
                    "AGE_DIAG",
                    "NFS_HB_VAL",
                    "NFS_PLAQUETTES_VAL",
                    "NFS_GB_VAL",
                    "NFS_PNN_VAL",
                    "NFS_PNE_VAL",
                    "NFS_PNB_VAL",
                    "NFS_LYMPHOCYTES_VAL",
                    "NFS_MONOCYTES_VAL",
                    "NFS_MYELEMIE_VAL",
                    "LDH",
                    "CD34_CIRCULANTES_VALEUR",
                    "MESURE_RATE",
		    		"MEDIANE_ELASTO"
)
db_clinique <- DataG[ , variables_clin]
db_clinique$SEXE <- ifelse(db_clinique$SEXE=="HOMME",1,0)
db_clinique$SEXE <- as.factor(db_clinique$SEXE)
db_clinique$AGE_DIAG <- as.numeric(db_clinique$AGE_DIAG)
db_clinique$NFS_HB_VAL <- as.numeric(db_clinique$NFS_HB_VAL)
db_clinique$NFS_PNB_VAL <- as.numeric(db_clinique$NFS_PNB_VAL)
db_clinique$NFS_PNE_VAL <- as.numeric(db_clinique$NFS_PNE_VAL)
db_clinique$NFS_LYMPHOCYTES_VAL <- as.numeric(db_clinique$NFS_LYMPHOCYTES_VAL)
db_clinique$NFS_MYELEMIE_VAL <- as.numeric(db_clinique$NFS_MYELEMIE_VAL)
db_clinique$LDH <- as.factor(db_clinique$LDH)
db_clinique$LDH <- ifelse(db_clinique$LDH=="Elevée",1,
                          ifelse(db_clinique$LDH=="Normale",0,NA))
db_clinique$LDH <- as.factor(db_clinique$LDH)
db_clinique$CD34_CIRCULANTES_VALEUR <- as.numeric(db_clinique$CD34_CIRCULANTES_VALEUR)
db_clinique$MESURE_RATE <- as.numeric(db_clinique$MESURE_RATE)
db_clinique$MEDIANE_ELASTO <- as.numeric(db_clinique$MEDIANE_ELASTO)
summary(db_clinique)
write.table(db_clinique,
	"data/db_clinique.txt",
	row.names = FALSE
)

db_diag <- merge(DataG[, c("PATIENT", "NMP_FINAL", "RELECTURE_BOM_cat")], Data_edited[, c("PATIENT","RELECTURE_BOM2")], by = "PATIENT")
db_diag <- merge(db_diag, Data_Fibrose, by = "PATIENT")
summary(db_diag)
write.table(db_diag, "data/db_diag.txt", row.names = FALSE)
# Définir les couleurs manuellement (modifiable)
couleurs_NMP <- c("TE" = "#33A02C",      
                  "PreMF" = "#1F78B4",   
                  "MFP" = "#E31A1C",     
                  "MPN-U" = "#FF7F00")   


# DIAG_BIOPSIE_MEDUL represents At inclusion (local diagnosis) in the first column of Figure 1
# NMP_FINAL represents "Adjudication commitee" in the third column of Figure 1


########################################
# Descriptive statistics
########################################
db_clinique <- as.data.table(db_clinique)
setkey(db_clinique, NMP_FINAL)

variables_clin_mes <- c("NFS_HB_VAL", "NFS_PLAQUETTES_VAL", "NFS_GB_VAL", "NFS_PNN_VAL", "NFS_PNE_VAL",
                    "NFS_PNB_VAL", "NFS_LYMPHOCYTES_VAL", "NFS_MONOCYTES_VAL", "NFS_MYELEMIE_VAL",
                    "CD34_CIRCULANTES_VALEUR", "MESURE_RATE", "MEDIANE_ELASTO")
wilcox_test_centers <- data.frame(matrix(ncol = length(variables_clin_mes), nrow = 5))
colnames(wilcox_test_centers) <- variables_clin_mes
rownames(wilcox_test_centers) <- c("All", names(table(db_clinique$NMP_FINAL)))
for (vec_clin in variables_clin_mes) {
	test_p <- db_clinique[ ,pairwise.wilcox.test(get(vec_clin), CENTRE, p.adjust.method = "none")$p.value, by = .(NMP_FINAL)]
	wilcox_test_centers[test_p$NMP_FINAL, vec_clin] <- test_p$V1
	wilcox_test_centers["All", vec_clin] <- db_clinique[ ,pairwise.wilcox.test(get(vec_clin), CENTRE, p.adjust.method = "none")$p.value]
}

print(xtable(t(wilcox_test_centers), digits = 4), type = "latex")
# wilcoxon test shows that the measurement CD34_CIRCULANTES_VALEUR is significantly different in two centers.
####################################
# Preprocessing of clincal data
####################################
# Normalisation elasto et CD34 par centre 
db_clinique[, MEDIANE_ELASTO_Z := (MEDIANE_ELASTO - mean(MEDIANE_ELASTO, na.rm = TRUE))/sd(MEDIANE_ELASTO, na.rm = TRUE), by = .(CENTRE)]
db_clinique[, CD34_CIRCULANTES_VALEUR_Z := (CD34_CIRCULANTES_VALEUR - mean(CD34_CIRCULANTES_VALEUR, na.rm = TRUE))/
	sd(CD34_CIRCULANTES_VALEUR, na.rm = TRUE), by = .(CENTRE)]

# Exclure le groupe MPN-U pour stats
db_clinique <- db_clinique[c("TE", "PreMF", "MFP")]

# Test de Mann-Whitney pairwise
variables_clin_sub <- c("CD34_CIRCULANTES_VALEUR_Z", "MESURE_RATE", "MEDIANE_ELASTO_Z")
wilcox_test_modalities <- data.frame(matrix(ncol = length(variables_clin_sub), nrow = 3))
colnames(wilcox_test_modalities) <- variables_clin_sub
rownames(wilcox_test_modalities) <- c("TE vs PreMF", "TE vs MFP", "PreMF vs MFP")
for (vec_clin in variables_clin_sub) {
	pw.test <- db_clinique[ ,pairwise.wilcox.test(get(vec_clin), NMP_FINAL, p.adjust.method = "none")$p.value]
	if (tryCatch(pw.test["MFP", "TE"], error = function(e) return(TRUE))) {
		wilcox_test_modalities["TE vs MFP", vec_clin] <- pw.test["TE", "MFP"]
	}else{
		wilcox_test_modalities["TE vs MFP", vec_clin] <- pw.test["MFP", "TE"]
	}
	if (tryCatch(pw.test["PreMFP", "TE"], error = function(e) return(TRUE))) {
		wilcox_test_modalities["TE vs PreMF", vec_clin] <- pw.test["TE", "PreMF"]
	}else{
		wilcox_test_modalities["TE vs PreMF", vec_clin] <- pw.test["PreMF", "TE"]
	}
	if (tryCatch(pw.test["MFP", "PreMF"], error = function(e) return(TRUE))) {
		wilcox_test_modalities["PreMF vs MFP", vec_clin] <- pw.test["PreMF", "MFP"]
	}else{
		wilcox_test_modalities["PreMF vs MFP", vec_clin] <- pw.test["MFP", "PreMF"]
	}
}
print(xtable(t(wilcox_test_modalities), digits = 4), type = "latex")
# Descriptive graphs
ggplot(DataG, aes(x = NMP_FINAL, y = MEDIANE_ELASTO_Z)) +
  geom_violin(aes(fill = NMP_FINAL), alpha = 0.7, scale = "width") +
  geom_boxplot(width = 0.05, alpha = 0.8, outlier.shape = NA) +
  geom_jitter(width = 0.2, height = 0, alpha = 0.6, size = 1) +
  scale_fill_manual(values = couleurs_NMP) +
  scale_y_continuous() +
  labs(
    title = "",
    x = "",
    y = "Normalized elastography"
  ) + 
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5),
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank(),
    legend.position = "none"  # Supprimer la légende car redondante avec l'axe x
  )

ggplot(DataG, aes(x = NMP_FINAL, y = MESURE_RATE)) +
  geom_violin(aes(fill = NMP_FINAL), alpha = 0.7, scale = "width") +
  geom_boxplot(width = 0.05, alpha = 0.8, outlier.shape = NA) +
  geom_jitter(width = 0.2, height = 0, alpha = 0.6, size = 1) +
  scale_fill_manual(values = couleurs_NMP) +
  scale_y_continuous() +
  labs(
    title = "",
    x = "",
    y = "Spleen size by ultrasounds (cm)"
  ) + 
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5),
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank(),
    legend.position = "none"  # Supprimer la légende car redondante avec l'axe x
  )
#Violin mediane selon groupes - Spleen size is considerably larger in MFP group than in other groups (MFP-U, PreMF, ET)


ggplot(DataG, aes(x = NMP_FINAL, y = CD34_CIRCULANTES_VALEUR)) +
  geom_violin(aes(fill = NMP_FINAL), alpha = 0.7, scale = "width") +
  geom_boxplot(width = 0.05, alpha = 0.8, outlier.shape = NA) +
  geom_jitter(width = 0.2, height = 0, alpha = 0.6, size = 1) +
  scale_fill_manual(values = couleurs_NMP) +
  scale_y_log10(
    limits = c(1, 500),       # Limites y
    breaks = c( 1,2.5, 10, 25, 100, 500),  # Optionnel : breaks personnalisés
    labels = scales::comma_format()          # Optionnel : formatage des labels
  ) +
  labs(
    title = "",
    x = "",
    y = "Circulating CD34+ cells (/µL)"
  ) + 
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5),
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank(),
    legend.position = "none"  # Supprimer la légende car redondante avec l'axe x
  )


#########################################
#  Analyse des donnees NGS
#########################################
DataG <- read_xlsx("data/BIOSCORESMP_2025-08-27.xlsx")
# Exclusion 3 patients non MPN
DataG <- DataG[-(which(DataG$DIAGNOSTIC_FINAL=="Pas de NMP")), ]

db_muta<-as.data.table(read_xlsx("data/20250601-BaseNGS-v7.xlsx"))

genes_muta <- unique(db_muta$Gene.refGene[is.element(db_muta$Classification_mutation, c("A","B"))])
genes_muta_driver <- c("JAK2", "CALR", "MPL")
db_muta_vaf <- as.data.frame(matrix(0, nrow = length(unique(DataG$PATIENT)), ncol = (length(genes_muta)+length(genes_muta_driver))))
colnames(db_muta_vaf) <- c(paste0(genes_muta_driver, "_DRIVER"), paste0(genes_muta, "_VAF"))
db_muta_vaf$PATIENT <- unique(DataG$PATIENT)
# Driver mutation for all patients
db_muta_driver <- db_muta[is.element(db_muta$Classification_mutation, c("DRIVER2", "DRIVER")), c("PATIENT", "Classification_mutation", "Gene.refGene", "Mean_VAF")]
db_muta_nondriver <- db_muta[is.element(db_muta$Classification_mutation, c("A", "B")), c("PATIENT", "Classification_mutation", "Gene.refGene", "Mean_VAF")]
for (i in 1:dim(db_muta_driver)[1]){
	muta_driver_i <- db_muta_driver[i,]
	db_muta_vaf[db_muta_vaf$PATIENT == muta_driver_i$PATIENT, paste0(muta_driver_i$Gene.refGene, "_DRIVER")] <- muta_driver_i$Mean_VAF
}

for (i in 1:dim(db_muta_nondriver)[1]){
	muta_ab_i <- db_muta_nondriver[i,]
	db_muta_vaf[db_muta_vaf$PATIENT == muta_ab_i$PATIENT, paste0(muta_ab_i$Gene.refGene, "_VAF")] <- muta_ab_i$Mean_VAF
}
write.table(db_muta_vaf, 
	"data/db_muta_vaf.txt",
	row.names = FALSE
)

######################################
# Analyse donnees cytokine
######################################
db_prot<-as.data.table(
	read_xlsx("data/Analyse cytokines_patients_VF2_2024-168=ARSIT.xlsx")
)
db_prot <- db_prot[Inclusion == "Oui",]
setkey(db_prot, PATIENT)
oor_counts <- sapply(db_prot, function(col) sum(col == "OOR <", na.rm = TRUE))
#print(oor_counts)
#A retirer car indosable dans >25% cas : GM-CSF, IL-1 beta, IL-6, IL-10, IL-15, IFN-gamma, IL-12 p70, IL-17 et S100A8
cols_to_remove <- c("GM-CSF", "IL-1 beta", "IL-6", "IL-10", "IL-15", "IFN-gamma", "IL-12 p70", "IL-17", "S100A8")
cols_to_keep <- colnames(db_prot)[!(colnames(db_prot) %in% cols_to_remove)]
db_prot_clean <- db_prot[, ..cols_to_keep]
db_prot_clean[, Inclusion:=NULL]
db_prot_clean[, Numero_plan_plaque:=NULL]
db_prot_clean[, Commentaire:=NULL]
db_prot_clean[, Centre:=NULL]
for(col_idx in 2:dim(db_prot_clean)[2] ){
  col_name <- colnames(db_prot_clean)[col_idx]
  # Supprimer les * au début
  db_prot_clean[[col_name]] <- gsub("^\\*", "", db_prot_clean[[col_name]])
  
  # Remplacer "OOR <" par NA
  db_prot_clean[[col_name]][db_prot_clean[[col_name]] == "OOR <"] <- NA
  
  # Convertir en numérique
  db_prot_clean[[col_name]] <- as.numeric(db_prot_clean[[col_name]])
  
  # Index des valeurs négatives ou NA
  idx_replace <- which(is.na(db_prot_clean[[col_name]]) | db_prot_clean[[col_name]] < 0)
  
  if(length(idx_replace) > 0) {
    # Remplacement selon cytokine
    if(col_name %in% c("CCL4", "CXCL1")) { # 
      db_prot_clean[[col_name]][idx_replace] <- 10
    } else if(col_name == "IFN-gamma") { #
      db_prot_clean[[col_name]][idx_replace] <- 0.05
    } else {
      db_prot_clean[[col_name]][idx_replace] <- 0.1
    }
  }
}
write.table(db_prot_clean, 
	"data/db_prot.txt",
	row.names = FALSE
)

