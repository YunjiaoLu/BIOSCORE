library(readxl)
library(ggplot2)
library(dplyr)
library(dunn.test)
library(data.table)

DataG <- read_xlsx("data/BIOSCORESMP_2025-08-27.xlsx")
# Exclusion 3 patients non MPN
DataG <- DataG[-(which(DataG$DIAGNOSTIC_FINAL=="Pas de NMP")), ]

table(DataG$DIAGNOSTIC_FINAL)
table(DataG$RELECTURE_BOM_MF)
table(DataG$RELECTURE_BOM)
table(DataG$NMP_FINAL,DataG$CENTRE)
DataG$NMP_FINAL[DataG$NMP_FINAL == "PréMF"] = "PreMF"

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
db_diag <- DataG[, c("PATIENT", "NMP_FINAL")]
summary(db_diag)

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

library(xtable)
print(xtable(t(wilcox_test_centers)), type = "latex")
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
df<-read_xlsx("20250601-BaseNGS-v7.xlsx")
df$Mean_VAF <- as.numeric(as.character(df$Mean_VAF))
df$Gene.refGene <- as.character(df$Gene.refGene)

driver_df <- df %>% 
  group_by(PATIENT) %>% 
  summarise(
    Driver = if (any(Classification_mutation == "DRIVER")) {
      first(Gene.refGene[Classification_mutation == "DRIVER"])
    } else {
      "TN"
    },
    .groups = "drop"
  )

# Liste des gènes ciblés
driver_genes <- c("JAK2", "CALR", "MPL")

# Initialiser ces colonnes à 0 dans final_table
for (g in driver_genes) {
  colname <- paste0(g, "_DRIVER")
  driver_df[[colname]] <- 0
}

# Filtrer mutations DRIVER ou DRIVER2 sur ces gènes, récupérer max Mean_VAF si plusieurs
driver2_vaf <- df %>%
  filter(Gene.refGene %in% driver_genes,
         Classification_mutation %in% c("DRIVER", "DRIVER2")) %>%
  group_by(PATIENT, Gene.refGene) %>%
  summarise(max_VAF = max(Mean_VAF), .groups = "drop")

# Remplir final_table avec ces valeurs
for (i in seq_len(nrow(driver2_vaf))) {
  p <- driver2_vaf$PATIENT[i]
  g <- driver2_vaf$Gene.refGene[i]
  vaf <- driver2_vaf$max_VAF[i]
  colname <- paste0(g, "_DRIVER")
  driver_df[driver_df$PATIENT == p, colname] <- vaf
}

# 1. Gènes mutés A/B triés par fréquence globale
gene_freq <- df %>%
  filter(Classification_mutation %in% c("A","B")) %>%
  count(Gene.refGene, name = "freq") %>%
  arrange(desc(freq))

genes_AB <- gene_freq$Gene.refGene

# 2. Liste patients
patients <- df %>% distinct(PATIENT) %>% pull(PATIENT)

# 3. Tableau nombre total mutations A/B par patient et gène (count)
count_mut <- df %>%
  filter(Classification_mutation %in% c("A","B")) %>%
  group_by(PATIENT, Gene.refGene) %>%
  summarise(count = n(), .groups = "drop")

# 4. Init resultats counts à 0 pour chaque patient et gène
count_table <- data.frame(PATIENT = patients)
for (g in genes_AB) {
  count_table[[g]] <- 0
}

# 5. Remplir count_table avec les nombres de mutations
for (i in seq_len(nrow(count_mut))) {
  p <- count_mut$PATIENT[i]
  g <- count_mut$Gene.refGene[i]
  cpt <- count_mut$count[i]
  count_table[count_table$PATIENT == p, g] <- cpt
}

# 6. Calculer la somme totale SUM_AB par patient (mutations A/B)
count_table$SUM_AB <- rowSums(count_table[genes_AB])

# 7. Tableau VAF max par patient et gène (comme avant)
max_vaf <- df %>%
  filter(Classification_mutation %in% c("A","B")) %>%
  group_by(PATIENT, Gene.refGene) %>%
  summarise(max_VAF = max(Mean_VAF), .groups = "drop")

# 8. Init resultats VAF max à 0
vaf_table <- data.frame(PATIENT = patients)
for (g in genes_AB) {
  colname <- paste0(g, "_VAF")
  vaf_table[[colname]] <- 0
}

# 9. Remplir vaf_table avec max VAF
for (i in seq_len(nrow(max_vaf))) {
  p <- max_vaf$PATIENT[i]
  g <- max_vaf$Gene.refGene[i]
  vaf <- max_vaf$max_VAF[i]
  colname <- paste0(g, "_VAF")
  vaf_table[vaf_table$PATIENT == p, colname] <- vaf
}

# 10. Réordonner colonnes (PATIENT + gènes par fréquence)
count_table <- count_table %>%
  dplyr::select(PATIENT, all_of(genes_AB), SUM_AB)

vaf_table <- vaf_table %>%
  dplyr::select(PATIENT, paste0(genes_AB, "_VAF"))

# 11. Fusionner tout ensemble
final_table <- driver_df %>%
  left_join(count_table, by = "PATIENT") %>%
  left_join(vaf_table, by = "PATIENT")

#Ajout du diag au tableau NGS final, les 3 patients excluts le sont automatiquement
final_table <- merge(
  final_table, 
  DataG[, c("PATIENT", "NMP_FINAL")], 
  by = "PATIENT"
)

#################################
#################################
## Boucle pour analyse des genes 
#################################
#################################
final_table2<-final_table # on créé une table pour transfo muts en 0/1

# 1. TRANSFORMER LES MUTATIONS EN 0/1 DIRECTEMENT
final_table2 <- final_table2 %>%
  mutate(across(6:37, ~ ifelse(.x > 0, 1, 0)))

# 2. PREMIER TABLEAU : Résumé par diagnostic
# Approche plus directe : calculer pour chaque diagnostic séparément puis assembler
diagnostics <- unique(final_table2$NMP_FINAL)
gene_names <- names(final_table2)[6:37]

# Créer le tableau final
tableau1 <- data.frame(Gene = gene_names)

# Pour chaque diagnostic
for(diag in diagnostics) {
  subset_data <- final_table2[final_table2$NMP_FINAL == diag, ]
  n_total <- nrow(subset_data)
  
  # Calculer pour chaque gène
  stats <- sapply(gene_names, function(gene) {
    n_mutated <- sum(subset_data[[gene]] == 1, na.rm = TRUE)
    pct_mutated <- round((n_mutated / n_total) * 100, 1)
    paste0(n_mutated, " (", pct_mutated, "%)")
  })
  
  # Nom de colonne avec l'effectif total
  col_name <- paste0(diag, " (n=", n_total, ")")
  tableau1[[col_name]] <- stats
}

print("=== TABLEAU 1: Mutations par diagnostic ===")

kable(tableau1, 
      caption = "Nombre et pourcentage d'échantillons mutés par gène et diagnostic",
      align = "c") %>%
  kable_styling(bootstrap_options = c("striped", "hover", "condensed"),
                full_width = FALSE,
                font_size = 12) %>%
  scroll_box(width = "100%", height = "500px")

# 3. SECOND TABLEAU : Tests de Fisher
# Fonction simple pour Fisher test entre deux groupes
fisher_test_gene <- function(data, gene_col, group1, group2) {
  # Filtrer les données pour les deux groupes seulement
  data_subset <- data[data$NMP_FINAL %in% c(group1, group2) & !is.na(data[[gene_col]]), ]
  
  if(nrow(data_subset) == 0) return(NA)
  
  # Créer la table de contingence
  tab <- table(data_subset$NMP_FINAL, data_subset[[gene_col]])
  
  # Vérifier qu'on a bien une table 2x2
  if(nrow(tab) == 2 && ncol(tab) == 2) {
    return(fisher.test(tab)$p.value)
  }
  return(NA)
}

# Obtenir toutes les paires de diagnostics
diagnostics <- unique(final_table2$NMP_FINAL)
gene_names <- names(final_table2)[6:37]

# Créer le tableau des tests
tableau2 <- data.frame(Gene = gene_names)

# Pour chaque paire de diagnostics
for(i in 1:(length(diagnostics)-1)) {
  for(j in (i+1):length(diagnostics)) {
    diag1 <- diagnostics[i]
    diag2 <- diagnostics[j]
    col_name <- paste0(diag1, "_vs_", diag2)
    
    # Test pour chaque gène
    p_values <- sapply(gene_names, function(gene) {
      fisher_test_gene(final_table2, gene, diag1, diag2)
    })
    
    tableau2[[col_name]] <- round(p_values, 6)
  }
}

print("\n=== TABLEAU 2: Tests de Fisher (p-values) ===")


kable(tableau2, 
      caption = "P-values des tests exacts de Fisher entre diagnostics",
      align = "c",
      digits = 6) %>%
  kable_styling(bootstrap_options = c("striped", "hover", "condensed"),
                full_width = FALSE,
                font_size = 11) %>%
  scroll_box(width = "100%", height = "500px")

```

```{r autres figures génomique, warning=FALSE}
# Violins des charges alléliques
# Ordonner les niveaux de NMP_FINAL
final_table$NMP_FINAL <- factor(final_table$NMP_FINAL, levels = c("TE", "PreMF", "MFP", "MPN-U"))

#JAK2
final_table_JAK2<-subset(final_table,final_table$JAK2_DRIVER>0)
final_table_JAK2$JAK2_DRIVER<-final_table_JAK2$JAK2_DRIVER*100

ggplot(final_table_JAK2, aes(x = NMP_FINAL, y = JAK2_DRIVER)) +
  geom_violin(aes(fill = NMP_FINAL), alpha = 0.7, scale = "area") +
  geom_boxplot(width = 0.05, alpha = 0.8, outlier.shape = NA) +
  geom_jitter(width = 0.2, height = 0, alpha = 0.6, size = 1) +
  scale_fill_manual(values = couleurs_NMP) +
  scale_y_continuous(limits = c(0, 100)) +
  labs(
    title = "",
    x = "",
    y = "JAK2V617F VAF"
  ) + 
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5),
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank(),
    legend.position = "none"  # Supprimer la légende car redondante avec l'axe x
  )

# Exclure le groupe MPN-U pour stats
final_table_JAK2_no_MPN_U <- subset(final_table_JAK2, NMP_FINAL != "MPN-U")
# Test de Mann-Whitney pairwise
res_mann_whitney <- pairwise.wilcox.test(
  x = final_table_JAK2_no_MPN_U$JAK2_DRIVER,  # La variable quantitative
  g = final_table_JAK2_no_MPN_U$NMP_FINAL,    # Les groupes
  p.adjust.method = "BH"             # Correction Benjamini-Hochberg
)

# Affichage des résultats
print(res_mann_whitney)

#CALR
final_table_CALR<-subset(final_table,final_table$CALR_DRIVER>0)
final_table_CALR$CALR_DRIVER<-final_table_CALR$CALR_DRIVER*100

ggplot(final_table_CALR, aes(x = NMP_FINAL, y = CALR_DRIVER)) +
  geom_violin(aes(fill = NMP_FINAL), alpha = 0.7, scale = "width") +
  geom_boxplot(width = 0.05, alpha = 0.8, outlier.shape = NA) +
  geom_jitter(width = 0.2, height = 0, alpha = 0.6, size = 1) +
  scale_fill_manual(values = couleurs_NMP) +
  scale_y_continuous(limits = c(0, 100)) +
  labs(
    title = "",
    x = "",
    y = "CALR VAF"
  ) + 
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5),
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank(),
    legend.position = "none"  # Supprimer la légende car redondante avec l'axe x
  )

# Exclure le groupe MPN-U pour stats
final_table_CALR_no_MPN_U <- subset(final_table_CALR, NMP_FINAL != "MPN-U")
# Test de Mann-Whitney pairwise
res_mann_whitney <- pairwise.wilcox.test(
  x = final_table_CALR_no_MPN_U$CALR_DRIVER,  # La variable quantitative
  g = final_table_CALR_no_MPN_U$NMP_FINAL,    # Les groupes
  p.adjust.method = "BH"             # Correction Benjamini-Hochberg
)

# Affichage des résultats
print(res_mann_whitney)

#Pie plots nb mutations
final_table$SUM_AB2<-ifelse(final_table$SUM_AB>2,">2",final_table$SUM_AB)
final_table$SUM_AB2<-as.factor(final_table$SUM_AB2)
table(final_table$SUM_AB2,final_table$NMP_FINAL)

data_pie <- final_table %>%
  group_by(NMP_FINAL, SUM_AB2) %>%
  summarise(Count = n(), .groups = "drop") %>%
  group_by(NMP_FINAL) %>%
  mutate(Proportion = Count / sum(Count)) %>%
  arrange(NMP_FINAL, SUM_AB2) %>%
  mutate(
    Label = ifelse(Count == 0, "", sprintf("%.1f%%", Proportion * 100)),     # format 1 décimale
    LabelColor = ifelse(SUM_AB2 == "0", "#000000", "#FFFFFF")               # noir pour 0, blanc sinon
  )


palette_gris <- c("0" = "#FFFFFF",    # Blanc pour 0
                  "1" = "#CCCCCC",    # Gris clair
                  "2" = "#888888",    # Gris moyen
                  ">2" = "#444444")   # Gris foncé

ggplot(data_pie, aes(x = "", y = Proportion, fill = SUM_AB2)) +
  geom_bar(stat = "identity", width = 1, color = "black", linewidth = 0.5) +   # contours noirs
  coord_polar(theta = "y", direction = -1, start = pi/2) +                    # sens horaire, position de départ
  facet_wrap(~ NMP_FINAL, nrow = 1) +                                         # 4 plots sur une ligne
  geom_text(aes(label = Label, color = LabelColor),
            position = position_stack(vjust = 0.5),
            size = 3.5,
            show.legend = FALSE) +
  scale_fill_manual(values = palette_gris) +
  scale_color_identity() +                                                    # utilise LabelColor tel quel
  theme_void() +
  theme(
    strip.text = element_text(size = 12, face = "bold"),
    legend.position = "bottom",
    legend.title = element_blank(),
    panel.spacing = unit(1, "lines")
  )
#stats
data_filtered <- subset(final_table, NMP_FINAL != "MPN-U")
modalites <- levels(droplevels(data_filtered$NMP_FINAL))
pairs <- combn(modalites, 2, simplify = FALSE)
tab <- table(data_filtered$SUM_AB>1, data_filtered$NMP_FINAL)
tab <- table(data_filtered$SUM_AB2, data_filtered$NMP_FINAL)
results <- data.frame(
  Comparaison = character(),
  P_Value = numeric(),
  stringsAsFactors = FALSE
)

for (pair in pairs) {
  sub_tab <- tab[, pair]
  test <- fisher.test(sub_tab)
  
  results <- rbind(
    results,
    data.frame(Comparaison = paste(pair, collapse = " vs "),
               P_Value = test$p.value)
  )
}

results$P_Value_BH <- p.adjust(results$P_Value, method = "BH")
results <- results[order(results$P_Value_BH), ]
print(results)

#HMR
data_filtered$HMR<- ifelse(data_filtered$IDH2_VAF>0 | data_filtered$SRSF2_VAF>0 | data_filtered$U2AF1_VAF>0, "HMR", "no HMR")

tab <- table(data_filtered$HMR, data_filtered$NMP_FINAL)
results <- data.frame(
  Comparaison = character(),
  P_Value = numeric(),
  stringsAsFactors = FALSE
)

for (pair in pairs) {
  sub_tab <- tab[, pair]
  test <- fisher.test(sub_tab)
  
  results <- rbind(
    results,
    data.frame(Comparaison = paste(pair, collapse = " vs "),
               P_Value = test$p.value)
  )
}

results$P_Value_BH <- p.adjust(results$P_Value, method = "BH")
results <- results[order(results$P_Value_BH), ]
print(results)

#######################3
# Oncoplot
########################
#--- Tri final table --#
names(final_table) <- make.unique(names(final_table))
# Définir l'ordre voulu
ordre_driver <- c("JAK2", "CALR", "MPL", "TN")
ordre_nmp    <- c("TE", "PreMF", "MFP", "MPN-U")

# Convertir en facteur avec l'ordre défini
final_table$NMP_FINAL <- factor(final_table$NMP_FINAL, levels = ordre_nmp)
final_table$Driver    <- factor(final_table$Driver,    levels = ordre_driver)

# Trier selon NMP_FINAL, Driver, puis les autres critères
final_table <- final_table %>%
  arrange(NMP_FINAL, Driver,
          desc(TET2), desc(ASXL1), desc(DNMT3A),
          desc(SRSF2), desc(CBL), desc(SUM_AB))

# --- Sélection & nettoyage ---------------------------------------------------
driver_cols <- c("JAK2_DRIVER", "CALR_DRIVER", "MPL_DRIVER")

# Colonnes VAF additionnelles (= tout ce qui finit par "_VAF" hors driver 3)
add_vaf_cols <- grep("_VAF$", names(final_table), value = TRUE)
add_vaf_cols <- setdiff(add_vaf_cols, driver_cols)

# 0–1) TOTAL mutations (SUM_AB + éventuel driver)
final_table$n_driver <- rowSums(final_table[driver_cols] > 0)
total_mut <- final_table$SUM_AB + final_table$n_driver
names(total_mut) <- final_table$PATIENT

# 2) matrice VAF driver (3 lignes × patients)
mat_driver <- final_table %>%
  dplyr::select(PATIENT, all_of(driver_cols)) %>%
  column_to_rownames("PATIENT") %>%  # met la colonne PATIENT en noms des lignes
  t()
rownames(mat_driver) <- c("JAK2V617F", "CALR", "MPL")

# 3) matrice VAF additionnelles
mat_add <- final_table %>%
  dplyr::select(PATIENT, all_of(add_vaf_cols)) %>%
  column_to_rownames("PATIENT") %>%
  t()

# Pour ht_driver
rownames(mat_driver) <- gsub("_DRIVER$", "", rownames(mat_driver))

# Pour ht_add
rownames(mat_add) <- gsub("_VAF$", "", rownames(mat_add))

###############################################################################
## 3. ASTÉRISQUE si ≥2 mutations sur un gène ---------------------------------
###############################################################################
# On part du 'count_table' obtenu avant (PATIENT + colonnes gènes counts)
# -> on ne garde que gènes qui existent dans add_vaf_cols

count_table_reordered <- count_table[
  match(final_table$PATIENT, count_table$PATIENT),
]

asterix_matrix <- count_table_reordered %>%
  dplyr::select(PATIENT, all_of(gsub("_VAF$", "", add_vaf_cols))) %>%
  {
    rownames(.) <- .$PATIENT
    .[["PATIENT"]] <- NULL
    .
  } %>%
  t() >= 2

#### Ordre ######



###############################################################################
## % PATIENTS MUTÉS PAR GÈNE (annotation droite)
###############################################################################
n_pat  <- length(patients)
pct_mut <- rowSums(mat_add > 0) / n_pat * 100
names(pct_mut) <- rownames(mat_add)

###############################################################################
## 4. PALETTE & ANNOTATIONS ---------------------------------------------------
###############################################################################
# Gradient blanc -> rouge 0–100
col_fun <- colorRamp2(
  c(0, 1, 100),
  c("white", "#FADBD8", "#B71C1C")
)

row_anno <- rowAnnotation(
  " " = anno_barplot(
    pct_mut,
    border = FALSE,
    gp = gpar(fill = "grey50"),
    width = unit(18, "mm"),
    axis_param = list(side = "top", labels_rot = 0, at = c(0, 20))
  ),
  "%" = anno_text(sprintf("%.0f%%", pct_mut), gp = gpar(fontsize = 9), just = "left"),
  annotation_name_side = "top"
)


###############################################################################
## 5.  ANNOTATION BARPLOT au‑dessus des colonnes
###############################################################################
top_bar <- HeatmapAnnotation(
  "Number of mutations" = anno_barplot(
    total_mut,
    gp = gpar(fill = "black"),     # couleur des barres
    border = FALSE,
    axis_param = list(side = "left")   # échelle à gauche de l’annotation
  ),
  annotation_name_side = "left",        # affiche le titre à gauche
  show_annotation_name = FALSE
)

###############################################################################
## 3.  HEATMAPS blocs 2 et 3  (identiques à avant)
###############################################################################


ht_driver <- Heatmap(
  mat_driver * 100, name = "VAF",
  col = col_fun,
  cluster_rows = FALSE, cluster_columns = FALSE,
  show_row_names = TRUE,
  show_column_names = TRUE,     # CHANGEMENT : afficher les noms patients
  column_names_side = "top",    # NOUVEAU : positionner les noms en haut
  column_names_gp = gpar(fontsize = 8),  # NOUVEAU : ajuster la taille de police
  row_names_side = "left",
  row_names_gp = gpar(fontsize = 9),
  column_title = "",
  height = unit(12, "mm"),
  top_annotation = top_bar
)


ht_add <- Heatmap(
  mat_add * 100, name = "VAF",
  col = col_fun,
  cluster_rows = FALSE, cluster_columns = FALSE,
  show_row_names = TRUE,
  show_column_names = FALSE,    # PAS de noms patients en bas
  row_names_side = "left",
  row_names_gp = gpar(fontsize = 9),
  column_title = "",
  right_annotation = row_anno,
  cell_fun = function(j, i, x, y, width, height, fill) {
    if (asterix_matrix[i, j]) {
      grid.text("*", x, y, gp = gpar(fontsize = 12, fontface = "bold", col = "black"))
    }
  }
)


###############################################################################
## 4.  DESSIN FINAL avec l’annotation barre en haut
###############################################################################
draw(
  ht_driver %v% ht_add,
  column_title = "",
  heatmap_legend_side = "right"
)

# Palette
nmp_colors <- c(
  "TE"     = "#66c2a5",
  "PreMF"  = "#fc8d62",
  "MFP"    = "#8da0cb",
  "MPN-U"  = "#e78ac3"
)

# Annotation en bas
nmp_bottom <- HeatmapAnnotation(
  NMP_FINAL = final_table$NMP_FINAL,
  col = list(NMP_FINAL = nmp_colors),
  annotation_name_side = "left",
  annotation_name_gp = gpar(fontsize = 9)
)

# On assemble : heatmaps + annotation
ht_full <- (ht_driver %v% ht_add) %v% nmp_bottom

# Dessin
draw(ht_full,
     column_title = "",
     heatmap_legend_side = "right")
