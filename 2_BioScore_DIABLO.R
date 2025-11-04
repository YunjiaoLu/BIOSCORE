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
db_diag <- db_clinique[, c("PATIENT", "NMP_FINAL")]
setkey(db_muta_vaf, PATIENT) # sort the table by variable PATIENT
setkey(db_diag, PATIENT)

Y <- as.factor(db_diag$NMP_FINAL)
X <- db_muta_vaf[, PATIENT:=NULL]

result.plsda.muta <- plsda(X,Y)
pdf(file = "graphs/plsda_muta_Indiv.pdf")
	plotIndiv(result.plsda.muta) # plot the samples
dev.off()

pdf(file = "graphs/plsda_muta_Var.pdf")
	plotVar(result.plsda.muta)
dev.off()

pdf(file = "graphs/plsda_muta_loadings.pdf")
	plotLoadings(result.plsda.muta, method = 'mean', contrib = 'max')
dev.off()
