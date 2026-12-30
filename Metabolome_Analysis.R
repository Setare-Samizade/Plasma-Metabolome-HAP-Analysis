#!/usr/bin/env Rscript

#===============================================================================
## DESCRIPTION -----------------------------------------------------------------
#===============================================================================
# Script used to analyse the plasma metabolome (LC-MS) of brain-injured patients
# under mechanical ventilation, with or without Hospital-Acquired Pneumonia (HAP)
#
# Describe the clinical data
# Compare raw, scaled and log transformed abundances
# Explore samples using PCA and check batch effect between cohorts
# Perform differential analysis using limma
# Visualise results using boxplots and heatmaps
#
# Based on a practical session designed by Mélanie Petrier and Thomas Laurent
# Data are not included in this repository



#===============================================================================
## SETUP -----------------------------------------------------------------------
#===============================================================================

rm(list=ls(all.names=TRUE))

#===============================================================================
## PROJECT INFO -----------------------------------------------------------------------
#===============================================================================

DATA_DIR   <- 'data'
PATH_FIG   <- 'Figures'
PATH_SAVE  <- 'Saves'
FIRST_METAB <- 16          # first metabolite column
METABOLITE <- 'C11H16O'    # metabolite shown in boxplots

#===============================================================================
## INSTALL -----------------------------------------------------------------------
#===============================================================================

# Install missing packages
if(!requireNamespace('BiocManager', quietly = TRUE)){
  install.packages('BiocManager')
}
for(p in c('ggplot2', 'car', 'mixOmics', 'limma', 'reshape2',
           'ComplexHeatmap', 'colorRamp2')){
  if(!requireNamespace(p, quietly = TRUE)) BiocManager::install(p)
}

# Load Packages
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(car))
suppressPackageStartupMessages(library(mixOmics))
suppressPackageStartupMessages(library(limma))
suppressPackageStartupMessages(library(reshape2))
suppressPackageStartupMessages(library(ComplexHeatmap))
suppressPackageStartupMessages(library(colorRamp2))

# Create required directories
dir.create(PATH_FIG, showWarnings = FALSE)
dir.create(PATH_SAVE, showWarnings = FALSE)

# Custom function : z-score of each column from n_start
z_score <- function(matrix, n_start){
  m <- matrix
  for(i in n_start:ncol(m)){
    m[,i] <- (m[,i] - mean(m[,i])) / sd(m[,i])
  }
  return(m)
}

# Open a png device in the figure directory
open_png <- function(name, width = 9, height = 9){
  png(file.path(PATH_FIG, paste0(name, '.png')),
      width = width, height = height, units = 'in', res = 100)
}



#===============================================================================
## READING FILES ---------------------------------------------------------------
#===============================================================================

ibis_raw    <- read.csv2(file.path(DATA_DIR, 'ibis_metabolome_raw.csv'))
ibis_scaled <- read.csv2(file.path(DATA_DIR, 'ibis_metabolome_scaled.csv'))
ibis_log    <- read.csv2(file.path(DATA_DIR, 'ibis_metabolome_log.csv'))
prevhap_log <- read.csv2(file.path(DATA_DIR, 'prevhap_metabolome_log.csv'))



#===============================================================================
## CLINICAL DATA DESCRIPTION ---------------------------------------------------
#===============================================================================

# Number of samples per timepoint
table(ibis_raw$timePoint)

# Keep one line per patient
clinical_ibis <- ibis_raw[, 1:(FIRST_METAB-1)]
clinical_ibis <- clinical_ibis[!duplicated(clinical_ibis$Patient.ID), ]

nrow(clinical_ibis)
table(clinical_ibis$Sex)
prop.table(table(clinical_ibis$Sex))
table(clinical_ibis$Has.HAP)
table(clinical_ibis$Sex, clinical_ibis$Has.HAP)
prop.table(table(clinical_ibis$Sex, clinical_ibis$Has.HAP), 1)

open_png('Barplot_HAP_Sex')
print(ggplot(clinical_ibis, aes(x = Sex, fill = Has.HAP)) +
        geom_bar(position = 'dodge'))
dev.off()



#===============================================================================
## ABUNDANCE DISTRIBUTION ------------------------------------------------------
#===============================================================================

datasets <- list(raw = ibis_raw, scaled = ibis_scaled, log = ibis_log)

for(n in names(datasets)){
  values <- unlist(datasets[[n]][, FIRST_METAB:ncol(datasets[[n]])])

  open_png(paste0('Histogram_', n))
  hist(values, main = paste('IBIS', n), xlab = 'Values', ylab = 'Count')
  dev.off()

  # Normality of one metabolite
  open_png(paste0('QQplot_', n))
  qqPlot(datasets[[n]]$C3H6O, id = FALSE, ylab = 'C3H6O')
  dev.off()
  print(shapiro.test(datasets[[n]]$C3H6O))

  # PCA
  pca_res <- pca(datasets[[n]][, FIRST_METAB:ncol(datasets[[n]])], ncomp = 10)
  open_png(paste0('PCA_', n))
  plotIndiv(pca_res, ind.names = FALSE, title = paste('IBIS', n))
  dev.off()
}

# Raw abundances without extreme values
unlisted <- unlist(ibis_raw[, FIRST_METAB:ncol(ibis_raw)])
open_png('Histogram_raw_zoom')
hist(unlisted[unlisted < 80000], main = 'IBIS raw', xlab = 'Values',
     ylab = 'Count')
dev.off()



#===============================================================================
## EXPLORATION -----------------------------------------------------------------
#===============================================================================

# Keep variables shared by both cohorts
common_var           <- intersect(colnames(ibis_log), colnames(prevhap_log))
# Number of common metabolites (clinical columns excluded)
length(common_var) - (FIRST_METAB-1)

ibis_log_filtered    <- ibis_log[, common_var]
prevhap_log_filtered <- prevhap_log[, common_var]

pca_ibis <- pca(ibis_log_filtered[, FIRST_METAB:ncol(ibis_log_filtered)],
                ncomp = 10)

open_png('PCA_screeplot')
plot(pca_ibis)
dev.off()

for(ell in c(FALSE, TRUE)){
  open_png(paste0('PCA_timepoint', ifelse(ell, '_ellipse', '')))
  plotIndiv(pca_ibis, ind.names = FALSE, title = 'IBIS - filtered',
            group = ibis_log_filtered$timePoint,
            col.per.group = c('firebrick3', 'steelblue3', 'darkgreen'),
            pch = c(1,1,1), legend = TRUE, legend.title = 'Timepoint',
            ellipse = ell)
  dev.off()
}

open_png('PCA_HAP')
plotIndiv(pca_ibis, ind.names = FALSE, group = ibis_log_filtered$Has.HAP,
          legend = TRUE, legend.title = 'HAP')
dev.off()

open_png('PCA_variables')
plotVar(pca_ibis, cutoff = 0.7)
dev.off()


## BATCH EFFECT  - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
Cohort      <- c(rep('IBIS', nrow(ibis_log_filtered)),
                 rep('PREV-HAP', nrow(prevhap_log_filtered)))
merged_data <- cbind(Cohort = Cohort,
                     rbind(ibis_log_filtered, prevhap_log_filtered))

# Metabolites start one column further because of the Cohort column
pca_merged <- pca(merged_data[, (FIRST_METAB+1):ncol(merged_data)], ncomp = 5)

open_png('PCA_cohorts')
plotIndiv(pca_merged, ind.names = FALSE, group = merged_data$Cohort,
          legend = TRUE)
dev.off()



#===============================================================================
## DIFFERENTIAL ANALYSIS -------------------------------------------------------
#===============================================================================

HAP                <- ibis_log_filtered$Has.HAP
age                <- ibis_log_filtered$Age
sex                <- ibis_log_filtered$Sex
timePoint          <- ibis_log_filtered$timePoint
length.mech.ventil <- ibis_log_filtered$Length.mech.ventil.
ICU.length.of.stay <- ibis_log_filtered$ICU.length.of.stay
glasgow            <- ibis_log_filtered$Glasgow
sofa               <- ibis_log_filtered$SOFA
sapsii             <- ibis_log_filtered$SAPSII
n.comorbidities    <- ibis_log_filtered$N.comorbidities

# limma expects metabolites in rows and samples in columns
mat <- t(ibis_log_filtered[, FIRST_METAB:ncol(ibis_log_filtered)])

design <- model.matrix(~ 0 + HAP + age + sex + length.mech.ventil +
                         ICU.length.of.stay + glasgow + sofa + sapsii +
                         n.comorbidities + timePoint)

fit         <- lmFit(mat, design)
cont.matrix <- makeContrasts(contrast = HAPYes - HAPNo, levels = design)
fit         <- contrasts.fit(fit, cont.matrix)
fit         <- eBayes(fit)
results     <- topTable(fit, coef = 'contrast', n = Inf)

# Number of significant metabolites (total, higher and lower in HAP)
sum(results$adj.P.Val < 0.05)
sum(results$adj.P.Val < 0.05 & results$logFC > 0)
sum(results$adj.P.Val < 0.05 & results$logFC < 0)

# = = = = = = = = = = = = = = = = = = = = = = = = = = = = = = = = = = = = = = =
write.table(results, file.path(PATH_SAVE, 'LimmaStats_HAP.txt'), quote = FALSE)
# = = = = = = = = = = = = = = = = = = = = = = = = = = = = = = = = = = = = = = =

open_png('Volcano_HAP')
volcanoplot(fit, coef = 1, style = 'p-value',
            highlight = sum(results$adj.P.Val < 0.05),
            names = rownames(mat), hl.col = 'blue',
            xlab = 'Log2 Fold Change', pch = 16, cex = 0.35)
dev.off()



#===============================================================================
## VISUALISATION ---------------------------------------------------------------
#===============================================================================

signif_metabolites <- rownames(results)[results$adj.P.Val < 0.05]
ibis_log_signif    <- ibis_log_filtered[, c(
  1:(FIRST_METAB-1),
  which(colnames(ibis_log_filtered) %in% signif_metabolites))]


## BOXPLOTS  - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
open_png('Boxplot_metabolite')
print(ggplot(ibis_log_filtered,
             aes(x = timePoint, y = .data[[METABOLITE]], fill = Has.HAP)) +
        geom_boxplot() +
        scale_fill_manual(values = c('steelblue2', 'red3')) +
        theme_bw() + theme(panel.border = element_blank()))
dev.off()

data_long <- melt(ibis_log_signif,
                  id.vars       = c('Patient.ID', 'timePoint', 'Has.HAP'),
                  measure.vars  = signif_metabolites,
                  variable.name = 'Metabolite',
                  value.name    = 'Abondance')

open_png('Boxplot_significant', width = 14, height = 12)
print(ggplot(data_long, aes(x = timePoint, y = Abondance, fill = Has.HAP)) +
        geom_boxplot() +
        scale_fill_manual(values = c('steelblue2', 'red3')) +
        facet_wrap(~Metabolite, scales = 'free') +
        theme_bw() + theme(panel.border = element_blank()))
dev.off()


## COHORT COMPARISON BEFORE AND AFTER Z-SCORE  - - - - - - - - - - - - - - - - -
open_png('Boxplot_cohorts_before')
print(ggplot(merged_data,
             aes(x = timePoint, y = .data[[METABOLITE]], fill = Cohort)) +
        geom_boxplot() +
        scale_fill_manual(values = c('gray85', 'gray35')) +
        theme_bw() + theme(panel.border = element_blank()))
dev.off()

# z-scores of significant metabolites in each cohort
z_score_ibis    <- z_score(ibis_log_signif, FIRST_METAB)
z_score_prevhap <- z_score(prevhap_log_filtered[, colnames(ibis_log_signif)],
                           FIRST_METAB)
z_score_merged  <- cbind(Cohort = Cohort,
                         rbind(z_score_ibis, z_score_prevhap))

open_png('Boxplot_cohorts_zscore')
print(ggplot(z_score_merged,
             aes(x = timePoint, y = .data[[METABOLITE]], fill = Cohort)) +
        geom_boxplot() +
        scale_fill_manual(values = c('gray85', 'gray35')) +
        theme_bw() + theme(panel.border = element_blank()))
dev.off()


## HEATMAPS (IBIS)  - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
mat <- t(as.matrix(ibis_log_signif[, FIRST_METAB:ncol(ibis_log_signif)]))

open_png('Heatmap_simple', width = 14, height = 10)
draw(Heatmap(mat, clustering_method_columns = 'ward.D2',
             clustering_method_rows = 'ward.D2', name = 'Abondance'))
dev.off()

# Heatmap with sample annotations
col <- list(
  Sex          = c('F' = 'darkseagreen1', 'M' = 'forestgreen'),
  Age          = colorRamp2(range(ibis_log_signif$Age), c('#FFE5D0', '#B5551D')),
  HAP          = c('No' = 'steelblue2', 'Yes' = 'red3'),
  ARDS         = c('No' = 'gray80', 'Yes' = 'gray25'),
  timePoint    = c('D0' = 'firebrick3', 'D4' = 'steelblue3', 'D7' = 'darkgreen'),
  In.ICU.death = c('No' = 'darksalmon', 'Yes' = 'darkred'))

ha <- HeatmapAnnotation(
  Sex          = ibis_log_signif$Sex,
  Age          = ibis_log_signif$Age,
  HAP          = ibis_log_signif$Has.HAP,
  ARDS         = ibis_log_signif$Has.ARDS,
  timePoint    = ibis_log_signif$timePoint,
  In.ICU.death = ibis_log_signif$Death,
  col          = col,
  gp           = gpar(col = 'grey'))

open_png('Heatmap_significant', width = 14, height = 10)
draw(Heatmap(mat, clustering_method_columns = 'ward.D2',
             clustering_method_rows = 'ward.D2',
             top_annotation = ha, name = 'Abondance'))
dev.off()


## HEATMAPS AT D0 AND D4 (z-scores)  - - - - - - - - - - - - - - - - - - - - - -
ibis_log_signif_d0 <- ibis_log_signif[ibis_log_signif$timePoint == 'D0', ]
ibis_log_signif_d4 <- ibis_log_signif[ibis_log_signif$timePoint == 'D4', ]

for(tp in c('D0', 'D4')){
  sub <- ibis_log_signif[ibis_log_signif$timePoint == tp, ]
  z   <- z_score(sub, FIRST_METAB)
  mat <- t(as.matrix(z[, FIRST_METAB:ncol(z)]))

  open_png(paste0('Heatmap_zscore_', tp), width = 14, height = 10)
  draw(Heatmap(mat, clustering_method_columns = 'ward.D2',
               clustering_method_rows = 'ward.D2', name = 'z-score',
               top_annotation = HeatmapAnnotation(
                 HAP = sub$Has.HAP, col = list(HAP = col$HAP))))
  dev.off()
}



#===============================================================================
## PATIENT CLUSTERS ------------------------------------------------------------
#===============================================================================

bonus            <- read.csv2(file.path(DATA_DIR, 'bonus_ibis_log_signif.csv'))
FIRST_METAB_BONUS <- 17     # one more clinical column (Cluster)

for(tp in c('D0', 'D4')){
  sub     <- bonus[bonus$timePoint == tp, ]
  pca_sub <- pca(sub[, FIRST_METAB_BONUS:ncol(sub)], ncomp = 2)

  open_png(paste0('PCA_cluster_', tp))
  plotIndiv(pca_sub, ind.names = FALSE, group = sub$Cluster,
            col.per.group = c('firebrick3', 'steelblue3', 'darkgreen'),
            legend = TRUE, legend.title = 'Cluster', title = tp)
  dev.off()
}

# Proportion of HAP and ARDS patients in each cluster
clinical_bonus <- bonus[!duplicated(bonus[, c('Patient.ID', 'Cluster')]), ]
prop.table(table(clinical_bonus$Cluster, clinical_bonus$Has.HAP), 1)
prop.table(table(clinical_bonus$Cluster, clinical_bonus$Has.ARDS), 1)
