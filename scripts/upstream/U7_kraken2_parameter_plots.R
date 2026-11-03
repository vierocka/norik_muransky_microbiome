# U7 — Plots of the Kraken2 parameter sweep (unclassified reads, taxon counts vs confidence and hit groups).
# In: summary_table.csv (U6)
library(ggplot2)
library(patchwork)
setwd(Sys.getenv("PROJECT_DIR", "."))
tab <- read.table("summary_table.csv", sep="\t", header = TRUE, row.names = NULL)
head(tab)

############# PER KRAKEN2 CONDITION ##################
aggregate(tab[,c(2:7)], by = list(tab$confidence, tab$MinimumHitGroups), FUN = mean)

meanTab <- aggregate(tab[,c(2:8)], by = list(tab$confidence, tab$MinimumHitGroups), FUN = mean)[,3:9]
sdTab <- aggregate(tab[,c(2:8)], by = list(tab$confidence, tab$MinimumHitGroups), FUN = sd)[,c(1,2,5:9)]

#### Confidence 0; MHG 2,5,10,50,100; unclassified reads
mergedData1 <- cbind(meanTab[which(meanTab$confidence == 0),], sdTab[which(sdTab$Group.1 == 0),])[,c(1:7,10:14)]
colnames(mergedData1) <- c("Conf","MHG","UnclassMean","PhylumMean","OrdersMeans","FamMeans","GenMeans","UnclassSd","PhylumSd","OrdersSd","FamSd","GenSd")

g1 <- ggplot(mergedData1, aes(x = MHG, y = UnclassMean)) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = UnclassMean - UnclassSd, ymax = UnclassMean + UnclassSd), width = 0.2) + ylim(c(0,100)) +
  labs(y = "Unclassified portion of reads (%, Mean ± SD)", x = "minimum hit groups (higher values, more conservatives)") + ggtitle("Kraken2: confidence 0") +
  theme_minimal()

#### MHG 2; Conf 0, 0.1, 0.2, 0.33, 0.5, 0.6, 0.75; unclassified reads
mergedData2 <- cbind(meanTab[which(meanTab$MinimumHitGroups == 2),], sdTab[which(sdTab$Group.2 == 2),])[,c(1:7,10:14)]
colnames(mergedData2) <- c("Conf","MHG","UnclassMean","PhylumMean","OrdersMeans","FamMeans","GenMeans","UnclassSd","PhylumSd","OrdersSd","FamSd","GenSd")

g2 <- ggplot(mergedData2, aes(x = Conf, y = UnclassMean)) +
  geom_point(size = 2) +
  geom_errorbar(aes(ymin = UnclassMean - UnclassSd, ymax = UnclassMean + UnclassSd), width = 0.05) + ylim(c(0,100)) +
  labs(y = "Unclassified portion of reads (%, Mean ± SD)", x = "minimum hit groups (higher values, more conservatives)") + ggtitle("Minimum hit groups 2") +
  theme_minimal()


#### MHG 2 and 5; Conf 0, 0.1, 0.2, 0.33; unclassified reads
mergedData3 <- cbind(meanTab[which(meanTab$MinimumHitGroups < 6),], sdTab[which(sdTab$Group.2 < 6),])[,c(1:7,10:14)]
colnames(mergedData3) <- c("Conf","MHG","UnclassMean","PhylumMean","OrdersMeans","FamMeans","GenMeans","UnclassSd","PhylumSd","OrdersSd","FamSd","GenSd")

g3 <- ggplot(mergedData3, aes(x = Conf, y = UnclassMean)) +
  geom_point(size = 2, aes(color=MHG)) +
  geom_errorbar(aes(ymin = UnclassMean - UnclassSd, ymax = UnclassMean + UnclassSd), width = 0.05) + ylim(c(0,100)) +
  labs(y = "Unclassified portion of reads (%, Mean ± SD)", x = "confidence") + ggtitle("Minimum hit groups 2 and 5") +
  theme_minimal()

#### MHG 2; Conf 0, 0.1, 0.2, 0.33, 0.5, 0.6, 0.75; P, O, F, G
mergedData4 <- cbind(meanTab[which(meanTab$MinimumHitGroups == 2),], sdTab[which(sdTab$Group.2 == 2),])[,c(1:7,10:14)]
colnames(mergedData4) <- c("Conf","MHG","UnclassMean","PhylumMeans","OrdersMeans","FamMeans","GenMeans","UnclassSd","PhylumSd","OrdersSd","FamSd","GenSd")

g4 <- ggplot(mergedData4, aes(x = Conf, y = PhylumMeans)) +
  geom_point(size = 2) +
  geom_errorbar(aes(ymin = PhylumMeans - PhylumSd, ymax = PhylumMeans + PhylumSd), width = 0.05)  +
  labs(y = "Counts (Mean ± SD)", x = "confidence (higher values, more conservative)") + ggtitle("Identified Phyla (mhg: 2)") +
  theme_minimal()

g5 <- ggplot(mergedData4, aes(x = Conf, y = OrdersMeans)) +
  geom_point(size = 2) +
  geom_errorbar(aes(ymin = OrdersMeans - OrdersSd, ymax = OrdersMeans + OrdersSd), width = 0.05)  +
  labs(y = "Counts (Mean ± SD)", x = "confidence (higher values, more conservative)") + ggtitle("Identified Orders (mhg: 2)") +
  theme_minimal()

g6 <- ggplot(mergedData4, aes(x = Conf, y = FamMeans)) +
  geom_point(size = 2) +
  geom_errorbar(aes(ymin = FamMeans - FamSd, ymax = FamMeans + FamSd), width = 0.05)  +
  labs(y = "Counts (Mean ± SD)", x = "confidence (higher values, more conservative)") + ggtitle("Identified Families (mhg: 2)") +
  theme_minimal()

g7 <- ggplot(mergedData4, aes(x = Conf, y = GenMeans)) +
  geom_point(size = 2) +
  geom_errorbar(aes(ymin = GenMeans - GenSd, ymax = GenMeans + GenSd), width = 0.05)  +
  labs(y = "Counts (Mean ± SD)", x = "confidence (higher values, more conservative)") + ggtitle("Identified Genera (mhg: 2)") +
  theme_minimal()

# Arrange in 2x1 grid
(g1 | g2)

# Arrange in 2x2 grid
(g4 | g5) / (g6 | g7)

########## PER SAMPLE TYP CONDITION ################
sampleTab <- read.table("summary_table_c02_mhg2_reads01_readsMore4.csv", sep="\t", header = TRUE)
head(sampleTab)
cutOff <- mean(sampleTab$AsBacteriaClass)-2*sd(sampleTab$AsBacteriaClass)
sampleTab[which(sampleTab$AsBacteriaClass < cutOff),]
box_colors <- ifelse(sampleTab$AsBacteriaClass < cutOff, "orange", "dimgrey")
boxplot(sampleTab$AsBacteriaClass, col = box_colors, main="% of reads classified as bacterial", pch=15)
abline(h=cutOff, col="orange", lty=2, lwd=1)
text(x=1.25, y=cutOff+1.25, "mean-2*sd", col="orange")
cutOff2 <- mean(sampleTab$AsBacteriaClass)-4*sd(sampleTab$AsBacteriaClass)
abline(h=cutOff2, col="firebrick", lty=2, lwd=1)
text(x=1.25, y=cutOff2+1.25, "mean-4*sd", col="firebrick")
text(x=1.1, y=16.53, "11-1_S10", col="dimgray")
text(x=1.1, y=6.47, "7-8_S81", col="dimgray")
# allSamples_ReadsClassifiedAsBacterial_kraken2

sampleTabRed <- sampleTab[-which(sampleTab$AsBacteriaClass < cutOff2),c(4:12)]

cor.test(sampleTabRed$Unclassified, log2(sampleTabRed$totalReadCounts), method = "pearson")
plot(sampleTabRed$Unclassified, log2(sampleTabRed$totalReadCounts), xlab="% of unclassified reads", ylab="log2-scaled library size")
text(x=61, y=17.5, "r=-0.49\np=4.43e-07")

meanAggregD1 <- aggregate(sampleTabRed, by = list(sampleTabRed$Body.site), FUN = mean)[,c(1:6,9:10)]
sdAggregD1 <- aggregate(sampleTabRed, by = list(sampleTabRed$Body.site), FUN = sd)[,c(1:6,9:10)]
 
gS1 <- ggplot(meanAggregD1, aes(x = Group.1, y = Phylum)) +
  geom_point(size = 2) +
  geom_errorbar(aes(ymin = Phylum - sdAggregD1$Phylum, ymax = Phylum + sdAggregD1$Phylum), width = 0.05)  +
  labs(y = "Raw counts (Mean ± SD)", x = "topology") + ggtitle("Identified Phyla") +
  theme_minimal() +  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))

gS2 <-ggplot(meanAggregD1, aes(x = Group.1, y = Orders)) +
  geom_point(size = 2) +
  geom_errorbar(aes(ymin = Orders - sdAggregD1$Orders, ymax = Orders + sdAggregD1$Orders), width = 0.05)  +
  labs(y = "Raw counts (Mean ± SD)", x = "topology") + ggtitle("Identified Orders") +
  theme_minimal() +  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))

gS3 <- ggplot(meanAggregD1, aes(x = Group.1, y = Families)) +
  geom_point(size = 2) +
  geom_errorbar(aes(ymin = Families - sdAggregD1$Families, ymax = Families + sdAggregD1$Families), width = 0.05)  +
  labs(y = "Raw counts (Mean ± SD)", x = "topology") + ggtitle("Identified Families") +
  theme_minimal() +  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))

gS4 <- ggplot(meanAggregD1, aes(x = Group.1, y = Genera)) +
  geom_point(size = 2) +
  geom_errorbar(aes(ymin = Genera - sdAggregD1$Genera, ymax = Genera + sdAggregD1$Genera), width = 0.05)  +
  labs(y = "Raw counts (Mean ± SD)", x = "topology") + ggtitle("Identified Genera") +
  theme_minimal() +  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))

(gS1 | gS2) / (gS3 | gS4)

