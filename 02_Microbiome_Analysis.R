
########loading packages########
library(openxlsx)
library(vegan)
library(tidyverse)
library(ggplot2)
library(ggpubr)
library(dplyr)
library(vegan)


########loading data########
microbes <- read_excel("./data/microbes.xlsx", sheet = "Sheet1")
metadata <- read_excel("data/metadata.xlsx", sheet = "Sheet1")
genusab <- read_excel("./data/genusab.xlsx", sheet = "Sheet1")


########α-diversity########
Shannon <- vegan::diversity(microbes, index = "shannon", MARGIN = 1, base = exp(1))
Simpson <- vegan::diversity(microbes, index = "simpson", MARGIN = 1, base =  exp(1))
Richness <- specnumber(microbes, MARGIN = 1)

index <- as.data.frame(cbind(Shannon, Simpson, Richness))
#Pielou
index$Pielou <- Shannon / log(Richness, exp(1))
index$group <- metadata[rownames(index),"group"]

ggplot(index,aes(x=group,y=Shannon,color=group))+
  stat_boxplot(geom = "errorbar", width=0.3)+
  geom_boxplot()+
  geom_jitter(aes(color=group),width=.3,size=1.5)+
  scale_color_manual(values=c("#156077","#f46f20"))+
  stat_compare_means(comparisons = list(c("control","sepsis")),
                     method = "wilcox.test",method.arg=list(alternative = "two.sided"),
                     aes(label = "p.format"))+
  theme_classic() + mytheme + xlab(NULL)



########β-diversity########
genusab_distance <- vegdist(genusab, method ="bray")
pcoa_genus <- cmdscale(genusab_distance,eig=TRUE)

#PERMANOVA/Adonis
pcoa_genus_df <- as.data.frame(pcoa_genus$points[,1:2])
pcoa_genus_df$group <- metadata[rownames(pcoa_genus_df),"group"]
pcoa_genus_df$group <- factor(pcoa_genus_df$group, levels = c("control","sepsis"))
Adonis <- adonis2(genusab~group,data=pcoa_genus_df, distance = "bray", permutations = 999)

#plot
ggplot(data=pcoa_genus_df, aes(x=V1,y=V2, color=group))+
  scale_color_manual(values=c("#156077","#f46f20"))+
  stat_ellipse(level=0.95)+
  geom_point(size=1.5)+labs(x=paste0("PCoA1 ","(",pcoa_genus_explain_value[1],"%",")"), 
                            y=paste0("PCoA2 ","(",pcoa_genus_explain_value[2],"%",")"))+
  annotate(geom = "text", x = Inf, y = Inf, label = text, color = "black", vjust = 2, hjust = 1.1)+
  theme_bw()+ theme(panel.background=element_blank(),panel.grid.minor=element_blank(),panel.grid.major=element_blank())

#PCoA1&PCoA2 boxplot
ggplot(pcoa_genus_df, aes(x=group, y=V1, color=group)) + 
  geom_boxplot() + scale_color_manual(values=c("#156077","#f46f20")) + 
  geom_jitter(aes(color=group),width=.2,size=0.7)+
  theme_bw() + mytheme + 
  stat_compare_means(comparisons = list(c("control","sepsis")),aes(label = "p.format"))



########MaAsLin########
microbe_maaslin2 = Maaslin2(
  input_data = microbes, 
  input_metadata = metadata, 
  min_prevalence = 0,
  normalization = "NONE",
  output = "./result/Microbes/MaAsLin2/species", 
  fixed_effects = c("group"),
  random_effects = c("sex","age","BMI"),
  reference = c("group,control"),
  max_pngs = 1000, plot_heatmap = TRUE,heatmap_first_n = 200)



########wilcox test########
for(i in 1:ncol(microbes)){
  wilcox_test_result <- wilcox.test(microbes[which(metadata$group=="control"),i], microbes[which(metadata$group=="sepsis"),i])
  microbes_wilcox_df[i,"feature"] <- colnames(microbes)[i]
  microbes_wilcox_df[i,"p_value"] <- wilcox_test_result$p.value
}
microbes_wilcox_df$p_adjust <- p.adjust(species_wilcox_df$p_value,method = "BH")



########LEfSe########
tax_table <- data.frame(species=colnames(microbes))
rownames(tax_table) <- colnames(microbes)
dataset <- microtable$new(sample_table = metadata[,c("sampleID","group")],
                          otu_table = as.data.frame(t(microbes)),
                          tax_table = tax_table)
lefse <- trans_diff$new(dataset = dataset, 
                        method = "lefse", 
                        group = "group", 
                        alpha = 1, 
                        lefse_subgroup = NULL,
                        taxa_level = "species")
lefse_result <- lefse$res_diff
lefse_result_sig <- lefse_result[which(lefse_result$P.adj<0.05&lefse_result$LDA>2),]

#plot
lefse_plot_data <- lefse_result_sig
lefse_plot_data$maaslin_sig <- ifelse(lefse_plot_data$Taxa%in%maaslin_sig_results$feature, paste0("* ",lefse_plot_data$Taxa),paste0(lefse_plot_data$Taxa))

ggplot(lefse_plot_data, aes(Taxa, LDA)) + geom_bar(stat = 'identity')+
  coord_flip()+scale_fill_manual(values = c("#156077","#f46f20"))+
  xlab((NULL))+ylab("LDA score")+
  theme_bw() + mytheme+
  theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(), axis.text.y = element_blank())



########Associations between Microbes and Clinical index########
clinical_index <- c("PCT","FIB","hs_CRP","D_Dimer","Human_IL6","Human_IL10")
microbe_markers <- microbes[,selected_species]

tmp <- cbind(microbe_markers, metadata[,c("sex","age","BMI",clinical_index)])

i=1
for(feature in c(selected_species)){
  for(ind in clinical_index){
    filter_sample <- rownames(metadata)[which(!is.na(metadata[,ind]))]
    x <- tmp[filter_sample,]
    corr_test_result <- pcor.test(x[,feature],as.numeric(x[,ind]), x[,c("age","sex","BMI")],method = "spearman")
    results[i,"feature_id"] <- feature
    results[i,"clinical_index"] <- ind
    results[i,"spearman_correlation_coefficient"] <- corr_test_result$estimate
    results[i,"p_value"] <- corr_test_result$p.value
    i=i+1
  }
}
results$p_value_FDR_corrected <- p.adjust(results$p_value,method = "fdr")

#plot
plot_data <- results
ggplot(plot_data, aes(clinical_index,feature_id))+
  geom_point(aes(size=abs(spearman_correlation_coefficient),color=spearman_correlation_coefficient),shape=16)+
  geom_text(data = plot_data,
            aes(label = ifelse(p_value_FDR_corrected < 0.05, "*", "")),
            size = 3, vjust = 0.4)+
  scale_color_gradient2(low = "#377EB8", mid = "white", high = "#E41A1C",midpoint = 0, limits = c(-0.5, 0.5)) +
  theme_minimal()+theme(axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1))











