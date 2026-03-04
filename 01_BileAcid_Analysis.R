
########loading packages########
library(openxlsx)
library(vegan)
library(tidyverse)
library(ggplot2)
library(ggpubr)
library(dplyr)
library(ropls)



########loading data########
ba_data <- read_excel("data/BA_data.xlsx", sheet = "Sheet1")
metadata <- read_excel("data/metadata.xlsx", sheet = "Sheet1")



########PCoA analysis########
ba_distance <- vegdist(ba_data, method ="bray")
pcoa_ba <- cmdscale(ba_distance,eig=TRUE)

#(PERMANOVA/Adonis)
pcoa_ba_df <- as.data.frame(pcoa_ba$points[,1:2])
pcoa_ba_df$group <- metadata[rownames(pcoa_ba_df),"group"]
pcoa_ba_df$group <- factor(pcoa_ba_df$group, levels = c("control","sepsis"))
Adonis <- adonis2(ba_data~group,data=pcoa_ba_df, distance = "bray", permutations = 999)

#plot
ggplot(data=pcoa_ba_df,aes(x=V1,y=V2, color=group))+
  scale_color_manual(values=c("#156077","#f46f20"))+
  stat_ellipse(level=0.95)+
  geom_point(size=1.5)+labs(x=paste0("PCoA1 ","(",pcoa_ba_explain_value[1],"%",")"), 
                            y=paste0("PCoA2 ","(",pcoa_ba_explain_value[2],"%",")"))+
  annotate(geom = "text", x = Inf, y = Inf, label = text, color = "black", vjust = 2, hjust = 1.1)+
  theme_bw()+ theme(panel.background=element_blank(),panel.grid.minor=element_blank(),panel.grid.major=element_blank())

#PCoA1&PCoA2 boxplot
ggplot(pcoa_ba_df, aes(x=group, y=V2, color=group)) + 
  geom_boxplot() + scale_color_manual(values=c("#156077","#f46f20")) + 
  geom_jitter(aes(color=group),width=.2,size=0.7)+
  theme_bw() + mytheme + 
  stat_compare_means(comparisons = list(c("control","sepsis")),aes(label = "p.format"))



########PLS-DA########
ba_plsda <- opls(ba_data, metadata$group, orthoI = 0)
ba_plsda_VIP <- as.data.frame(ba_plsda@vipVn)
colnames(ba_plsda_VIP) <- "VIP"



########Volcano plot########
#Log fold change
foldChange<-function(inData,metadata,control_label,case_label){
  sampleIdsControl<-metadata[which(metadata$group==control_label),"sampleID"]
  sampleIdsCase<-metadata[which(metadata$group==case_label),"sampleID"]
  logfc_df <- data.frame(feature_id=colnames(inData),logFC=NA)
  rownames(logfc_df) <- logfc_df$feature
  for(i in colnames(inData)){
    mean_i_control <- mean(inData[sampleIdsControl,i])
    mean_i_case <- mean(inData[sampleIdsCase,i])
    logfc_df[i,"logFC"] <- log(mean_i_case/mean_i_control,base=2)
  }
  return(logfc_df)
}
ba_logFC <- foldChange(ba_data,metadata,"control","sepsis")


#wilcox_test
for(i in 1:ncol(ba_data)){
  wilcox_test_result <- wilcox.test(ba_data[which(metadata$group=="control"),i], ba_data[which(metadata$group=="sepsis"),i])
  ba_wilcox_df[i,"feature_id"] <- colnames(ba_data)[i]
  ba_wilcox_df[i,"p_value"] <- wilcox_test_result$p.value
}
ba_wilcox_df$p_adjust <- p.adjust(ba_wilcox_df$p_value,method = "BH")
ba_wilcox_df_sig <- ba_wilcox_df[which(ba_wilcox_df$p_adjust<0.05),]


#volcano plot
volcano_data <- merge(ba_wilcox_df,ba_logFC,by.x = c("feature_id"),by.y = c("feature_id"))
volcano_data$sig[volcano_data$p_adjust>0.05|(volcano_data$logFC>(-1)&volcano_data$logFC<1)] <- "NotSig"
volcano_data$sig[volcano_data$p_adjust<0.05&volcano_data$logFC>1] <- "Up"
volcano_data$sig[volcano_data$p_adjust<0.05&volcano_data$logFC<(-1)] <- "Down"
volcano_data$label=ifelse(volcano_data$sig != "NotSig", as.character(volcano_data$feature_name), '')

#plot
ggplot(volcano_data,aes(logFC,-1*log10(p_adjust))) +
  geom_point(aes(color = sig)) +
  labs(title="volcanoplot",x="log2(Fold change)", y="-log10(q-value)") + 
  scale_color_manual(values = c("#3C5488FF","grey","#DC0000FF")) +
  geom_hline(yintercept=-log10(0.05),linetype=2)+ 
  geom_vline(xintercept=c(-log2(2),log2(2)),linetype=2)+
  geom_text_repel(aes(x = logFC,y = -1*log10(p_adjust),label=label),                       
                  max.overlaps = 10000,
                  size=2.5,
                  box.padding=unit(0.5,'lines'),
                  point.padding=unit(0.1, 'lines'), 
                  segment.color='black',
                  show.legend=FALSE)+
  theme_bw()+ theme(panel.background=element_blank(),panel.grid.minor=element_blank(),panel.grid.major=element_blank())



########Associations between BAs and clinical index########
clinical_index <- c("PCT","FIB","hs_CRP","D_Dimer","Human_IL6","Human_IL10")
ba_markers <- ba_data[,selected_bas]

tmp <- cbind(ba_markers, metadata[,c("sex","age","BMI",clinical_index)])

i=1
for(feature in c(selected_bas)){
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

