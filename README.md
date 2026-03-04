# Sepsis_Microbes_BAs_analysis
Code for "Gut microbe-produced sulfated bile acid improves intestinal barrier function and alleviates sepsis"

## 🔬 Abstract
Gut microbiota and bile acid (BA) have been reported to affect sepsis progression, but underlying mechanisms remain largely unknown. Here, we investigated gut microbiota-BA interplay in pediatric sepsis in a dual-cohort study. By integrating BA-targeted metabolome with gut metagenome data, we uncovered comprehensive BA and microbial profiles of pediatric sepsis patients. Deoxycholic acid 3-sulfate (DCA-3S) was found to be significantly associated with pediatric sepsis progression. In vitro and in vivo experiments identified Enterococcus raffinosus as primary producer of DCA-3S (contributing at least 80% of its total production), which challenged the conventional notion of hepato-centric BA sulfation pathways. Intervention experiments on mouse and intestinal organoid models revealed that DCA-3S administration effectively alleviated sepsis by improving intestinal barrier function and attenuating inflammatory response. Collectively, our findings highlight a previously unrecognized microbial contribution to BA sulfation and position DCA-3S as a promising diagnosis and therapy biomarker for pediatric sepsis.

## 📂 Scripts 
1. `01_BileAcid_Analysis.R`: Performs PCoA for beta-diversity, differential abundance testing, and correlation analysis between bile acid profiles and clinical indicators.

2. `02_Microbiome_Analysis.R`: Performs alpha/beta-diversity metrics, identification of microbial markers using MaAsLin2, LEfSe, Wilcox-test, and correlation analysis with clinical metadata.

3. `03_MachineLearning_RF.R`: Implements Random Forest modeling to classify Sepsis patients vs. Healthy Controls using microbiota and bile acid profiles, including model prediction and feature importance ranking.

4. `04_Mediation_Analysis.R`: Performs mediation analysis to explore the mechanistic links between the gut microbiota, bile acids, and clinical outcomes in sepsis.

## 🛠️ Environment
- R version: 4.3.2
- Main R packages: `vegan`, `ropls`, `ranger`, `mediation`, `dplyr`, `ggplot2`
