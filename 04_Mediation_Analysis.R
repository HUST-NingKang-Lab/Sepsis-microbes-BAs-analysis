
########loading packages########
library(mediation)
library(openxlsx)
library(dplyr)



########loading data########
microbes <- read_excel("./data/microbes.xlsx", sheet = "Sheet1")
ba_data <- read_excel("data/BA_data.xlsx", sheet = "Sheet1")
metadata <- read_excel("data/metadata.xlsx", sheet = "Sheet1")



########Mediation analysis########
mediation_data <- cbind(ba_data[,selected_bas],microbes[,selected_species])
mediation_data <- cbind(metadata[,c("sex","age","BMI","group",clinical_index)],mediation_data)

#microbes associated with sepsis
i=1
for(sp in colnames(microbes)){
  fit.totaleffect=glm(reformulate(c(sp,"sex", "age","BMI"), response = "group"), family=binomial(), data=mediation_data)
  sp_sepsis_summary <- summary(fit.totaleffect)
  sp_sepsis_coeff_value <- as.data.frame(sp_sepsis_summary$coefficients)
  cor_species_sepsis_df[i,"species"] <- sp
  cor_species_sepsis_df[i,"Beta_coefficient_sp_sepsis"] <- sp_sepsis_coeff_value[sp,"Estimate"]
  cor_species_sepsis_df[i,"p_value_sp_sepsis"] <- sp_sepsis_coeff_value[sp,"Pr(>|z|)"]
  i=i+1
}
species_sig <- cor_species_sepsis_df[which(cor_species_sepsis_df$p_value_sp_sepsis<0.05),]

#run mediation analysis for each species and BA
i=1
for(rownum in 1:nrow(species_sig)){
  for(ba in selected_bas){
    sp <- species_sig[rownum,"species"]
    #microbes with BAs
    f <- lm(reformulate(c(sp,"sex", "age","BMI"), response = ba), data=mediation_data)
    f_summary <- summary(f)
    f_coeff_value <- as.data.frame(f_summary$coefficients)
    if(f_coeff_value[sp,"Pr(>|t|)"]<0.05){
      #microbe&BA with sepsis
      d <- glm(reformulate(c("sex", "age", "BMI", sp, ba), response = "group"), family=binomial(), data=mediation_data)
      d_summary <- summary(d)
      d_coeff_value <- as.data.frame(d_summary$coefficients)
      results = mediate(f, d, treat=sp, mediator=ba, boot=T,boot.ci.type = "perc",conf.level = 0.95,sims = 1000)
      i=i+1
    }
  }
}
