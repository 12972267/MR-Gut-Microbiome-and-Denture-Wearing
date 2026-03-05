# MR-Gut-Microbiome-and-Denture-Wearing

if (!require("devtools")) { install.packages("devtools") } else {}
if (!require("data.table")) { install.packages("data.table") } else {}
if (!require("TwoSampleMR")) { devtools::install_github("MRCIEU/TwoSampleMR") } else {}
library(MRInstruments)
library(plyr)
library(dplyr)  


FileNames<-list.files(paste0(getwd()),pattern=".txt.gz")

#* ---Set working directory-------------------------------------
`%+%` <- function(x,y) paste0(x,y)
dir.create(getwd()%+%"/data")
path_data <- getwd()%+%"/data"
dir.create(getwd()%+%"/result")
path_res <- getwd()%+%"/result"

for(i in c(1:length(FileNames))){
  d1<- try(fread(paste0(getwd(),"/",FileNames[i]),sep = "\t"),silent = T)
  d2<-subset(d1,d1$P.weightedSumZ<1e-5)
  d3<-d2[,c(1,4,5,6,7,8,10,11)]
write.table(d3,paste0(path_data,"/",FileNames[i]),sep=",", col.names = T, row.names = F, quote = F)}

#* ---export IVs-------------------------------------
exp_dat <- list()
ex_pore <- c()

for(i in c(1:length(FileNames))){
   IV <- fread(paste0(path_data,"/",FileNames[i]))
   IV$PHENO <- FileNames[i]
   IV1<-format_data(IV,
                         type="exposure",
                         phenotype_col = "PHENO",
                         snp_col = "rsID",
                         beta_col = "beta",
                         se_col = "SE",
                         pval_col = "P.weightedSumZ",
                         samplesize_col = "N",
                         effect_allele_col = "eff.allele",
                         other_allele_col = "ref.allele")
   IV1 <- clump_data(IV1,clump_kb = 500,clump_r2 = 0.1)
   exp_dat[[i]] <- IV1
   ex_pore<-c(ex_pore,FileNames[i])
}

##Outcome data
dataname1="overall-1.tsv"
GWAS_1 <- fread(dataname1)
allSNP  <- do.call(rbind, exp_dat)
GWAS_2 <- subset(GWAS_1,GWAS_1$rsids %in% allSNP$SNP)
rm(GWAS_1)
GWAS_2$PHENO<-"outcome"

out_dat  <- extract_outcome_data(allSNP$SNP, 'ukb-b-12930')
out_dat <- list()
out_dat[[1]] <- out_data

#define the circle  ################
out_come<-c("outcome")
#####################

save.image("IV_SETUP.Rdata")
load("IV_SETUP.Rdata")



##########################
results <- list()
resdata <- list()
res_hete <- list()
res_plei <- list()
res_presso <- list()
for (i in c(1:length(ex_pore))){
  for (j in c(1:length(out_come))){
    dat <- harmonise_data(
      exposure_dat = exp_dat[[i]],
      outcome_dat = out_dat[[j]])
    
    res <- mr(dat)
    
    p1 <- mr_scatter_plot(res, dat)
    pdf(paste0(path_res,"/",ex_pore[i],"_to_",out_come[j],"_scatter.pdf"))
    print(p1[[1]])
    dev.off()
    res_single <- mr_singlesnp(dat)
    p2 <- mr_forest_plot(res_single)
    pdf(paste0(path_res,"/",ex_pore[i],"_to_",out_come[j],"_forest.pdf"))
    print(p2[[1]])
    dev.off()
    p3 <- mr_funnel_plot(res_single)
    pdf(paste0(path_res,"/",ex_pore[i],"_to_",out_come[j],"_funnel.pdf"))
    print(p3[[1]])
    dev.off()
    res_loo <- mr_leaveoneout(dat)
    pdf(paste0(path_res,"/",ex_pore[i],"_to_",out_come[j],"_leave_one_out.pdf"))
    print(mr_leaveoneout_plot(res_loo))
    dev.off()
    
    res$exposure=ex_pore[i]
    res$outcome=out_come[j]
    print(paste0("------", ex_pore[i], " & ",out_come[j],"------"))
    
    print(generate_odds_ratios(res))
    
    #primary results
    results[[length(out_come)*(i-1)+j]]    <- generate_odds_ratios(res)
    resdata[[length(out_come)*(i-1)+j]] <- dat
    
    #sensitive analysis
    res1<- mr_heterogeneity(dat)
    res1$exposure=ex_pore[i]
    res1$outcome=out_come[j]
    
    res2 <- mr_pleiotropy_test(dat)
    res2$exposure=ex_pore[i]
    res2$outcome=out_come[j]
    
    set.seed(123)
    dd <- run_mr_presso(dat)
    res3 <- data.frame(exposure=ex_pore[i],outcome=out_come[j],pval=dd[[1]][["MR-PRESSO results"]][["Global Test"]][["Pvalue"]])
    
    res_hete[[length(out_come)*(i-1)+j]] <- res1
    res_plei[[length(out_come)*(i-1)+j]] <- res2
    res_presso[[length(out_come)*(i-1)+j]] <- res3
    
    }
}


results_allIV  <- do.call(rbind, results)
resdata_allIV <- do.call(rbind, resdata)
res_hete_allIV <- do.call(rbind, res_hete)
res_plei_allIV <- do.call(rbind, res_plei)
res_presso_allIV <- do.call(rbind, res_presso)

#format(round(x, 2), nsmall = 2)
results_allIV$estimate <- paste0(format(round(results_allIV$or, 2), nsmall = 2), " (", 
                                 format(round(results_allIV$or_lci95, 2), nsmall = 2), "-",
                                 format(round(results_allIV$or_uci95, 2), nsmall = 2), ")")

row_x <- rownames (results_allIV[which(results_allIV$pval > 0.05), ])

results_allIV$pvalue          <- format(results_allIV$pval, scientific = TRUE, digits = 2)
results_allIV[row_x, ]$pvalue <- format(round(results_allIV[row_x, ]$pval, 2), nsmall = 2)


###################### output ###############
outname2="/results.csv"
write.table(results_allIV[,c(3:ncol(results_allIV))],path_res%+%outname2,sep = ",",row.names =FALSE,col.names =TRUE,quote =TRUE)

outname3="/resdata.csv"
write.table(resdata_allIV,path_res%+%outname3,sep = ",",row.names =FALSE,col.names =TRUE,quote =TRUE)

outname4="/res_hete.csv"
write.table(res_hete_allIV,path_res%+%outname4,sep = ",",row.names =FALSE,col.names =TRUE,quote =TRUE)

outname5="/res_plei.csv"
write.table(res_plei_allIV,path_res%+%outname5,sep = ",",row.names =FALSE,col.names =TRUE,quote =TRUE)

outname6="/res_presso.csv"
write.table(res_presso_allIV,path_res%+%outname6,sep = ",",row.names =FALSE,col.names =TRUE,quote =TRUE)



