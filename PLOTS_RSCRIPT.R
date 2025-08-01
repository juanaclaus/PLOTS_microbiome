##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##Script for Microbiome analysis of PLOTS
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


####load packages####
library(reshape2)
library(stringi)
library(plyr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(tidyverse)
library(openxlsx)
#library(phyloseq)
library(plotly)
library(RColorBrewer)
library(ggpubr)
library(rstatix)
library(patchwork)
library(gtools) 
library(gdata)
library(DT) # interactive tables in html and markdown
library(data.table) # alternative to data.frame
#BiocManager::install("ANCOMBC")
#BiocManager::install("microbiomeutilities")
#BiocManager::install("microbiome")
library(ANCOMBC) 
library(microbiome)
library(microbiomeutilities)
library(readr)
library(lattice)
library(vegan)  
library(tidyverse)
library(hrbrthemes)
library(viridisLite)
library(viridis)
library(knitr)
library(janitor)
library(ggpubr)
library(ggsci)
library(readxl)
library(writexl)

library(BiocManager)
library(Biostrings)
library(mia)
library(phyloseq)
library(miaViz) #BiocManager::install("miaViz")
library(scater)
library(ggbeeswarm)

library(knitr)
library(decontam)
library(kableExtra)
library(gridExtra)
library(gtsummary)

##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##MIA creates the TreeSummarized experiments
#generic and highly optimized container for complex data structures
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
####loading data####
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

#loading the metadata: 
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
samf <-read_excel("METADATA FILE INSERT")
#remove participant 1 for dropout later

#recoding randomization variable
#RAND_BLIND (1=eardrop, 2= oral ab)
samf<-samf%>%mutate(RAND_BLIND=ifelse(
  RAND_BLIND==1, "ear", "oral"  
))
samf%>%tabyl(RAND_BLIND)

#recoding subject #26 and #44 for sensitivity analysis
##they were randomized to eardrops but switched to oral within the first week
##for sensitivity analysis, we code them as oral
samf<-samf%>%mutate(intervention_sensitivity=RAND_BLIND)
samf%>%tabyl(intervention_sensitivity, subject_number)

samf<-samf%>%mutate(intervention_sensitivity=ifelse(
  subject_number==26, "oral", intervention_sensitivity
))
samf<-samf%>%mutate(intervention_sensitivity=ifelse(
  subject_number==44, "oral", intervention_sensitivity
))

rownames(samf)
samf<-samf %>% remove_rownames %>% column_to_rownames(var="sample_id")
samf<-samf[order(row.names(samf)), ]
#row names of sample data have to be the sample names (from sequencing)


##import the ASV table
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
counts<-read_excel("ASV TABLE FILE INSERT")
rownames(counts)
counts<-counts %>% remove_rownames %>% column_to_rownames(var="sequence")
#row name for count have to be ASV 

counts<-select(counts, rownames(samf))
all(rownames(samf) == colnames(counts)) #should be TRUE


##import taxonomy table
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
taxa<-read_excel("TAXONOMY FILE INSERT")
rownames(taxa)
taxa<-taxa %>% remove_rownames %>% column_to_rownames(var="sequence")

# rowdata rownames match assay rownames
all(rownames(taxa) == rownames(counts)) # should be TRUE

##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
####storing data in a TreeSummarizedExperiment####
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# Create a list that contains assays
counts <- as.matrix(counts)
assays <- SimpleList(counts = counts)

# Convert colData and rowData into DataFrame
samf <- DataFrame(samf)
class(samf)
taxa <- DataFrame(taxa)
class(taxa)

# Create TreeSE
tse_plots <- TreeSummarizedExperiment(assays = assays,
                                      colData = samf,
                                      rowData = taxa
)

#dim: 2135 175 
# Convert sequences into right format
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# this is not possible from tourmaline 
dna <- Biostrings::DNAStringSet( rownames(tse_plots) )

# Add sequences into referenceSeq slot
referenceSeq(tse_plots) <- dna
# Convert rownames into ASV_number format
rownames(tse_plots) <- paste0("ASV", seq( nrow(tse_plots) ))
tse_plots

dim(tse_plots)

##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
####agglomerating data by genus####
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
tse_plots_genus <- agglomerateByRank(tse_plots, rank = "genus", onRankOnly=TRUE)
nrow(tse_plots_genus)
dim(tse_plots_genus)
# 678 taxa and 175 samples

###relative abundance
#tse_plots_genus<-transformAssay(tse_plots_genus, method = "relabundance")


##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
####remove singlteons####
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
###now remove the singletons
tse_plots_genus_single<-tse_plots_genus

# Show the frequency of each value
rowData(tse_plots_genus_single)$genus %>% table()
colSums(assay(tse_plots_genus_single, "counts"))
getPrevalence(tse_plots_genus_single,
              detection = 0,
              sort = TRUE,
              as_relative = TRUE)

# Step 1: Extract abundance data
abundance_matrix <- assay(tse_plots_genus_single)

# Step 2: Identify features present in only one sample
singleton_features <- rownames(abundance_matrix)[rowSums(abundance_matrix > 0) == 1]
singleton_features<-base::as.data.frame(singleton_features)
#write.xlsx(singleton_features,"~/surfdrive/PhD/PLOTS/April 2024/data/microbiome data/R output/240612_PLOTS_genus_singleton.xlsx")

non_singletons <-rownames(abundance_matrix)[!(rowSums(abundance_matrix > 0) == 1)]

#Filter them out
tse_plots_genus_single <- tse_plots_genus_single[rowData(tse_plots_genus_single)$genus %in% non_singletons, ]
tse_plots_genus_filtered<-tse_plots_genus_single

#dim: 397 175 
tse_plots_genus_filtered<-tse_plots_genus_filtered[,!(tse_plots_genus_filtered$subject_number
                                                      %in% c(1))]
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
####Removing contaminants####
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##Remove contaminants ASV from the ASV table

sum(names(tse_plots_genus_filtered)=="f__Caulobacteraceae")
sum(names(tse_plots_genus_filtered)=="g__Mesorhizobium")
sum(names(tse_plots_genus_filtered)=="g__Acinetobacter")
sum(names(tse_plots_genus_filtered)=="g__Sphingomonas")
sum(names(tse_plots_genus_filtered)=="g__Bradyrhizobium") ##after sept 4th, we decided to remove

tse_plots_genus_filtered_cont <- tse_plots_genus_filtered[!(rowData(tse_plots_genus_filtered)$genus %in% "f__Caulobacteraceae"), ]
tse_plots_genus_filtered_cont <- tse_plots_genus_filtered_cont[!(rowData(tse_plots_genus_filtered_cont)$genus %in% "g__Mesorhizobium"), ]
tse_plots_genus_filtered_cont <- tse_plots_genus_filtered_cont[!(rowData(tse_plots_genus_filtered_cont)$genus %in% "g__Acinetobacter"), ]
tse_plots_genus_filtered_cont <- tse_plots_genus_filtered_cont[!(rowData(tse_plots_genus_filtered_cont)$genus %in% "g__Sphingomonas"), ]
tse_plots_genus_filtered_cont <- tse_plots_genus_filtered_cont[!(rowData(tse_plots_genus_filtered_cont)$genus %in% "g__Bradyrhizobium"), ]


tse_plots_genus_filtered<-tse_plots_genus_filtered_cont

tse_plots_genus_filtered<-transformAssay(tse_plots_genus_filtered, method = "relabundance")

##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
####top 10 abundance ####
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
tse_plots_genus_filtered_10<-tse_plots_genus_filtered

colData(tse_plots_genus_filtered_10)$sample_type_time<-factor(colData(tse_plots_genus_filtered_10)$sample_type_time, 
                                                              levels=c("NF_T0" , "NF_T2" , "OT1_T0" , "OT2_T0", "OT3_T0", "OT1_T2"))

tse_plots_genus_filtered_10_NF<-tse_plots_genus_filtered_10[, tse_plots_genus_filtered_10$sample_type_time
                                                            %in% c("NF_T0" , "NF_T2")]
top_taxa <- getTopFeatures(tse_plots_genus_filtered_10_NF,top = 10, assay.type = "relabundance")
rowData(tse_plots_genus_filtered_10_NF)[top_taxa, taxonomyRanks(tse_plots_genus_filtered_10_NF)]
genus_renamed <- lapply(rowData(tse_plots_genus_filtered_10_NF)$genus,
                        function(x){if (x %in% top_taxa) {x} else {"Other"}})
rowData(tse_plots_genus_filtered_10_NF)$genus <- as.character(genus_renamed)

tse_plots_genus_filtered_10_MEF<-tse_plots_genus_filtered_10[, tse_plots_genus_filtered_10$sample_type_time
                                                             %in% c("OT1_T0" , "OT1_T2")]
plot<-plotAbundance(
  tse_plots_genus_filtered_10_NF,
  rank = "genus",
  features = "sample_type_time",
  order_rank_by = "name",
  order_sample_by = "sample_type_time",
  decreasing = TRUE,
  use_relative = TRUE,
  layout = "bar"
)

plot[[1]] <- plot[[1]] + theme(axis.text.x = element_blank(),
                               axis.title.x = element_blank(),
                               axis.ticks.x = element_blank(),
                               legend.title = element_blank(),
                               axis.title.y =element_text(size=18),
                               legend.text = element_text(size=18),
                               title = element_text(size=18))


plot[[2]] <- plot[[2]] + theme(axis.text.x = element_blank(),
                               axis.ticks.x = element_blank(),
                               legend.title = element_blank(),
                               axis.title.y =element_blank(),
                               legend.text = element_text(size=18))

plot[[2]]<-plot[[2]] +scale_fill_lancet(labels=c("NF BL" , "NF W2"))
plot[[1]]<-plot[[1]] +
  scale_fill_manual(values=c("beige",
                             "#A6CEE3",  "#33A02C", "#B2DF8A",  "#1F78B4",
                             "#FB9A99", "brown4", "#FDBF6F", "#FF7F00", 
                             "#6A3D9A",  "#FFFF99"),
                    labels = c("Neisseriaceae","Alloiococcus", "Corynebacterium", "Dolosigranulum", 
                               "Haemophilus", 
                               "Moraxella","Neisseria", "Pseudomonas", "Staphylococcus", "Streptococcus", 
                               "Other")) +
  ggtitle("a) NP samples")

wrap_plots(plot, ncol = 1, heights = c(0.9,0.1))


tse_plots_genus_filtered_10_MEF<-tse_plots_genus_filtered_10[, tse_plots_genus_filtered_10$sample_type_time
                                                             %in% c("OT1_T0" , "OT1_T2")]

top_taxa <- getTopFeatures(tse_plots_genus_filtered_10_MEF,top = 10, assay.type = "relabundance")
rowData(tse_plots_genus_filtered_10_MEF)[top_taxa, taxonomyRanks(tse_plots_genus_filtered_10_MEF)]
genus_renamed <- lapply(rowData(tse_plots_genus_filtered_10_MEF)$genus,
                        function(x){if (x %in% top_taxa) {x} else {"Other"}})
rowData(tse_plots_genus_filtered_10_MEF)$genus <- as.character(genus_renamed)

plot<-plotAbundance(
  tse_plots_genus_filtered_10_MEF,
  rank = "genus",
  features = "sample_type_time",
  order_rank_by = "name",
  order_sample_by = "sample_type_time",
  decreasing = TRUE,
  use_relative = TRUE,
  layout = "bar"
)

plot[[1]] <- plot[[1]] + theme(axis.text.x = element_blank(),
                               axis.title.x = element_blank(),
                               axis.ticks.x = element_blank(),
                               legend.title = element_blank(),
                               axis.title.y =element_text(size=18),
                               legend.text = element_text(size=18),
                               title = element_text(size=18))


plot[[2]] <- plot[[2]] + theme(axis.text.x = element_blank(),
                               axis.ticks.x = element_blank(),
                               legend.title = element_blank(),
                               axis.title.y =element_blank(),
                               legend.text = element_text(size=18))

plot[[2]]<-plot[[2]] +scale_fill_lancet(labels=c("MEF BL" , "MEF W2"))
plot[[1]]<-plot[[1]] +
  scale_fill_manual(values=c( "#A6CEE3","#33A02C", "turquoise", "magenta",  "#1F78B4", 
                              "#FB9A99", "#E31A1C",  "#FF7F00", 
                              "#6A3D9A", "#CAB2D6","#FFFF99"
  ),
  labels = c("Alloiococcus", "Corynebacterium", "Escherichia-Shigella", 
             "Finegoldia", "Haemophilus",
             "Moraxella", "Prevotella", "Staphylococcus", "Streptococcus",
             "Turicella",
             "Other")) +
  ggtitle("b) MEF samples")

wrap_plots(plot, ncol = 1, heights = c(0.9,0.1))

##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
####top 20 abundance ####
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
tse_plots_genus_filtered_20<-tse_plots_genus_filtered
top_taxa <- getTopFeatures(tse_plots_genus_filtered_20,top = 20, assay.type = "relabundance")
rowData(tse_plots_genus_filtered_20)[top_taxa, taxonomyRanks(tse_plots_genus_filtered_20)]
genus_renamed <- lapply(rowData(tse_plots_genus_filtered_20)$genus,
                        function(x){if (x %in% top_taxa) {x} else {"Other"}})
rowData(tse_plots_genus_filtered_20)$genus <- as.character(genus_renamed)


colData(tse_plots_genus_filtered_20)$sample_type_time<-factor(colData(tse_plots_genus_filtered_20)$sample_type_time, 
                                                              levels=c("NF_T0" , "NF_T2" , "OT1_T0" , "OT2_T0", "OT3_T0", "OT1_T2"))

tse_plots_genus_filtered_20<-tse_plots_genus_filtered_20[, tse_plots_genus_filtered_20$sample_type_time
                                                         %in% c("NF_T0" , "NF_T2" , "OT1_T0" , "OT2_T0")]

plot<-plotAbundance(
  tse_plots_genus_filtered_20,
  rank = "genus",
  features = "sample_type_time",
  order_rank_by = "abund",
  order_sample_by = "sample_type_time",
  decreasing = TRUE,
  use_relative = TRUE,
  layout = "bar"
)

plot[[1]] <- plot[[1]] + theme(axis.text.x = element_blank(),
                               axis.title.x = element_blank(),
                               axis.ticks.x = element_blank(),
                               legend.title = element_blank(),
                               axis.title.y =element_text(size=18),
                               legend.text = element_text(size=18))


plot[[2]] <- plot[[2]] + theme(axis.text.x = element_blank(),
                               axis.ticks.x = element_blank(),
                               legend.title = element_blank(),
                               axis.title.y =element_blank(),
                               legend.text = element_text(size=18))

plot[[2]]<-plot[[2]] +scale_fill_lancet(labels=c("NF T0" , "NF T2" , "OT1 T0" , "OT2 T0"))
plot[[1]]<-plot[[1]] +scale_fill_manual(values=c(
  "dodgerblue2", "#E31A1C", # red
  "green4",
  "#6A3D9A", # purple
  "#FF7F00", # orange
  "black", "gold1",
  "skyblue2", "#FB9A99", # lt pink
  "palegreen2",
  "#CAB2D6", # lt purple
  "#FDBF6F", # lt orange
  "gray70", "khaki2",
  "maroon", "orchid1", "deeppink1", "blue1", "steelblue4",
  "darkturquoise", "green1", "yellow4", "yellow3",
  "darkorange4", "brown"
))

wrap_plots(plot, ncol = 1, heights = c(0.9,0.1))

##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
####top 10 abundance mean ####
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
#from the tse created in other script
phy_plots_mean<-makePhyloseqFromTreeSE(tse_plots_genus_filtered)

physeq_gen <- phy_plots_mean
physeq_gen <- phyloseq::tax_glom(physeq_gen, "genus", NArm = FALSE)
physeq_gen1 <- microbiome::aggregate_taxa(physeq_gen, "genus")

# alternative script Jeroen
physeq_gen2 <- microbiomeutilities::aggregate_top_taxa2(physeq_gen, "genus", top = 10) #reduce to Species # Je kunt ook een top-20 nemen ## niet via microbiome::agregate, maar via microbiomeutilities::aggregate, en niet aggregate, maar aggregate2
tax_table(physeq_gen2)
physeq_gen_RA <- microbiome::transform(physeq_gen2, "compositional") #compositional
taxa_sums(physeq_gen_RA)

plot_composition(physeq_gen_RA,
                 average_by = "sample_type_time") +
  scale_fill_brewer("Genera", palette = "Paired") 

#without OT2 and OT3
physeq_gen_main<-subset_samples(physeq_gen, !sample_type_time=="OT2_T0")
physeq_gen_main<-subset_samples(physeq_gen_main, !sample_type_time=="OT3_T0")

physeq_gen2 <- microbiomeutilities::aggregate_top_taxa2(physeq_gen_main, "genus", top = 10) #reduce to Species # Je kunt ook een top-20 nemen ## niet via microbiome::agregate, maar via microbiomeutilities::aggregate, en niet aggregate, maar aggregate2
tax_table(physeq_gen2)
physeq_gen_RA_main <- microbiome::transform(physeq_gen2, "compositional") #compositional
taxa_sums(physeq_gen_RA)


tabyl(sample_data(physeq_gen_RA_main)$sample_type_time)

plot_composition(physeq_gen_RA_main,
                 average_by = "sample_type_time") +
  scale_fill_brewer("Genera", palette = "Paired") +
  scale_x_discrete(labels=c( "NF T0 \n n=54" , "NF T2\n n=49" ,
                             "OT1 T0\n n=56" , "OT1 T2\n n=5"))+
  theme_classic() +
  ylab("RA")+
  theme(axis.text.x = element_text(size = 15),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 18),
        title = element_text(size = 18),
        legend.text = element_text(size=18),
        axis.text.y =element_text(size = 12) )


tabyl(sample_data(physeq_gen_RA_main)$sample_intervention)

plot_composition(physeq_gen_RA_main,
                 average_by = "sample_intervention") +
  scale_fill_brewer("Genera", palette = "Paired") +
  scale_x_discrete(labels=c( "NF T0 \n all\n n=54" , "NF T2 \n ear\n n=22" , "NF T2 \n oral\n n=27" ,
                             "OT1 T0 \n all\n n=56" , "OT1 T2 \n ear\n n=1", "OT1 T2 \n oral\n n=4"))+
  theme_classic() +
  ylab("RA")+
  theme(axis.text.x = element_text(size = 15),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 18),
        title = element_text(size = 18),
        legend.text = element_text(size=18),
        axis.text.y =element_text(size = 12) )

tabyl(sample_data(physeq_gen_RA_main)$sample_virus)

plot_composition(physeq_gen_RA_main,
                 average_by = "sample_virus") +
  scale_fill_brewer("Genera", palette = "Paired") +
  scale_x_discrete(labels=c( "NF T0 \n no virus\n n=20" , "NF T0 \n virus\n n=34" , 
                             "NF T2 \n no virus\n n=16" , "NF T2 \n virus\n n=33" ,
                             "OT1 T0 \n no virus\n n=35" , "OT1 T0 \n virus\n n=21",
                             "OT1 T2 \n no virus\n n=4", "OT1 T2 \n virus\n n=1"))+
  theme_classic() +
  ylab("RA")+
  theme(axis.text.x = element_text(size = 15),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 18),
        title = element_text(size = 18),
        legend.text = element_text(size=18),
        axis.text.y =element_text(size = 12) )


#####MEF 5 cases#####
tabyl(sample_data(physeq_gen_RA_main)$special5)

plot_composition(physeq_gen_RA_main,
                 average_by = "special5") +
  scale_fill_brewer("Genera", palette = "Paired") +
  scale_x_discrete(labels=c( "NF T0 \n n=49" , "Special case \n NF T0 \n n=5", "NF T2\n n=45" ,
                             "Special case \n NF T2 \n n=4","MEF T0\n n=51" , 
                             "Special case \n MEF T0 \n n=5","MEF T2\n n=5"))+
  theme_classic() +
  ylab("RA")+
  theme(axis.text.x = element_text(size = 15),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 18),
        title = element_text(size = 18),
        legend.text = element_text(size=18),
        axis.text.y =element_text(size = 12) )


#####baseline NF and MEF#####
phy_plots_mean<-makePhyloseqFromTreeSE(tse_plots_genus_filtered)

#without OT2 and OT3
physeq_gen_baseline<-subset_samples(phy_plots_mean, !sample_type_time=="OT2_T0")
physeq_gen_baseline<-subset_samples(physeq_gen_baseline, !sample_type_time=="OT3_T0")
physeq_gen_baseline<-subset_samples(physeq_gen_baseline, !sample_type_time=="NF_T2")
physeq_gen_baseline<-subset_samples(physeq_gen_baseline, !sample_type_time=="OT1_T2")

# alternative script Jeroen
physeq_gen2 <- microbiomeutilities::aggregate_top_taxa2(physeq_gen_baseline, "genus", top = 10) #reduce to Species # Je kunt ook een top-20 nemen ## niet via microbiome::agregate, maar via microbiomeutilities::aggregate, en niet aggregate, maar aggregate2
tax_table(physeq_gen2)
physeq_gen_RA_baseline <- microbiome::transform(physeq_gen2, "compositional") #compositional
taxa_sums(physeq_gen_RA_baseline)

plot_composition(physeq_gen_RA_baseline,
                 average_by = "sample_type_time",
                 plot.type = "barplot") +
  scale_fill_brewer("Genera", palette = "Paired") +
  scale_x_discrete(labels=c( "NF \n n=54" , "MEF \n n=56"))+
  ggtitle("Mean RA at baseline by MB niche")+
  theme_classic() +
  ylab("RA")+
  theme(axis.text.x = element_text(size = 15),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 18),
        title = element_text(size = 18),
        legend.text = element_text(size=18),
        axis.text.y =element_text(size = 12) )+
  geom_bar(stat = "identity", color = "black")


#####seperating NF and MEF#####
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
########NF T0 T2#######
physeq_gen_NF<-subset_samples(physeq_gen_main, !sample_type_time=="OT1_T0")
physeq_gen_NF<-subset_samples(physeq_gen_NF, !sample_type_time=="OT1_T2")

physeq_gen2 <- microbiomeutilities::aggregate_top_taxa2(physeq_gen_NF, "genus", top = 10) #reduce to Species # Je kunt ook een top-20 nemen ## niet via microbiome::agregate, maar via microbiomeutilities::aggregate, en niet aggregate, maar aggregate2
tax_table(physeq_gen2)
physeq_gen_RA_NF <- microbiome::transform(physeq_gen2, "compositional") #compositional
taxa_sums(physeq_gen_RA_NF)


tabyl(sample_data(physeq_gen_RA_NF)$sample_type_time)

plot_composition(physeq_gen_RA_NF,
                 average_by = "sample_type_time") +
  scale_fill_manual(values=c("#B15928",
                             "#A6CEE3", "#1F78B4", "#B2DF8A", "#33A02C", 
                             "#FB9A99", "#E31A1C", "#FDBF6F", "#FF7F00", 
                             "#CAB2D6",  "#FFFF99")) +
  scale_x_discrete(labels=c( "T0 \n n=54" , "T2\n n=49"))+
  theme_classic() +
  ggtitle("Mean RA NF T0 and T2")+
  ylab("RA")+
  labs(fill="Genera")+
  theme(axis.text.x = element_text(size = 15),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 18),
        title = element_text(size = 18),
        legend.text = element_text(size=18),
        axis.text.y =element_text(size = 12) )+
  geom_bar(stat = "identity", color = "black")


plot_composition(physeq_gen_RA_NF,
                 average_by = "sample_intervention") +
  scale_fill_manual(values=c("#B15928",
                             "#A6CEE3", "#1F78B4", "#B2DF8A", "#33A02C", 
                             "#FB9A99", "#E31A1C", "#FDBF6F", "#FF7F00", 
                             "#CAB2D6",  "#FFFF99")) +
  scale_x_discrete(labels=c( "T0 \n n=54" , "T2 ear \n n=22",
                             "T2 oral \n n=27"))+
  theme_classic() +
  ylab("RA")+
  labs(fill="Genera")+
  ggtitle("Mean RA NF T0 and T2")+
  theme(axis.text.x = element_text(size = 15),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 18),
        title = element_text(size = 18),
        legend.text = element_text(size=18),
        axis.text.y =element_text(size = 12) )+
  geom_bar(stat = "identity", color = "black")


########Sensitivity: NF T0 T2 antibiotic groups fixed #######
tabyl(sample_data(physeq_gen_NF)$subject_number)
#remove subject 1 that dropped out after day 1
physeq_gen_NF_sensitivity<-subset_samples(physeq_gen_NF, !subject_number==1)
tabyl(sample_data(physeq_gen_NF_sensitivity)$subject_number)

#two subjects, (#26 and #44) were randomized to eardrops but switched to oral within the 1st week
#code them as oral
tabyl(sample_data(physeq_gen_NF_sensitivity)$sample_intervention_sensitivity)

physeq_gen2 <- microbiomeutilities::aggregate_top_taxa2(physeq_gen_NF_sensitivity, "genus", top = 10) #reduce to Species # Je kunt ook een top-20 nemen ## niet via microbiome::agregate, maar via microbiomeutilities::aggregate, en niet aggregate, maar aggregate2
tax_table(physeq_gen2)
physeq_gen_RA_NF_sen <- microbiome::transform(physeq_gen2, "compositional") #compositional
taxa_sums(physeq_gen_RA_NF_sen)


tabyl(sample_data(physeq_gen_RA_NF_sen)$sample_type_time)

plot_composition(physeq_gen_RA_NF_sen,
                 average_by = "sample_type_time") +
  scale_fill_manual(values=c("#B15928",
                             "#A6CEE3", "#1F78B4", "#B2DF8A", "#33A02C", 
                             "#FB9A99", "#E31A1C", "#FDBF6F", "#FF7F00", 
                             "#CAB2D6",  "#FFFF99")) +
  scale_x_discrete(labels=c( "T0 \n n=53" , "T2\n n=49"))+
  theme_classic() +
  ggtitle("Mean RA NF T0 and T2: sensitivity analysis")+
  ylab("RA")+
  labs(fill="Genera")+
  theme(axis.text.x = element_text(size = 15),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 18),
        title = element_text(size = 18),
        legend.text = element_text(size=18),
        axis.text.y =element_text(size = 12) )+
  geom_bar(stat = "identity", color = "black")


tabyl(sample_data(physeq_gen_RA_NF_sen)$sample_intervention_sensitivity)
plot_composition(physeq_gen_RA_NF_sen,
                 average_by = "sample_intervention") +
  scale_fill_manual(values=c("#B15928",
                             "#A6CEE3", "#1F78B4", "#B2DF8A", "#33A02C", 
                             "#FB9A99", "#E31A1C", "#FDBF6F", "#FF7F00", 
                             "#CAB2D6",  "#FFFF99")) +
  scale_x_discrete(labels=c( "T0 \n n=53" , "T2 ear \n n=21",
                             "T2 oral \n n=28"))+
  theme_classic() +
  ylab("RA")+
  labs(fill="Genera")+
  ggtitle("Mean RA NF T0 and T2: sensitivity analysis")+
  theme(axis.text.x = element_text(size = 15),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 18),
        title = element_text(size = 18),
        legend.text = element_text(size=18),
        axis.text.y =element_text(size = 12) )+
  geom_bar(stat = "identity", color = "black")



##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
########NF T0 only#######
physeq_gen_NF_TO<-subset_samples(physeq_gen_NF, !sample_type_time=="NF_T2")


physeq_gen2 <- microbiomeutilities::aggregate_top_taxa2(physeq_gen_NF_TO, "genus", top = 10) #reduce to Species # Je kunt ook een top-20 nemen ## niet via microbiome::agregate, maar via microbiomeutilities::aggregate, en niet aggregate, maar aggregate2
tax_table(physeq_gen2)
physeq_gen_RA_NF_T0 <- microbiome::transform(physeq_gen2, "compositional") #compositional
taxa_sums(physeq_gen_RA_NF_T0)


tabyl(sample_data(physeq_gen_RA_NF_T0)$sample_virus)

plot_composition(physeq_gen_RA_NF_T0,
                 average_by = "sample_virus") +
  scale_fill_manual(values=c("#B15928",
                             "#A6CEE3", "#1F78B4", "#B2DF8A", "#33A02C", 
                             "#FB9A99", "#E31A1C", "#FDBF6F", "#FF7F00", 
                             "#CAB2D6",  "#FFFF99"
  )) +
  scale_x_discrete(labels=c( "No virus \n n=20" , " Virus\n n=34"))+
  ggtitle("Mean RA for baseline NF")+
  theme_classic() +
  ylab("RA")+
  labs(fill="Genera")+
  theme(axis.text.x = element_text(size = 15),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 18),
        title = element_text(size = 18),
        legend.text = element_text(size=18),
        axis.text.y =element_text(size = 12) )+
  geom_bar(stat = "identity", color = "black")


tabyl(sample_data(physeq_gen_RA_NF_T0)$pre_post_covid)
sample_data(physeq_gen_RA_NF_T0)$pre_post_covid<-factor(sample_data(physeq_gen_RA_NF_T0)$pre_post_covid, 
                                                        levels =c("pre", "post") )

plot_composition(physeq_gen_RA_NF_T0,
                 average_by = "pre_post_covid") +
  scale_fill_manual(values=c("#B15928",
                             "#A6CEE3", "#1F78B4", "#B2DF8A", "#33A02C", 
                             "#FB9A99", "#E31A1C", "#FDBF6F", "#FF7F00", 
                             "#CAB2D6",  "#FFFF99"
  )) +
  scale_x_discrete(
    labels=c( "Pre-pandemic \n n=34" , " Post-pandemic\n n=20"))+
  ggtitle("Mean RA for baseline NF")+
  theme_classic() +
  ylab("RA")+
  labs(fill="Genera")+
  theme(axis.text.x = element_text(size = 15),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 18),
        title = element_text(size = 18),
        legend.text = element_text(size=18),
        axis.text.y =element_text(size = 12) )+
  geom_bar(stat = "identity", color = "black")

plot_composition(physeq_gen_RA_NF_T0,
                 average_by = "sample_type") +
  scale_fill_manual(values=c("#B15928",
                             "#A6CEE3", "#1F78B4", "#B2DF8A", "#33A02C", 
                             "#FB9A99", "#E31A1C", "#FDBF6F", "#FF7F00", 
                             "#CAB2D6",  "#FFFF99"
  )) +
  scale_x_discrete(labels=c( "NF \n n=54"))+
  ggtitle("Mean RA for baseline NF")+
  theme_classic() +
  ylab("RA")+
  labs(fill="Genera")+
  theme(axis.text.x = element_text(size = 15),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 18),
        title = element_text(size = 18),
        legend.text = element_text(size=18),
        axis.text.y =element_text(size = 12) )+
  geom_bar(stat = "identity", color = "black")


#####MEF####
physeq_gen_MEF<-subset_samples(physeq_gen_main, !sample_type_time=="NF_T0")
physeq_gen_MEF<-subset_samples(physeq_gen_MEF, !sample_type_time=="NF_T2")

physeq_gen2 <- microbiomeutilities::aggregate_top_taxa2(physeq_gen_MEF, "genus", top = 10) #reduce to Species # Je kunt ook een top-20 nemen ## niet via microbiome::agregate, maar via microbiomeutilities::aggregate, en niet aggregate, maar aggregate2
tax_table(physeq_gen2)
physeq_gen_RA_MEF <- microbiome::transform(physeq_gen2, "compositional") #compositional
taxa_sums(physeq_gen_RA_MEF)


tabyl(sample_data(physeq_gen_RA_MEF)$sample_type_time)

plot_composition(physeq_gen_RA_MEF,
                 average_by = "sample_type_time") +
  scale_fill_manual(values=c(
    "#A6CEE3", "#1F78B4", "turquoise", "magenta", "#33A02C", 
    "#FB9A99", "#E31A1C",  "#FF7F00", 
    "#CAB2D6", "#6A3D9A", "#FFFF99"
  )) +
  scale_x_discrete(labels=c( "OT1 T0\n n=56" , "OT1 T2\n n=5"))+
  theme_classic() +
  ylab("RA")+
  labs(fill="Genera")+
  ggtitle("Mean RA MEF T0 and T2")+
  theme(axis.text.x = element_text(size = 15),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 18),
        title = element_text(size = 18),
        legend.text = element_text(size=18),
        axis.text.y =element_text(size = 12) )+
  geom_bar(stat = "identity", color = "black")


tabyl(sample_data(physeq_gen_RA_MEF)$sample_intervention)

plot_composition(physeq_gen_RA_MEF,
                 average_by = "sample_intervention") +
  scale_fill_brewer("Genera", palette = "Set3") +
  scale_x_discrete(labels=c( "OT1 T0\n n=56" , "OT1 T2\n ear\n n=1",
                             "OT1 T2\n oral\n n=4"))+
  theme_classic() +
  ylab("RA")+
  theme(axis.text.x = element_text(size = 15),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 18),
        title = element_text(size = 18),
        legend.text = element_text(size=18),
        axis.text.y =element_text(size = 12) )


plot_composition(physeq_gen_RA_MEF,
                 average_by = "sample_virus") +
  scale_fill_brewer("Genera", palette = "Set3") +
  scale_x_discrete(labels=c( "OT1 T0 \n no virus\n n=35" , "OT1 T0 \n virus\n n=21",
                             "OT1 T2 \n no virus\n n=4", "OT1 T2 \n virus\n n=1"))+
  theme_classic() +
  ylab("RA")+
  theme(axis.text.x = element_text(size = 15),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 18),
        title = element_text(size = 18),
        legend.text = element_text(size=18),
        axis.text.y =element_text(size = 12) )

#####MEF T0 only#####
physeq_gen_MEF_baseline<-subset_samples(physeq_gen_MEF, !sample_type_time=="OT1_T2")
tabyl(sample_data(physeq_gen_MEF_baseline)$sample_virus)


physeq_gen2 <- microbiomeutilities::aggregate_top_taxa2(physeq_gen_MEF_baseline, "genus", top = 10) #reduce to Species # Je kunt ook een top-20 nemen ## niet via microbiome::agregate, maar via microbiomeutilities::aggregate, en niet aggregate, maar aggregate2
tax_table(physeq_gen2)
physeq_gen_RA_MEF_TO <- microbiome::transform(physeq_gen2, "compositional") #compositional
taxa_sums(physeq_gen_RA_MEF_TO)

plot_composition(physeq_gen_RA_MEF_TO,
                 average_by = "sample_virus") +
  scale_fill_manual(values=c(
    "#A6CEE3", "#1F78B4", "turquoise", "magenta", "#33A02C", 
    "#FB9A99", "#E31A1C",  "#FF7F00", 
    "#CAB2D6", "#6A3D9A", "#FFFF99"
  )) +
  scale_x_discrete(labels=c( "No virus \n n=35" , " Virus\n n=21"))+
  ggtitle("Mean RA for baseline MEF")+
  theme_classic() +
  ylab("RA")+
  labs(fill="Genera")+
  theme(axis.text.x = element_text(size = 15),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 18),
        title = element_text(size = 18),
        legend.text = element_text(size=18),
        axis.text.y =element_text(size = 12) )+
  geom_bar(stat = "identity", color = "black")


tabyl(sample_data(physeq_gen_RA_MEF_TO)$pre_post_covid)
sample_data(physeq_gen_RA_MEF_TO)$pre_post_covid<-factor(sample_data(physeq_gen_RA_MEF_TO)$pre_post_covid, 
                                                         levels =c("pre", "post") )

plot_composition(physeq_gen_RA_MEF_TO,
                 average_by = "pre_post_covid") +
  scale_fill_manual(values=c( "#A6CEE3", "#1F78B4", "turquoise", "magenta", "#33A02C", 
                              "#FB9A99", "#E31A1C",  "#FF7F00", 
                              "#CAB2D6", "#6A3D9A", "#FFFF99"
  )) +
  scale_x_discrete(
    labels=c( "Pre-pandemic \n n=33" , " Post-pandemic\n n=23"))+
  ggtitle("Mean RA for baseline MEF")+
  theme_classic() +
  ylab("RA")+
  labs(fill="Genera")+
  theme(axis.text.x = element_text(size = 15),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 18),
        title = element_text(size = 18),
        legend.text = element_text(size=18),
        axis.text.y =element_text(size = 12) )+
  geom_bar(stat = "identity", color = "black")


plot_composition(physeq_gen_RA_MEF_TO,
                 average_by = "sample_type") +
  scale_fill_manual(values=c( "#A6CEE3", "#1F78B4", "turquoise", "magenta", "#33A02C", 
                              "#FB9A99", "#E31A1C",  "#FF7F00", 
                              "#CAB2D6", "#6A3D9A", "#FFFF99"
  )) +
  scale_x_discrete(
    labels=c( "MEF \n n=56"))+
  ggtitle("Mean RA for baseline MEF")+
  theme_classic() +
  ylab("RA")+
  labs(fill="Genera")+
  theme(axis.text.x = element_text(size = 15),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 18),
        title = element_text(size = 18),
        legend.text = element_text(size=18),
        axis.text.y =element_text(size = 12) )+
  geom_bar(stat = "identity", color = "black")


##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
####Alpha diversity ####
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
tse_plots_genus_filtered <- mia::estimateDiversity(tse_plots_genus_filtered, 
                                                   assay.type = "counts",
                                                   index = c("shannon","inverse_simpson", "coverage"), 
                                                   name = c("shannon","inverse_simpson", "coverage") )

#####NF and MEF baseline#####
tabyl(colData(tse_plots_genus_filtered)$sample_type_time)
tse_plots_genus_filtered_base<-tse_plots_genus_filtered[,tse_plots_genus_filtered$sample_type_time
                                                        %in% c("NF_T0", "OT1_T0")]
tabyl(colData(tse_plots_genus_filtered_base)$sample_type_time)

IS_niche<-ggplot(as.data.frame(colData(tse_plots_genus_filtered_base)),
                 aes(x = sample_type_time, 
                     y = inverse_simpson, 
                     color=sample_type_time)) + 
  geom_quasirandom(width = 0.3)+
  #stat_compare_means(label = "p.format",label.y = 3.1)+
  stat_compare_means(label.x.npc = 0.01, size = 5, label="p.format")+
  theme_classic()+
  theme(legend.position = "none")+
  labs(
    y="Inverse Simpson")+
  ggtitle("Alpha diversity by niche")+
  theme(axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 15),
        title = element_text(size = 15),
        axis.text.y = element_text(size=15), 
        legend.text =element_text(size = 15) )+
  scale_color_cosmic()+
  stat_summary(geom="pointrange", color="black")

S_niche<-ggplot(as.data.frame(colData(tse_plots_genus_filtered_base)),
                aes(x = sample_type_time, 
                    y = shannon, 
                    color=sample_type_time)) + 
  geom_quasirandom(width = 0.3)+
  #stat_compare_means(label = "p.format",label.y = 3.1)+
  stat_compare_means(label.x.npc = 0.01, size = 5, label="p.format")+
  theme_classic()+
  theme(legend.position = "none")+
  labs(
    y="Shannon")+
  theme(axis.text.x = element_text( size=15),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 15),
        title = element_text(size = 15),
        axis.text.y = element_text(size=15), 
        legend.text =element_text(size = 15) )+
  scale_color_cosmic()+
  scale_x_discrete(
    labels=c("NF" , "MEF" ))+
  stat_summary(geom="pointrange", color="black")

IS_niche/S_niche

#####NF T0 T2 #####
tabyl(colData(tse_plots_genus_filtered)$sample_type_time)
tse_plots_genus_filtered_NF<-tse_plots_genus_filtered[,tse_plots_genus_filtered$sample_type_time
                                                      %in% c("NF_T0", "NF_T2")]

tabyl(colData(tse_plots_genus_filtered_NF)$sample_type_time)
tabyl(colData(tse_plots_genus_filtered_NF)$sample_intervention)

IS_intervention<-ggplot(as.data.frame(colData(tse_plots_genus_filtered_NF)),
                        aes(x = sample_intervention, 
                            y = inverse_simpson, 
                            color=sample_intervention)) + 
  geom_quasirandom(width = 0.3)+
  #stat_compare_means(label = "p.format",label.y = 3.1)+
  stat_compare_means(label.x.npc = 0.01, size = 5, label="p.format")+
  #stat_compare_means(comparisons = list(c("NF_T2_ear", "NF_T2_oral")))
  theme_classic()+
  theme(legend.position = "none")+
  labs(
    y="Inverse Simpson")+
  ggtitle("Alpha diversity NF intervention")+
  theme(axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 15),
        title = element_text(size = 15),
        axis.text.y = element_text(size=15), 
        legend.text =element_text(size = 15) )+
  scale_color_simpsons()+
  scale_x_discrete(
    labels=c("T0" , "T2 ear" , "T2 oral" ))+
  stat_summary(geom="pointrange", color="black")

S_intervention<-ggplot(as.data.frame(colData(tse_plots_genus_filtered_NF)),
                       aes(x = sample_intervention, 
                           y = shannon, 
                           color=sample_intervention)) + 
  geom_quasirandom(width = 0.3)+
  #stat_compare_means(label = "p.format",label.y = 3.1)+
  stat_compare_means(label.x.npc = 0.01, size = 5, label="p.format")+
  #stat_compare_means(comparisons = list(c("NF_T2_ear", "NF_T2_oral")))
  theme_classic()+
  theme(legend.position = "none")+
  labs(
    y="Shannon")+
  theme(axis.text.x = element_text( size=15),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 15),
        title = element_text(size = 15),
        axis.text.y = element_text(size=15), 
        legend.text =element_text(size = 15) )+
  scale_color_simpsons()+
  scale_x_discrete(
    labels=c("T0" , "T2 ear" , "T2 oral" ))+
  stat_summary(geom="pointrange", color="black")

IS_intervention/S_intervention


IS_type<-ggplot(as.data.frame(colData(tse_plots_genus_filtered_NF)),
                aes(x = sample_type_time, 
                    y = inverse_simpson, 
                    color=sample_type_time)) + 
  geom_quasirandom(width = 0.3)+
  #stat_compare_means(label = "p.format",label.y = 3.1)+
  stat_compare_means(label.x.npc = 0.01, size = 5, label="p.format")+
  theme_classic()+
  theme(legend.position = "none")+
  labs(
    y="Inverse Simpson")+
  ggtitle("Alpha diversity NF intervention")+
  theme(axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 15),
        title = element_text(size = 15),
        axis.text.y = element_text(size=15), 
        legend.text =element_text(size = 15) )+
  scale_color_simpsons()+
  scale_x_discrete(
    labels=c("T0" , "T2" ))+
  stat_summary(geom="pointrange", color="black")

S_type<-ggplot(as.data.frame(colData(tse_plots_genus_filtered_NF)),
               aes(x = sample_type_time, 
                   y = shannon, 
                   color=sample_type_time)) + 
  geom_quasirandom(width = 0.3)+
  #stat_compare_means(label = "p.format",label.y = 3.1)+
  stat_compare_means(label.x.npc = 0.01, size = 5, label="p.format")+
  theme_classic()+
  theme(legend.position = "none")+
  labs(
    y="Shannon")+
  theme(axis.text.x = element_text( size=15),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 15),
        title = element_text(size = 15),
        axis.text.y = element_text(size=15), 
        legend.text =element_text(size = 15) )+
  scale_color_simpsons()+
  scale_x_discrete(
    labels=c("T0" , "T2" ))+
  stat_summary(geom="pointrange", color="black")

IS_type/S_type

##### Sensitivity analysis: NF T0 T2 #####
# tabyl(colData(tse_plots_genus_filtered_NF_SA)$subject_number)
# #remove subject 1 that dropped out after day 1
# tse_plots_genus_filtered_NF_SA<-tse_plots_genus_filtered_NF[,!(tse_plots_genus_filtered_NF$subject_number
#                                                       %in% c(1))]
# tabyl(colData(tse_plots_genus_filtered_NF_SA)$subject_number)
# 
# tabyl(colData(tse_plots_genus_filtered_NF_SA)$sample_type_time)
# tabyl(colData(tse_plots_genus_filtered_NF_SA)$sample_intervention_sensitivity)
# 
# IS_intervention_SA<-ggplot(as.data.frame(colData(tse_plots_genus_filtered_NF_SA)),
#                         aes(x = sample_intervention, 
#                             y = inverse_simpson, 
#                             color=sample_intervention)) + 
#   geom_quasirandom(width = 0.3)+
#   #stat_compare_means(label = "p.format",label.y = 3.1)+
#   stat_compare_means(label.x.npc = 0.01, size = 5, label="p.format")+
#   #stat_compare_means(comparisons = list(c("NF_T2_ear", "NF_T2_oral")))
#   theme_classic()+
#   theme(legend.position = "none")+
#   labs(
#     y="Inverse Simpson")+
#   ggtitle("Alpha diversity NF intervention: sensitivity analysis")+
#   theme(axis.text.x = element_blank(),
#         axis.title.x = element_blank(),
#         axis.title.y = element_text(size = 15),
#         title = element_text(size = 15),
#         axis.text.y = element_text(size=15), 
#         legend.text =element_text(size = 15) )+
#   scale_color_simpsons()+
#   scale_x_discrete(
#     labels=c("T0" , "T2 ear" , "T2 oral" ))+
#   stat_summary(geom="pointrange", color="black")
# 
# S_intervention_SA<-ggplot(as.data.frame(colData(tse_plots_genus_filtered_NF_SA)),
#                        aes(x = sample_intervention, 
#                            y = shannon, 
#                            color=sample_intervention)) + 
#   geom_quasirandom(width = 0.3)+
#   #stat_compare_means(label = "p.format",label.y = 3.1)+
#   stat_compare_means(label.x.npc = 0.01, size = 5, label="p.format")+
#   #stat_compare_means(comparisons = list(c("NF_T2_ear", "NF_T2_oral")))
#   theme_classic()+
#   theme(legend.position = "none")+
#   labs(
#     y="Shannon")+
#   theme(axis.text.x = element_text( size=15),
#         axis.title.x = element_blank(),
#         axis.title.y = element_text(size = 15),
#         title = element_text(size = 15),
#         axis.text.y = element_text(size=15), 
#         legend.text =element_text(size = 15) )+
#   scale_color_simpsons()+
#   scale_x_discrete(
#     labels=c("T0" , "T2 ear" , "T2 oral" ))+
#   stat_summary(geom="pointrange", color="black")
# 
# IS_intervention_SA/S_intervention_SA
# 
# 
# IS_type_SA<-ggplot(as.data.frame(colData(tse_plots_genus_filtered_NF_SA)),
#                 aes(x = sample_type_time, 
#                     y = inverse_simpson, 
#                     color=sample_type_time)) + 
#   geom_quasirandom(width = 0.3)+
#   #stat_compare_means(label = "p.format",label.y = 3.1)+
#   stat_compare_means(label.x.npc = 0.01, size = 5, label="p.format")+
#   theme_classic()+
#   theme(legend.position = "none")+
#   labs(
#     y="Inverse Simpson")+
#   ggtitle("Alpha diversity NF intervention: sensitivity analysis")+
#   theme(axis.text.x = element_blank(),
#         axis.title.x = element_blank(),
#         axis.title.y = element_text(size = 15),
#         title = element_text(size = 15),
#         axis.text.y = element_text(size=15), 
#         legend.text =element_text(size = 15) )+
#   scale_color_simpsons()+
#   scale_x_discrete(
#     labels=c("T0" , "T2" ))+
#   stat_summary(geom="pointrange", color="black")
# 
# S_type_SA<-ggplot(as.data.frame(colData(tse_plots_genus_filtered_NF_SA)),
#                aes(x = sample_type_time, 
#                    y = shannon, 
#                    color=sample_type_time)) + 
#   geom_quasirandom(width = 0.3)+
#   #stat_compare_means(label = "p.format",label.y = 3.1)+
#   stat_compare_means(label.x.npc = 0.01, size = 5, label="p.format")+
#   theme_classic()+
#   theme(legend.position = "none")+
#   labs(
#     y="Shannon")+
#   theme(axis.text.x = element_text( size=15),
#         axis.title.x = element_blank(),
#         axis.title.y = element_text(size = 15),
#         title = element_text(size = 15),
#         axis.text.y = element_text(size=15), 
#         legend.text =element_text(size = 15) )+
#   scale_color_simpsons()+
#   scale_x_discrete(
#     labels=c("T0" , "T2" ))+
#   stat_summary(geom="pointrange", color="black")
# 
# IS_type_SA/S_type_SA

#####NF T0 only #####
tabyl(colData(tse_plots_genus_filtered_NF)$sample_type_time)
tse_plots_genus_filtered_NF_T0<-tse_plots_genus_filtered_NF[,tse_plots_genus_filtered_NF$sample_type_time
                                                            %in% c("NF_T0")]
tabyl(colData(tse_plots_genus_filtered_NF_T0)$sample_type_time)
tabyl(colData(tse_plots_genus_filtered_NF_T0)$sample_virus)

IS_virus<-ggplot(as.data.frame(colData(tse_plots_genus_filtered_NF_T0)),
                 aes(x = sample_virus, 
                     y = inverse_simpson, 
                     color=sample_virus)) + 
  geom_quasirandom(width = 0.3)+
  #stat_compare_means(label = "p.format",label.y = 3.1)+
  stat_compare_means(label.x.npc = 0.01, size = 5, label="p.format")+
  theme_classic()+
  theme(legend.position = "none")+
  labs(
    y="Inverse Simpson")+
  ggtitle("Alpha diversity NF baseline")+
  theme(axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 15),
        title = element_text(size = 15),
        axis.text.y = element_text(size=15), 
        legend.text =element_text(size = 15) )+
  scale_color_simpsons()+
  scale_x_discrete(
    labels=c("No virus" , "Virus" ))+
  stat_summary(geom="pointrange", color="black")

S_virus<-ggplot(as.data.frame(colData(tse_plots_genus_filtered_NF_T0)),
                aes(x = sample_virus, 
                    y = shannon, 
                    color=sample_virus)) + 
  geom_quasirandom(width = 0.3)+
  #stat_compare_means(label = "p.format",label.y = 3.1)+
  stat_compare_means(label.x.npc = 0.01, size = 5, label="p.format")+
  theme_classic()+
  theme(legend.position = "none")+
  labs(
    y="Shannon")+
  theme(axis.text.x = element_text(size = 15),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 15),
        title = element_text(size = 15),
        axis.text.y = element_text(size=15), 
        legend.text =element_text(size = 15) )+
  scale_color_simpsons()+
  scale_x_discrete(
    labels=c("No virus" , "Virus" ))+
  stat_summary(geom="pointrange", color="black")

IS_virus/S_virus

colData(tse_plots_genus_filtered_NF_T0)$pre_post_covid<-factor(colData(tse_plots_genus_filtered_NF_T0)$pre_post_covid,
                                                               levels = c("pre", "post"))

IS_covid<-ggplot(as.data.frame(colData(tse_plots_genus_filtered_NF_T0)),
                 aes(x = pre_post_covid, 
                     y = inverse_simpson, 
                     color=pre_post_covid)) + 
  geom_quasirandom(width = 0.3)+
  #stat_compare_means(label = "p.format",label.y = 3.1)+
  stat_compare_means(label.x.npc = 0.01, size = 5, label="p.format")+
  theme_classic()+
  theme(legend.position = "none")+
  labs(
    y="Inverse Simpson")+
  ggtitle("Alpha diversity NF baseline")+
  theme(axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 15),
        title = element_text(size = 15),
        axis.text.y = element_text(size=15), 
        legend.text =element_text(size = 15) )+
  scale_color_simpsons()+
  scale_x_discrete(
    labels=c("Pre-pandemic" , "Post-pandemic" ))+
  stat_summary(geom="pointrange", color="black")

S_covid<-ggplot(as.data.frame(colData(tse_plots_genus_filtered_NF_T0)),
                aes(x = pre_post_covid, 
                    y = shannon, 
                    color=pre_post_covid)) + 
  geom_quasirandom(width = 0.3)+
  #stat_compare_means(label = "p.format",label.y = 3.1)+
  stat_compare_means(label.x.npc = 0.01, size = 5, label="p.format")+
  theme_classic()+
  theme(legend.position = "none")+
  labs(
    y="Shannon")+
  theme(axis.text.x = element_text(size = 15),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 15),
        title = element_text(size = 15),
        axis.text.y = element_text(size=15), 
        legend.text =element_text(size = 15) )+
  scale_color_simpsons()+
  scale_x_discrete(
    labels=c("Pre-pandemic" , "Post-pandemic" ))+
  stat_summary(geom="pointrange", color="black")

IS_covid/S_covid


#####MEF T0 T2 #####
tabyl(colData(tse_plots_genus_filtered)$sample_type_time)
tse_plots_genus_filtered_MEF<-tse_plots_genus_filtered[,tse_plots_genus_filtered$sample_type_time
                                                       %in% c("OT1_T0", "OT1_T2")]

tabyl(colData(tse_plots_genus_filtered_MEF)$sample_type_time)
tabyl(colData(tse_plots_genus_filtered_MEF)$sample_intervention)

IS_intervention<-ggplot(as.data.frame(colData(tse_plots_genus_filtered_MEF)),
                        aes(x = sample_type_time, 
                            y = inverse_simpson, 
                            color=sample_type_time)) + 
  geom_quasirandom(width = 0.3)+
  #stat_compare_means(label = "p.format",label.y = 3.1)+
  stat_compare_means(label.x.npc = 0.01, size = 5, label="p.format")+
  theme_classic()+
  theme(legend.position = "none")+
  labs(
    y="Inverse Simpson")+
  ggtitle("Alpha diversity MEF intervention")+
  theme(axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 15),
        title = element_text(size = 15),
        axis.text.y = element_text(size=15), 
        legend.text =element_text(size = 15) )+
  scale_color_aaas()+
  scale_x_discrete(
    labels=c("T0" , "T2 " ))+
  stat_summary(geom="pointrange", color="black")

S_intervention<-ggplot(as.data.frame(colData(tse_plots_genus_filtered_MEF)),
                       aes(x = sample_type_time, 
                           y = shannon, 
                           color=sample_type_time)) + 
  geom_quasirandom(width = 0.3)+
  #stat_compare_means(label = "p.format",label.y = 3.1)+
  stat_compare_means(label.x.npc = 0.01, size = 5, label="p.format")+
  theme_classic()+
  theme(legend.position = "none")+
  labs(
    y="Shannon")+
  theme(axis.text.x = element_text( size=15),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 15),
        title = element_text(size = 15),
        axis.text.y = element_text(size=15), 
        legend.text =element_text(size = 15) )+
  scale_color_aaas()+
  scale_x_discrete(
    labels=c("T0" , "T2 " ))+
  stat_summary(geom="pointrange", color="black")

IS_intervention/S_intervention

#####MEF T0 only #####
tabyl(colData(tse_plots_genus_filtered_MEF)$sample_type_time)
tse_plots_genus_filtered_MEF_T0<-tse_plots_genus_filtered_MEF[,tse_plots_genus_filtered_MEF$sample_type_time
                                                              %in% c("OT1_T0")]

tabyl(colData(tse_plots_genus_filtered_MEF_T0)$sample_type_time)

IS_virus<-ggplot(as.data.frame(colData(tse_plots_genus_filtered_MEF_T0)),
                 aes(x = sample_virus, 
                     y = inverse_simpson, 
                     color=sample_virus)) + 
  geom_quasirandom(width = 0.3)+
  #stat_compare_means(label = "p.format",label.y = 3.1)+
  stat_compare_means(label.x.npc = 0.01, size = 5, label="p.format")+
  theme_classic()+
  theme(legend.position = "none")+
  labs(
    y="Inverse Simpson")+
  ggtitle("Alpha diversity MEF baseline")+
  theme(axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 15),
        title = element_text(size = 15),
        axis.text.y = element_text(size=15), 
        legend.text =element_text(size = 15) )+
  scale_color_aaas()+
  scale_x_discrete(
    labels=c("No virus" , "Virus" ))+
  stat_summary(geom="pointrange", color="black")

S_virus<-ggplot(as.data.frame(colData(tse_plots_genus_filtered_MEF_T0)),
                aes(x = sample_virus, 
                    y = shannon, 
                    color=sample_virus)) + 
  geom_quasirandom(width = 0.3)+
  #stat_compare_means(label = "p.format",label.y = 3.1)+
  stat_compare_means(label.x.npc = 0.01, size = 5, label="p.format")+
  theme_classic()+
  theme(legend.position = "none")+
  labs(
    y="Shannon")+
  theme(axis.text.x = element_text(size = 15),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 15),
        title = element_text(size = 15),
        axis.text.y = element_text(size=15), 
        legend.text =element_text(size = 15) )+
  scale_color_aaas()+
  scale_x_discrete(
    labels=c("No virus" , "Virus" ))+
  stat_summary(geom="pointrange", color="black")

IS_virus/S_virus


colData(tse_plots_genus_filtered_MEF_T0)$pre_post_covid<-factor(colData(tse_plots_genus_filtered_MEF_T0)$pre_post_covid,
                                                                levels = c("pre", "post"))

IS_covid<-ggplot(as.data.frame(colData(tse_plots_genus_filtered_MEF_T0)),
                 aes(x = pre_post_covid, 
                     y = inverse_simpson, 
                     color=pre_post_covid)) + 
  geom_quasirandom(width = 0.3)+
  #stat_compare_means(label = "p.format",label.y = 3.1)+
  stat_compare_means(label.x.npc = 0.01, size = 5, label="p.format")+
  theme_classic()+
  theme(legend.position = "none")+
  labs(
    y="Inverse Simpson")+
  ggtitle("Alpha diversity MEF baseline")+
  theme(axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 15),
        title = element_text(size = 15),
        axis.text.y = element_text(size=15), 
        legend.text =element_text(size = 15) )+
  scale_color_aaas()+
  scale_x_discrete(
    labels=c("Pre-pandemic" , "Post-pandemic" ))+
  stat_summary(geom="pointrange", color="black")

S_covid<-ggplot(as.data.frame(colData(tse_plots_genus_filtered_MEF_T0)),
                aes(x = pre_post_covid, 
                    y = shannon, 
                    color=pre_post_covid)) + 
  geom_quasirandom(width = 0.3)+
  #stat_compare_means(label = "p.format",label.y = 3.1)+
  stat_compare_means(label.x.npc = 0.01, size = 5, label="p.format")+
  theme_classic()+
  theme(legend.position = "none")+
  labs(
    y="Shannon")+
  theme(axis.text.x = element_text(size = 15),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 15),
        title = element_text(size = 15),
        axis.text.y = element_text(size=15), 
        legend.text =element_text(size = 15) )+
  scale_color_aaas()+
  scale_x_discrete(
    labels=c("Pre-pandemic" , "Post-pandemic" ))+
  stat_summary(geom="pointrange", color="black")

IS_covid/S_covid

##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
####Beta diversity ####
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
tse_plots_genus_filtered <- runMDS(tse_plots_genus_filtered, FUN = vegan::vegdist, name = "MDS_BC", exprs_values = "counts")

#####NF and MEF baseline#####
tabyl(colData(tse_plots_genus_filtered_base)$sample_type_time)
tse_plots_genus_filtered_base <-runMDS(tse_plots_genus_filtered_base, FUN = vegan::vegdist, name = "MDS_BC", exprs_values = "counts")


permanova_samples <- vegan::adonis2(t(assay(tse_plots_genus_filtered_base,"relabundance")) ~ sample_type_time,
                                    data = colData(tse_plots_genus_filtered_base),
                                    permutations = 99999)



plot_beta <- plotReducedDim(tse_plots_genus_filtered_base, "MDS_BC", colour_by = "sample_type_time",
                            point_size=3)
plot_beta <- plot_beta +
  scale_color_cosmic(labels=c("NF" , "MEF"))

# Add explained variance for each axis
e <- attr(reducedDim(tse_plots_genus_filtered_base, "MDS_BC"), "eig");
rel_eig <- e/sum(e[e>0]) 
plot_beta <- plot_beta +labs(x = paste("PCoA 1 (", round(100 * rel_eig[[1]],1), "%", ")", sep = ""),
                             y = paste("PCoA 2 (", round(100 * rel_eig[[2]],1), "%", ")", sep = ""),
                             color="",
                             subtitle = "Pr(>F) = 1e-05")
#ggtitle(bquote(~ bold('h)') ~'MDS Bray-Curtis by virus type regardless of'~symptoms^"2,3,5"))


plot_beta<-plot_beta+theme_classic()

plot_beta<-plot_beta +theme(axis.title.x = element_text(size=15),
                            legend.text = element_text(size=15),
                            axis.title.y = element_text(size=15),
                            strip.text.x = element_text(size = 15),
                            title = element_text(size=15), 
                            axis.text = element_text(size=15))

#####NF T0 T2 #####
tabyl(colData(tse_plots_genus_filtered_NF)$sample_intervention)
tse_plots_genus_filtered_NF<-runMDS(tse_plots_genus_filtered_NF, FUN = vegan::vegdist, name = "MDS_BC", exprs_values = "counts")

vegan::adonis2(t(assay(tse_plots_genus_filtered_NF,"relabundance")) ~ sample_intervention,
               data = colData(tse_plots_genus_filtered_NF),
               permutations = 99999)


plot_intervention <- plotReducedDim(tse_plots_genus_filtered_NF, "MDS_BC", colour_by = "sample_intervention",
                                    point_size=3)
plot_intervention <- plot_intervention +
  scale_color_simpsons(labels=c("T0" , "T2 ear", "T2 oral" ))

# Add explained variance for each axis
e <- attr(reducedDim(tse_plots_genus_filtered_NF, "MDS_BC"), "eig");
rel_eig <- e/sum(e[e>0]) 
plot_intervention <- plot_intervention +labs(x = paste("PCoA 1 (", round(100 * rel_eig[[1]],1), "%", ")", sep = ""),
                                             y = paste("PCoA 2 (", round(100 * rel_eig[[2]],1), "%", ")", sep = ""),
                                             color="",
                                             subtitle = "Pr(>F) = 0.363")


plot_intervention<-plot_intervention+theme_classic()

plot_intervention<-plot_intervention +theme(axis.title.x = element_text(size=15),
                                            legend.text = element_text(size=15),
                                            axis.title.y = element_text(size=15),
                                            strip.text.x = element_text(size = 15),
                                            title = element_text(size=15), 
                                            axis.text = element_text(size=15))



vegan::adonis2(t(assay(tse_plots_genus_filtered_NF,"relabundance")) ~ sample_type_time,
               data = colData(tse_plots_genus_filtered_NF),
               permutations = 99999)

plot_type <- plotReducedDim(tse_plots_genus_filtered_NF, "MDS_BC", colour_by = "sample_type_time",
                            point_size=3)
plot_type <- plot_type +
  scale_color_simpsons(labels=c("T0" , "T2" ))

# Add explained variance for each axis
e <- attr(reducedDim(tse_plots_genus_filtered_NF, "MDS_BC"), "eig");
rel_eig <- e/sum(e[e>0]) 
plot_type <- plot_type +labs(x = paste("PCoA 1 (", round(100 * rel_eig[[1]],1), "%", ")", sep = ""),
                             y = paste("PCoA 2 (", round(100 * rel_eig[[2]],1), "%", ")", sep = ""),
                             color="",
                             subtitle = "Pr(>F) = 0.132")


plot_type<-plot_type+theme_classic()+ggtitle("Beta diversity NF")

plot_type<-plot_type +theme(axis.title.x = element_text(size=15),
                            legend.text = element_text(size=15),
                            axis.title.y = element_text(size=15),
                            strip.text.x = element_text(size = 15),
                            title = element_text(size=15), 
                            axis.text = element_text(size=15))


#####NF T0 only #####
tabyl(colData(tse_plots_genus_filtered_NF_T0)$sample_virus)
tse_plots_genus_filtered_NF_T0 <-runMDS(tse_plots_genus_filtered_NF_T0, FUN = vegan::vegdist, name = "MDS_BC", exprs_values = "counts")

vegan::adonis2(t(assay(tse_plots_genus_filtered_NF_T0,"relabundance")) ~ sample_virus,
               data = colData(tse_plots_genus_filtered_NF_T0),
               permutations = 99999)

plot_virus <- plotReducedDim(tse_plots_genus_filtered_NF_T0, "MDS_BC", colour_by = "sample_virus",
                             point_size=3)
plot_virus <- plot_virus +
  scale_color_simpsons(labels=c("No virus" , "Virus" ))

# Add explained variance for each axis
e <- attr(reducedDim(tse_plots_genus_filtered_NF_T0, "MDS_BC"), "eig");
rel_eig <- e/sum(e[e>0]) 
plot_virus <- plot_virus +labs(x = paste("PCoA 1 (", round(100 * rel_eig[[1]],1), "%", ")", sep = ""),
                               y = paste("PCoA 2 (", round(100 * rel_eig[[2]],1), "%", ")", sep = ""),
                               color="",
                               subtitle = "Pr(>F) = 0.203")


plot_virus<-plot_virus+theme_classic()+ggtitle("Beta diversity NF")

plot_virus<-plot_virus +theme(axis.title.x = element_text(size=15),
                              legend.text = element_text(size=15),
                              axis.title.y = element_text(size=15),
                              strip.text.x = element_text(size = 15),
                              title = element_text(size=15), 
                              axis.text = element_text(size=15))

vegan::adonis2(t(assay(tse_plots_genus_filtered_NF_T0,"relabundance")) ~ pre_post_covid,
               data = colData(tse_plots_genus_filtered_NF_T0),
               permutations = 99999)

plot_covid <- plotReducedDim(tse_plots_genus_filtered_NF_T0, "MDS_BC", colour_by = "pre_post_covid",
                             point_size=3)
plot_covid <- plot_covid +
  scale_color_simpsons(labels=c("Pre-pandemic" , "Post-pandemic" ))

# Add explained variance for each axis
e <- attr(reducedDim(tse_plots_genus_filtered_NF_T0, "MDS_BC"), "eig");
rel_eig <- e/sum(e[e>0]) 
plot_covid <- plot_covid +labs(x = paste("PCoA 1 (", round(100 * rel_eig[[1]],1), "%", ")", sep = ""),
                               y = paste("PCoA 2 (", round(100 * rel_eig[[2]],1), "%", ")", sep = ""),
                               color="",
                               subtitle = "Pr(>F) = 0.295")


plot_covid<-plot_covid+theme_classic()+ggtitle("Beta diversity NF")

plot_covid<-plot_covid +theme(axis.title.x = element_text(size=15),
                              legend.text = element_text(size=15),
                              axis.title.y = element_text(size=15),
                              strip.text.x = element_text(size = 15),
                              title = element_text(size=15), 
                              axis.text = element_text(size=15))

#####MEF T0 T2 #####
tabyl(colData(tse_plots_genus_filtered_MEF)$sample_type_time)
tse_plots_genus_filtered_MEF<-runMDS(tse_plots_genus_filtered_MEF, FUN = vegan::vegdist, name = "MDS_BC", exprs_values = "counts")

vegan::adonis2(t(assay(tse_plots_genus_filtered_MEF,"relabundance")) ~ sample_type_time,
               data = colData(tse_plots_genus_filtered_MEF),
               permutations = 99999)


plot_type <- plotReducedDim(tse_plots_genus_filtered_MEF, "MDS_BC", colour_by = "sample_type_time",
                            point_size=3)
plot_type <- plot_type +
  scale_color_aaas(labels=c("T0" , "T2" ))

# Add explained variance for each axis
e <- attr(reducedDim(tse_plots_genus_filtered_MEF, "MDS_BC"), "eig");
rel_eig <- e/sum(e[e>0]) 
plot_type <- plot_type +labs(x = paste("PCoA 1 (", round(100 * rel_eig[[1]],1), "%", ")", sep = ""),
                             y = paste("PCoA 2 (", round(100 * rel_eig[[2]],1), "%", ")", sep = ""),
                             color="",
                             subtitle = "Pr(>F) = 0.014")


plot_type<-plot_type+theme_classic()+ggtitle("Beta diversity MEF")

plot_type<-plot_type +theme(axis.title.x = element_text(size=15),
                            legend.text = element_text(size=15),
                            axis.title.y = element_text(size=15),
                            strip.text.x = element_text(size = 15),
                            title = element_text(size=15), 
                            axis.text = element_text(size=15))


#####MEF T0 only #####
tabyl(colData(tse_plots_genus_filtered_MEF_T0)$sample_virus)
tse_plots_genus_filtered_MEF_T0 <-runMDS(tse_plots_genus_filtered_MEF_T0, FUN = vegan::vegdist, name = "MDS_BC", exprs_values = "counts")

vegan::adonis2(t(assay(tse_plots_genus_filtered_MEF_T0,"relabundance")) ~ sample_virus,
               data = colData(tse_plots_genus_filtered_MEF_T0),
               permutations = 99999)

plot_virus <- plotReducedDim(tse_plots_genus_filtered_MEF_T0, "MDS_BC", colour_by = "sample_virus",
                             point_size=3)
plot_virus <- plot_virus +
  scale_color_aaas(labels=c("No virus" , "Virus" ))

# Add explained variance for each axis
e <- attr(reducedDim(tse_plots_genus_filtered_MEF_T0, "MDS_BC"), "eig");
rel_eig <- e/sum(e[e>0]) 
plot_virus <- plot_virus +labs(x = paste("PCoA 1 (", round(100 * rel_eig[[1]],1), "%", ")", sep = ""),
                               y = paste("PCoA 2 (", round(100 * rel_eig[[2]],1), "%", ")", sep = ""),
                               color="",
                               subtitle = "Pr(>F) = 0.107")


plot_virus<-plot_virus+theme_classic()+ggtitle("Beta diversity MEF")

plot_virus<-plot_virus +theme(axis.title.x = element_text(size=15),
                              legend.text = element_text(size=15),
                              axis.title.y = element_text(size=15),
                              strip.text.x = element_text(size = 15),
                              title = element_text(size=15), 
                              axis.text = element_text(size=15))


vegan::adonis2(t(assay(tse_plots_genus_filtered_MEF_T0,"relabundance")) ~ pre_post_covid,
               data = colData(tse_plots_genus_filtered_MEF_T0),
               permutations = 99999)

plot_covid <- plotReducedDim(tse_plots_genus_filtered_MEF_T0, "MDS_BC", colour_by = "pre_post_covid",
                             point_size=3)
plot_covid <- plot_covid +
  scale_color_aaas(labels=c("Pre-pandemic" , "Post-pandemic" ))

# Add explained variance for each axis
e <- attr(reducedDim(tse_plots_genus_filtered_MEF_T0, "MDS_BC"), "eig");
rel_eig <- e/sum(e[e>0]) 
plot_covid <- plot_covid +labs(x = paste("PCoA 1 (", round(100 * rel_eig[[1]],1), "%", ")", sep = ""),
                               y = paste("PCoA 2 (", round(100 * rel_eig[[2]],1), "%", ")", sep = ""),
                               color="",
                               subtitle = "Pr(>F) = 0.479")


plot_covid<-plot_covid+theme_classic()+ggtitle("Beta diversity MEF")

plot_covid<-plot_covid +theme(axis.title.x = element_text(size=15),
                              legend.text = element_text(size=15),
                              axis.title.y = element_text(size=15),
                              strip.text.x = element_text(size = 15),
                              title = element_text(size=15), 
                              axis.text = element_text(size=15))


##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
####Total bacterial load####
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
###total bacterial load
plots_bacterial_load<-as.data.frame(colData(tse_plots_genus_filtered))
plots_bacterial_load$qpcr_pgul<-as.numeric(plots_bacterial_load$qpcr_pgul)
plots_bacterial_load$log_bacterial_load<-log10(plots_bacterial_load$qpcr_pgul)

tabyl(plots_bacterial_load$sample_type_time)
tabyl(plots_bacterial_load$subject_number)


plots_bacterial_load<-plots_bacterial_load[!(plots_bacterial_load$sample_type_time=="OT2_T0"),]
plots_bacterial_load<-plots_bacterial_load[!(plots_bacterial_load$sample_type_time=="OT3_T0"),]

log10plot<-ggplot(plots_bacterial_load, aes(x=sample_type_time, y=log_bacterial_load, color=sample_type_time)) + 
  geom_violin(width=1)+
  geom_jitter(width = 0.2, alpha=0.5)+
  stat_summary(fun=mean, 
               geom="point", color="black", size=4)+
  scale_x_discrete(
    labels=c( "NP \n baseline \n n=54", 
              "NP \n T2 \n n=49",
              "MEF \n baseline \n n=56",
              "MEF \n T2 \n n=5"))+
  scale_color_manual(values = c("darkgreen", "darkgreen", "pink2", "pink2"))+
  stat_compare_means()+
  labs(
    x = NULL,
    y = "log10 bacterial load (pg/ul)"
  ) +
  ggtitle('Total bacterial load (log10 transfromed)')+
  theme_classic() +
  theme(axis.text.x = element_text( size=12),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 12),
        title = element_text(size = 15),
        axis.text.y = element_text(size=12), 
        legend.text =element_text(size = 12),
        legend.position = "none")


plottotal<-ggplot(plots_bacterial_load, aes(x=sample_type_time, y=qpcr_pgul, color=sample_type_time)) + 
  geom_violin(width=1)+
  geom_jitter(width = 0.2, alpha=0.5)+
  stat_summary(fun=mean, 
               geom="point", color="black", size=4)+
  scale_x_discrete(
    labels=c( "NP \n baseline \n n=54", 
              "NP \n T2 \n n=49",
              "MEF \n baseline \n n=56",
              "MEF \n T2 \n n=5"))+
  scale_color_manual(values = c("darkgreen", "darkgreen", "pink2", "pink2"))+
  stat_compare_means()+
  labs(
    x = NULL,
    y = "Bacterial load (pg/ul)"
  ) +
  ggtitle('Total bacterial load')+
  theme_classic() +
  theme(axis.text.x = element_text( size=12),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 12),
        title = element_text(size = 15),
        axis.text.y = element_text(size=12), 
        legend.text =element_text(size = 12),
        legend.position = "none")

plottotal+log10plot

##sample intervention
tabyl(plots_bacterial_load$sample_intervention)

log10plot<-ggplot(plots_bacterial_load, aes(x=sample_intervention, y=log_bacterial_load, colour = sample_intervention)) + 
  geom_violin(width=1)+
  geom_jitter(width = 0.2, alpha=0.5)+
  stat_summary(fun=mean, 
               geom="point", color="black", size=4)+
  scale_x_discrete(
    labels=c( "NP \n baseline \n n=54", 
              "NP \n ear \n n=22",
              "NP \n oral \n n=27",
              "MEF \n baseline \n n=56",
              "MEF \n ear \n n=1",
              "MEF \n oral \n n=4"))+
  scale_color_manual(values = c("darkgreen", "darkgreen","darkgreen", "pink2", "pink2", "pink2"))+
  stat_compare_means()+
  labs(
    x = NULL,
    y = "log10 bacterial load (pg/ul)"
  ) +
  ggtitle('Total bacterial load (log10 transfromed)')+
  theme_classic() +
  theme(axis.text.x = element_text( size=12),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 12),
        title = element_text(size = 15),
        axis.text.y = element_text(size=12), 
        legend.text =element_text(size = 12),
        legend.position = "none")


plottotal<-ggplot(plots_bacterial_load, aes(x=sample_intervention, y=qpcr_pgul, color=sample_intervention)) + 
  geom_violin(width=1)+
  geom_jitter(width = 0.2, alpha=0.5)+
  stat_summary(fun=mean, 
               geom="point", color="black", size=4)+
  scale_x_discrete(
    labels=c( "NP \n baseline \n n=54", 
              "NP \n ear \n n=22",
              "NP \n oral \n n=27",
              "MEF \n baseline \n n=56",
              "MEF \n ear \n n=1",
              "MEF \n oral \n n=4"))+
  scale_color_manual(values = c("darkgreen", "darkgreen","darkgreen", "pink2", "pink2", "pink2"))+
  stat_compare_means()+
  labs(
    x = NULL,
    y = "Bacterial load (pg/ul)"
  ) +
  ggtitle('Total bacterial load')+
  theme_classic() +
  theme(axis.text.x = element_text( size=12),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 12),
        title = element_text(size = 15),
        axis.text.y = element_text(size=12), 
        legend.text =element_text(size = 12),
        legend.position = "none")

plottotal+log10plot


##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##visualization
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
colData(tse_plots_genus_filtered_NF)$qpcr_pgul<-as.numeric(colData(tse_plots_genus_filtered_NF)$qpcr_pgul)
colData(tse_plots_genus_filtered_NF)$log_bacterial_load<-log10(colData(tse_plots_genus_filtered_NF)$qpcr_pgul)

# Create a filter based on log_bacterial_load < 1
filtered_samples <- colData(tse_plots_genus_filtered_NF)$log_bacterial_load > 1
tabyl(filtered_samples)

# Filter the TSE object based on the condition
tse_plots_genus_filtered_high <- tse_plots_genus_filtered_NF[, filtered_samples]

#without OT2 and OT3
phy_high<-makePhyloseqFromTreeSE(tse_plots_genus_filtered_high)
physeq_gen2 <- microbiomeutilities::aggregate_top_taxa2(phy_high, "genus", top = 10) 
tax_table(physeq_gen2)
physeq_gen_RA_main <- microbiome::transform(physeq_gen2, "compositional") #compositional
taxa_sums(physeq_gen_RA)

tabyl(sample_data(physeq_gen_RA_main)$sample_intervention)

high<-plot_composition(physeq_gen_RA_main,
                       average_by = "sample_intervention") +
  scale_fill_manual(values=c( "purple3","#1F78B4", "#B2DF8A", "red2", "#33A02C", "brown4",
                              "#FB9A99",  "#FDBF6F", "#FF7F00", 
                              "#CAB2D6",  "#FFFF99")) +
  scale_x_discrete(labels=c( "T0 \n n=38" , "T2 ear\n n=15" ,
                             "T2 oral\n n=18"))+
  theme_classic() +
  ggtitle("High bacterial load NF")+
  theme_classic() +
  ylab("RA")+
  labs(fill="Genera")+
  theme(axis.text.x = element_text(size = 15),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 18),
        title = element_text(size = 18),
        legend.text = element_text(size=18),
        axis.text.y =element_text(size = 12) )+
  geom_bar(stat = "identity", color = "black")

high

# ##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# #low bacterial loads investigation
# ##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# #send id to Saskia 
# plots_bacterial_load_low<-plots_bacterial_load[plots_bacterial_load$log_bacterial_load<1,]
# low_loads<-plots_bacterial_load_low%>%dplyr::select(subject_number)
# 
# #write.xlsx(low_loads, "~/surfdrive/PhD/PLOTS/April 2024/data/microbiome data/R output/240905_low_loads.xlsx", rowNames=TRUE)
# plots_bacterial_load$sample_type_time
# ggplot(plots_bacterial_load, aes(x=age_months, y=log_bacterial_load, colour=sample_type_time))+
#   geom_point()+
#   theme_classic()+
#   labs(color="Sample Type",
#        y="Log10 bacterial load (pg/ul)",
#        x="Age (months)")+
#   scale_color_jama(labels=c("NF T0", "NF T2", "MEF T0", "MEF T2"))+
#   stat_cor(label.x = 70, label.y = c(6,5,4,3))


##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
#####ct values####
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
plots_bacterial_load$ct_value<-as.numeric(plots_bacterial_load$ct_value)

ggplot(plots_bacterial_load, aes(x=sample_intervention, y=ct_value, colour = sample_intervention)) + 
  geom_violin(width=1)+
  geom_jitter(width = 0.2, alpha=0.5)+
  stat_summary(fun=mean, 
               geom="point", color="black", size=4)+
  scale_x_discrete(
    labels=c( "NP \n baseline \n n=54", 
              "NP \n ear \n n=22",
              "NP \n oral \n n=27",
              "MEF \n baseline \n n=56",
              "MEF \n ear \n n=1",
              "MEF \n oral \n n=4"))+
  scale_color_manual(values = c("darkgreen", "darkgreen","darkgreen", "pink2", "pink2", "pink2"))+
  stat_compare_means()+
  labs(
    x = NULL,
    y = "CT values"
  ) +
  ggtitle('Total bacterial load (ct values)')+
  theme_classic() +
  theme(axis.text.x = element_text( size=12),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 12),
        title = element_text(size = 15),
        axis.text.y = element_text(size=12), 
        legend.text =element_text(size = 12),
        legend.position = "none")




##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
####EC: Making bacterial groups####
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
EC_PLOTs<-read_excel("INSERT RA FILE")
EC_bacterial_groups_PLOTS<-as.data.frame(t(EC_PLOTs))
class(EC_bacterial_groups_PLOTS$g__Dolosigranulum)

##symbions
EC_bacterial_groups_PLOTS$Symbions<-EC_bacterial_groups_PLOTS$g__Dolosigranulum+
  EC_bacterial_groups_PLOTS$g__Corynebacterium

EC_bacterial_groups_PLOTS$symbions==EC_bacterial_groups_PLOTS$g__Dolosigranulum+
  EC_bacterial_groups_PLOTS$g__Corynebacterium

EC_bacterial_groups_PLOTS<- EC_bacterial_groups_PLOTS%>%dplyr::select(-g__Dolosigranulum)
EC_bacterial_groups_PLOTS<- EC_bacterial_groups_PLOTS%>%dplyr::select(-g__Corynebacterium)

##possible pathogens
EC_bacterial_groups_PLOTS$Moraxella<-EC_bacterial_groups_PLOTS$g__Moraxella
EC_bacterial_groups_PLOTS$Streptococcus<-EC_bacterial_groups_PLOTS$g__Streptococcus
EC_bacterial_groups_PLOTS$Haemophilus<-EC_bacterial_groups_PLOTS$g__Haemophilus
EC_bacterial_groups_PLOTS$Turicella<-EC_bacterial_groups_PLOTS$g__Turicella

EC_bacterial_groups_PLOTS<- EC_bacterial_groups_PLOTS%>%dplyr::select(-g__Moraxella)
EC_bacterial_groups_PLOTS<- EC_bacterial_groups_PLOTS%>%dplyr::select(-g__Streptococcus)
EC_bacterial_groups_PLOTS<- EC_bacterial_groups_PLOTS%>%dplyr::select(-g__Haemophilus)
EC_bacterial_groups_PLOTS<- EC_bacterial_groups_PLOTS%>%dplyr::select(-g__Turicella)

##other
EC_bacterial_groups_PLOTS$others <- rowSums(EC_bacterial_groups_PLOTS[, 1:386])
EC_bacterial_groups_PLOTS<- EC_bacterial_groups_PLOTS%>%dplyr::select(c(387:392))

##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
####RA: Making bacterial groups####
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
rel_abundance_plots<-read_excel("INSERT RA FILE")
RA_bacterial_groups_PLOTS<-as.data.frame(t(rel_abundance_plots))
class(RA_bacterial_groups_PLOTS$g__Dolosigranulum)

##symbions
RA_bacterial_groups_PLOTS$Symbions<-RA_bacterial_groups_PLOTS$g__Dolosigranulum+
  RA_bacterial_groups_PLOTS$g__Corynebacterium

RA_bacterial_groups_PLOTS$symbions==RA_bacterial_groups_PLOTS$g__Dolosigranulum+
  RA_bacterial_groups_PLOTS$g__Corynebacterium

RA_bacterial_groups_PLOTS<- RA_bacterial_groups_PLOTS%>%dplyr::select(-g__Dolosigranulum)
RA_bacterial_groups_PLOTS<- RA_bacterial_groups_PLOTS%>%dplyr::select(-g__Corynebacterium)

##possible pathogens
RA_bacterial_groups_PLOTS$Moraxella<-RA_bacterial_groups_PLOTS$g__Moraxella
RA_bacterial_groups_PLOTS$Streptococcus<-RA_bacterial_groups_PLOTS$g__Streptococcus
RA_bacterial_groups_PLOTS$Haemophilus<-RA_bacterial_groups_PLOTS$g__Haemophilus
RA_bacterial_groups_PLOTS$Turicella<-RA_bacterial_groups_PLOTS$g__Turicella

RA_bacterial_groups_PLOTS<- RA_bacterial_groups_PLOTS%>%dplyr::select(-g__Moraxella)
RA_bacterial_groups_PLOTS<- RA_bacterial_groups_PLOTS%>%dplyr::select(-g__Streptococcus)
RA_bacterial_groups_PLOTS<- RA_bacterial_groups_PLOTS%>%dplyr::select(-g__Haemophilus)
RA_bacterial_groups_PLOTS<- RA_bacterial_groups_PLOTS%>%dplyr::select(-g__Turicella)

##other
RA_bacterial_groups_PLOTS$others <- rowSums(RA_bacterial_groups_PLOTS[, 1:386])
RA_bacterial_groups_PLOTS<- RA_bacterial_groups_PLOTS%>%dplyr::select(c(387:392))

##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
####Bacterial group visualization####
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##tidy the metadata
plots_clinical<-as.data.frame(colData(tse_plots_genus_filtered))
plots_clinical
plots_clinical%>%tabyl(sample_type_time)
plots_clinical%>%tabyl(sample_type)
plots_clinical%>%tabyl(sample_intervention)
plots_clinical%>%tabyl(sample_virus)
plots_clinical%>%tabyl(pre_post_covid)

RA_bacterial_groups_PLOTS100<-RA_bacterial_groups_PLOTS
RA_bacterial_groups_PLOTS100$Symbions<-as.numeric(RA_bacterial_groups_PLOTS100$Symbions)*100
RA_bacterial_groups_PLOTS100$Moraxella<-as.numeric(RA_bacterial_groups_PLOTS100$Moraxella)*100
RA_bacterial_groups_PLOTS100$Streptococcus<-as.numeric(RA_bacterial_groups_PLOTS100$Streptococcus)*100
RA_bacterial_groups_PLOTS100$Haemophilus<-as.numeric(RA_bacterial_groups_PLOTS100$Haemophilus)*100
RA_bacterial_groups_PLOTS100$Turicella<-as.numeric(RA_bacterial_groups_PLOTS100$Turicella)*100
RA_bacterial_groups_PLOTS100$others<-as.numeric(RA_bacterial_groups_PLOTS100$others)*100

plots_clinical <- plots_clinical %>% filter(sample_type_time != "OT3_T0")
plots_clinical <- plots_clinical %>% filter(sample_type_time != "OT2_T0")

###from wide to long format
PLOTS_full<-merge(RA_bacterial_groups_PLOTS100,plots_clinical, by = 'row.names' )
PLOTS_full<-PLOTS_full%>%dplyr::rename(sample_id=Row.names)

df_long <- PLOTS_full%>% pivot_longer(
  cols = Symbions:others)


##all samples
mean_abundance <- df_long %>%
  group_by(sample_type_time, name) %>%
  summarise(mean_abundance = mean(value))

mean_abundance$name <- factor(mean_abundance$name, levels = c("Symbions", "Haemophilus", 
                                                              "Moraxella", "Streptococcus", "Turicella",
                                                              "others"),
                              labels = c("Symbionts", "Haemophilus", 
                                         "Moraxella", "Streptococcus", "Turicella",
                                         "others"))

ggplot(mean_abundance, aes(x = sample_type_time, y = mean_abundance, fill = name)) +  geom_col() +
  scale_fill_manual(values=c("#B2DF8A", "firebrick", "indianred", 
                             "orangered", "#CAB2D6",  "#FFFF99"))+
  labs(
    x = NULL,
    y = "Mean relative abundance (%)",
    fill = "Bacterial groups"
  ) +
  scale_x_discrete(labels=c( "Baseline \n NF \n n=54", "T2 \n NF \n n=49",
                             "Baseline \n MEF \n n=56", "T2 \n MEF \n n=5"))+
  theme_classic()+
  theme(axis.text.x = element_text( size=12),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 15),
        title = element_text(size = 15),
        axis.text.y = element_text(size=15), 
        legend.text =element_text(size = 15) )

##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
####EC dot plots####
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
#bacterial groups
EC_bacterial_groups_PLOTS

EC_full<-merge(EC_bacterial_groups_PLOTS,plots_clinical, by = 'row.names' )

EC_full$Symbions_log<-log10(EC_full$Symbions+1)
EC_full$Moraxella_log<-log10(EC_full$Moraxella+1)
EC_full$Haemophilus_log<-log10(EC_full$Haemophilus+1)
EC_full$Streptococcus_log<-log10(EC_full$Streptococcus+1)
EC_full$Turicella_log<-log10(EC_full$Turicella+1)
EC_full$others_log<-log10(EC_full$others+1)

EC_full$bacterial_load<-log10(EC_full$qpcr_pgul)

ggplot(EC_full, aes(x=sample_type_time, y=bacterial_load, color=sample_type_time)) + 
  geom_violin()+
  geom_jitter(width = 0.2)+
  stat_summary(fun=mean, 
               geom="point", color="darkblue")+
  stat_compare_means(comparisons = list(c("NF_T0", "NF_T2"),c("OT1_T0", "OT1_T2")))+
  scale_x_discrete(labels=c( "T0 NF \n n=54", "T2 NF\n n=49",
                             "T0 MEF\n n=56", "T2 MEF\n n=5"))+
  scale_color_manual(values = c("#1B9E77","#66A61E", "#D95F02", "#E6AB02"))+
  labs(title = "Total bacterial load per sample",
       x = NULL,
       y = "log10 bacterial load (pg/ul)"
  ) +
  theme_classic() +
  theme(axis.text.x = element_text( size=15),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 15),
        title = element_text(size = 15),
        axis.text.y = element_text(size=12), 
        legend.text =element_text(size = 12),
        legend.position = "none")

#####EC log####
symbions<-ggplot(EC_full, aes(x=sample_type_time, y=Symbions_log, color=sample_type_time)) + 
  geom_violin()+
  geom_jitter(width = 0.2)+
  stat_summary(fun=mean, 
               geom="point", color="darkblue")+
  stat_compare_means(comparisons = list(c("NF_T0", "NF_T2"),c("OT1_T0", "OT1_T2")))+
  scale_x_discrete(labels=c( "T0 NF \n n=54", "T2 NF\n n=49",
                             "T0 MEF\n n=56", "T2 MEF\n n=5"))+
  scale_color_manual(values = c("#1B9E77","#66A61E", "#D95F02", "#E6AB02"))+
  labs(title = "EC of symbionts",
       x = NULL,
       y = "log10 estimated concentration (pg/ul)"
  ) +
  theme_classic() +
  theme(axis.text.x = element_text( size=15),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 15),
        title = element_text(size = 15),
        axis.text.y = element_text(size=12), 
        legend.text =element_text(size = 12),
        legend.position = "none")

moraxella<-ggplot(EC_full, aes(x=sample_type_time, y=Moraxella_log, color=sample_type_time)) + 
  geom_violin()+
  geom_jitter(width = 0.2)+
  stat_summary(fun=mean, 
               geom="point", color="darkblue")+
  stat_compare_means(comparisons = list(c("NF_T0", "NF_T2"),c("OT1_T0", "OT1_T2")))+
  scale_x_discrete(labels=c( "T0 NF \n n=54", "T2 NF\n n=49",
                             "T0 MEF\n n=56", "T2 MEF\n n=5"))+
  scale_color_manual(values = c("#1B9E77","#66A61E", "#D95F02", "#E6AB02"))+
  labs(title = "EC of Moraxella",
       x = NULL,
       y = "log10 estimated concentration (pg/ul)"
  ) +
  theme_classic() +
  theme(axis.text.x = element_text( size=15),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 15),
        title = element_text(size = 15),
        axis.text.y = element_text(size=12), 
        legend.text =element_text(size = 12),
        legend.position = "none")

haemophilus<-ggplot(EC_full, aes(x=sample_type_time, y=Haemophilus_log, color=sample_type_time)) + 
  geom_violin()+
  geom_jitter(width = 0.2)+
  stat_summary(fun=mean, 
               geom="point", color="darkblue")+
  stat_compare_means(comparisons = list(c("NF_T0", "NF_T2"),c("OT1_T0", "OT1_T2")))+
  scale_x_discrete(labels=c( "T0 NF \n n=54", "T2 NF\n n=49",
                             "T0 MEF\n n=56", "T2 MEF\n n=5"))+
  scale_color_manual(values = c("#1B9E77","#66A61E", "#D95F02", "#E6AB02"))+
  labs(title = "EC of Haemophilus",
       x = NULL,
       y = "log10 estimated concentration (pg/ul)"
  ) +
  theme_classic() +
  theme(axis.text.x = element_text( size=15),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 15),
        title = element_text(size = 15),
        axis.text.y = element_text(size=12), 
        legend.text =element_text(size = 12),
        legend.position = "none")

stepto<-ggplot(EC_full, aes(x=sample_type_time, y=Streptococcus_log, color=sample_type_time)) + 
  geom_violin()+
  geom_jitter(width = 0.2)+
  stat_summary(fun=mean, 
               geom="point", color="darkblue")+
  stat_compare_means(comparisons = list(c("NF_T0", "NF_T2"),c("OT1_T0", "OT1_T2")))+
  scale_x_discrete(labels=c( "T0 NF \n n=54", "T2 NF\n n=49",
                             "T0 MEF\n n=56", "T2 MEF\n n=5"))+
  scale_color_manual(values = c("#1B9E77","#66A61E", "#D95F02", "#E6AB02"))+
  labs(title = "EC of Streptococcus",
       x = NULL,
       y = "log10 estimated concentration (pg/ul)"
  ) +
  theme_classic() +
  theme(axis.text.x = element_text( size=15),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 15),
        title = element_text(size = 15),
        axis.text.y = element_text(size=12), 
        legend.text =element_text(size = 12),
        legend.position = "none")

turicella<-ggplot(EC_full, aes(x=sample_type_time, y=Turicella_log, color=sample_type_time)) + 
  geom_violin()+
  geom_jitter(width = 0.2)+
  stat_summary(fun=mean, 
               geom="point", color="darkblue")+
  stat_compare_means(comparisons = list(c("NF_T0", "NF_T2"),c("OT1_T0", "OT1_T2")))+
  scale_x_discrete(labels=c( "T0 NF \n n=54", "T2 NF\n n=49",
                             "T0 MEF\n n=56", "T2 MEF\n n=5"))+
  scale_color_manual(values = c("#1B9E77","#66A61E", "#D95F02", "#E6AB02"))+
  labs(title = "EC of Turicella",
       x = NULL,
       y = "log10 estimated concentration (pg/ul)"
  ) +
  theme_classic() +
  theme(axis.text.x = element_text( size=15),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 15),
        title = element_text(size = 15),
        axis.text.y = element_text(size=12), 
        legend.text =element_text(size = 12),
        legend.position = "none")

other<-ggplot(EC_full, aes(x=sample_type_time, y=others_log, color=sample_type_time)) + 
  geom_violin()+
  geom_jitter(width = 0.2)+
  stat_summary(fun=mean, 
               geom="point", color="darkblue")+
  stat_compare_means(comparisons = list(c("NF_T0", "NF_T2"),c("OT1_T0", "OT1_T2")))+
  scale_x_discrete(labels=c( "T0 NF \n n=54", "T2 NF\n n=49",
                             "T0 MEF\n n=56", "T2 MEF\n n=5"))+
  scale_color_manual(values = c("#1B9E77","#66A61E", "#D95F02", "#E6AB02"))+
  labs(title = "EC of other bacteria",
       x = NULL,
       y = "log10 estimated concentration (pg/ul)"
  ) +
  theme_classic() +
  theme(axis.text.x = element_text( size=15),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 15),
        title = element_text(size = 15),
        axis.text.y = element_text(size=12), 
        legend.text =element_text(size = 12),
        legend.position = "none")

(symbions+moraxella+haemophilus)/(stepto+turicella+other)


#####ec not transformed####
symbions.2<-ggplot(EC_full, aes(x=sample_type_time, y=Symbions, color=sample_type_time)) + 
  geom_violin()+
  geom_jitter(width = 0.2)+
  stat_summary(fun=mean, 
               geom="point", color="darkblue")+
  stat_compare_means(comparisons = list(c("NF_T0", "NF_T2"),c("OT1_T0", "OT1_T2")))+
  scale_x_discrete(labels=c( "T0 NF \n n=54", "T2 NF\n n=49",
                             "T0 MEF\n n=56", "T2 MEF\n n=5"))+
  scale_color_manual(values = c("#1B9E77","#66A61E", "#D95F02", "#E6AB02"))+
  labs(title = "EC of symbionts",
       x = NULL,
       y = "Estimated concentration (pg/ul)"
  ) +
  theme_classic() +
  theme(axis.text.x = element_text( size=15),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 15),
        title = element_text(size = 15),
        axis.text.y = element_text(size=12), 
        legend.text =element_text(size = 12),
        legend.position = "none")

moraxella.2<-ggplot(EC_full, aes(x=sample_type_time, y=Moraxella, color=sample_type_time)) + 
  geom_violin()+
  geom_jitter(width = 0.2)+
  stat_summary(fun=mean, 
               geom="point", color="darkblue")+
  stat_compare_means(comparisons = list(c("NF_T0", "NF_T2"),c("OT1_T0", "OT1_T2")))+
  scale_x_discrete(labels=c( "T0 NF \n n=54", "T2 NF\n n=49",
                             "T0 MEF\n n=56", "T2 MEF\n n=5"))+
  scale_color_manual(values = c("#1B9E77","#66A61E", "#D95F02", "#E6AB02"))+
  labs(title = "EC of Moraxella",
       x = NULL,
       y = "Estimated concentration (pg/ul)"
  ) +
  theme_classic() +
  theme(axis.text.x = element_text( size=15),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 15),
        title = element_text(size = 15),
        axis.text.y = element_text(size=12), 
        legend.text =element_text(size = 12),
        legend.position = "none")

haemophilus.2<-ggplot(EC_full, aes(x=sample_type_time, y=Haemophilus, color=sample_type_time)) + 
  geom_violin()+
  geom_jitter(width = 0.2)+
  stat_summary(fun=mean, 
               geom="point", color="darkblue")+
  stat_compare_means(comparisons = list(c("NF_T0", "NF_T2"),c("OT1_T0", "OT1_T2")))+
  scale_x_discrete(labels=c( "T0 NF \n n=54", "T2 NF\n n=49",
                             "T0 MEF\n n=56", "T2 MEF\n n=5"))+
  scale_color_manual(values = c("#1B9E77","#66A61E", "#D95F02", "#E6AB02"))+
  labs(title = "EC of Haemophilus",
       x = NULL,
       y = "Estimated concentration (pg/ul)"
  ) +
  theme_classic() +
  theme(axis.text.x = element_text( size=15),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 15),
        title = element_text(size = 15),
        axis.text.y = element_text(size=12), 
        legend.text =element_text(size = 12),
        legend.position = "none")

stepto.2<-ggplot(EC_full, aes(x=sample_type_time, y=Streptococcus, color=sample_type_time)) + 
  geom_violin()+
  geom_jitter(width = 0.2)+
  stat_summary(fun=mean, 
               geom="point", color="darkblue")+
  stat_compare_means(comparisons = list(c("NF_T0", "NF_T2"),c("OT1_T0", "OT1_T2")))+
  scale_x_discrete(labels=c( "T0 NF \n n=54", "T2 NF\n n=49",
                             "T0 MEF\n n=56", "T2 MEF\n n=5"))+
  scale_color_manual(values = c("#1B9E77","#66A61E", "#D95F02", "#E6AB02"))+
  labs(title = "EC of Streptococcus",
       x = NULL,
       y = "Estimated concentration (pg/ul)"
  ) +
  theme_classic() +
  theme(axis.text.x = element_text( size=15),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 15),
        title = element_text(size = 15),
        axis.text.y = element_text(size=12), 
        legend.text =element_text(size = 12),
        legend.position = "none")

turicella.2<-ggplot(EC_full, aes(x=sample_type_time, y=Turicella, color=sample_type_time)) + 
  geom_violin()+
  geom_jitter(width = 0.2)+
  stat_summary(fun=mean, 
               geom="point", color="darkblue")+
  stat_compare_means(comparisons = list(c("NF_T0", "NF_T2"),c("OT1_T0", "OT1_T2")))+
  scale_x_discrete(labels=c( "T0 NF \n n=54", "T2 NF\n n=49",
                             "T0 MEF\n n=56", "T2 MEF\n n=5"))+
  scale_color_manual(values = c("#1B9E77","#66A61E", "#D95F02", "#E6AB02"))+
  labs(title = "EC of Turicella",
       x = NULL,
       y = "Estimated concentration (pg/ul)"
  ) +
  theme_classic() +
  theme(axis.text.x = element_text( size=15),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 15),
        title = element_text(size = 15),
        axis.text.y = element_text(size=12), 
        legend.text =element_text(size = 12),
        legend.position = "none")

other.2<-ggplot(EC_full, aes(x=sample_type_time, y=others, color=sample_type_time)) + 
  geom_violin()+
  geom_jitter(width = 0.2)+
  stat_summary(fun=mean, 
               geom="point", color="darkblue")+
  stat_compare_means(comparisons = list(c("NF_T0", "NF_T2"),c("OT1_T0", "OT1_T2")))+
  scale_x_discrete(labels=c( "T0 NF \n n=54", "T2 NF\n n=49",
                             "T0 MEF\n n=56", "T2 MEF\n n=5"))+
  scale_color_manual(values = c("#1B9E77","#66A61E", "#D95F02", "#E6AB02"))+
  labs(title = "EC of other bacteria",
       x = NULL,
       y = "Estimated concentration (pg/ul)"
  ) +
  theme_classic() +
  theme(axis.text.x = element_text( size=15),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 15),
        title = element_text(size = 15),
        axis.text.y = element_text(size=12), 
        legend.text =element_text(size = 12),
        legend.position = "none")

(symbions.2+moraxella.2+haemophilus.2)/(stepto.2+turicella.2+other.2)

#####high bacterial loads ec#####
EC_full_high<-EC_full
EC_full_high$qpcr_pgul<-as.numeric(EC_full_high$qpcr_pgul)
EC_full_high$log_bacterial_load<-log10(EC_full_high$qpcr_pgul)


EC_full_high%>%tabyl(sample_type_time)

symbions.h<-ggplot(EC_full_high, aes(x=sample_type_time, y=Symbions_log, color=sample_type_time)) + 
  geom_violin()+
  geom_jitter(width = 0.2)+
  stat_summary(fun=mean, 
               geom="point", color="darkblue")+
  stat_compare_means(comparisons = list(c("NF_T0", "NF_T2"),c("OT1_T0", "OT1_T2")))+
  scale_x_discrete(labels=c( "T0 NF \n n=38", "T2 NF\n n=33",
                             "T0 MEF\n n=49", "T2 MEF\n n=5"))+
  scale_color_manual(values = c("#1B9E77","#66A61E", "#D95F02", "#E6AB02"))+
  labs(title = "EC of symbionts",
       x = NULL,
       y = "log10 estimated concentration (pg/ul)"
  ) +
  theme_classic() +
  theme(axis.text.x = element_text( size=15),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 15),
        title = element_text(size = 15),
        axis.text.y = element_text(size=12), 
        legend.text =element_text(size = 12),
        legend.position = "none")

moraxella.h<-ggplot(EC_full_high, aes(x=sample_type_time, y=Moraxella_log, color=sample_type_time)) + 
  geom_violin()+
  geom_jitter(width = 0.2)+
  stat_summary(fun=mean, 
               geom="point", color="darkblue")+
  stat_compare_means(comparisons = list(c("NF_T0", "NF_T2"),c("OT1_T0", "OT1_T2")))+
  scale_x_discrete(labels=c( "T0 NF \n n=38", "T2 NF\n n=33",
                             "T0 MEF\n n=49", "T2 MEF\n n=5"))+
  scale_color_manual(values = c("#1B9E77","#66A61E", "#D95F02", "#E6AB02"))+
  labs(title = "EC of Moraxella",
       x = NULL,
       y = "log10 estimated concentration (pg/ul)"
  ) +
  theme_classic() +
  theme(axis.text.x = element_text( size=15),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 15),
        title = element_text(size = 15),
        axis.text.y = element_text(size=12), 
        legend.text =element_text(size = 12),
        legend.position = "none")

haemophilus.h<-ggplot(EC_full_high, aes(x=sample_type_time, y=Haemophilus_log, color=sample_type_time)) + 
  geom_violin()+
  geom_jitter(width = 0.2)+
  stat_summary(fun=mean, 
               geom="point", color="darkblue")+
  stat_compare_means(comparisons = list(c("NF_T0", "NF_T2"),c("OT1_T0", "OT1_T2")))+
  scale_x_discrete(labels=c( "T0 NF \n n=38", "T2 NF\n n=33",
                             "T0 MEF\n n=49", "T2 MEF\n n=5"))+
  scale_color_manual(values = c("#1B9E77","#66A61E", "#D95F02", "#E6AB02"))+
  labs(title = "EC of Haemophilus",
       x = NULL,
       y = "log10 estimated concentration (pg/ul)"
  ) +
  theme_classic() +
  theme(axis.text.x = element_text( size=15),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 15),
        title = element_text(size = 15),
        axis.text.y = element_text(size=12), 
        legend.text =element_text(size = 12),
        legend.position = "none")

stepto.h<-ggplot(EC_full_high, aes(x=sample_type_time, y=Streptococcus_log, color=sample_type_time)) + 
  geom_violin()+
  geom_jitter(width = 0.2)+
  stat_summary(fun=mean, 
               geom="point", color="darkblue")+
  stat_compare_means(comparisons = list(c("NF_T0", "NF_T2"),c("OT1_T0", "OT1_T2")))+
  scale_x_discrete(labels=c( "T0 NF \n n=38", "T2 NF\n n=33",
                             "T0 MEF\n n=49", "T2 MEF\n n=5"))+
  scale_color_manual(values = c("#1B9E77","#66A61E", "#D95F02", "#E6AB02"))+
  labs(title = "EC of Streptococcus",
       x = NULL,
       y = "log10 estimated concentration (pg/ul)"
  ) +
  theme_classic() +
  theme(axis.text.x = element_text( size=15),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 15),
        title = element_text(size = 15),
        axis.text.y = element_text(size=12), 
        legend.text =element_text(size = 12),
        legend.position = "none")

turicella.h<-ggplot(EC_full_high, aes(x=sample_type_time, y=Turicella_log, color=sample_type_time)) + 
  geom_violin()+
  geom_jitter(width = 0.2)+
  stat_summary(fun=mean, 
               geom="point", color="darkblue")+
  stat_compare_means(comparisons = list(c("NF_T0", "NF_T2"),c("OT1_T0", "OT1_T2")))+
  scale_x_discrete(labels=c( "T0 NF \n n=38", "T2 NF\n n=33",
                             "T0 MEF\n n=49", "T2 MEF\n n=5"))+
  scale_color_manual(values = c("#1B9E77","#66A61E", "#D95F02", "#E6AB02"))+
  labs(title = "EC of Turicella",
       x = NULL,
       y = "log10 estimated concentration (pg/ul)"
  ) +
  theme_classic() +
  theme(axis.text.x = element_text( size=15),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 15),
        title = element_text(size = 15),
        axis.text.y = element_text(size=12), 
        legend.text =element_text(size = 12),
        legend.position = "none")

other.h<-ggplot(EC_full_high, aes(x=sample_type_time, y=others_log, color=sample_type_time)) + 
  geom_violin()+
  geom_jitter(width = 0.2)+
  stat_summary(fun=mean, 
               geom="point", color="darkblue")+
  stat_compare_means(comparisons = list(c("NF_T0", "NF_T2"),c("OT1_T0", "OT1_T2")))+
  scale_x_discrete(labels=c( "T0 NF \n n=38", "T2 NF\n n=33",
                             "T0 MEF\n n=49", "T2 MEF\n n=5"))+
  scale_color_manual(values = c("#1B9E77","#66A61E", "#D95F02", "#E6AB02"))+
  labs(title = "EC of other bacteria",
       x = NULL,
       y = "log10 estimated concentration (pg/ul)"
  ) +
  theme_classic() +
  theme(axis.text.x = element_text( size=15),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 15),
        title = element_text(size = 15),
        axis.text.y = element_text(size=12), 
        legend.text =element_text(size = 12),
        legend.position = "none")

(symbions.h+moraxella.h+haemophilus.h)/(stepto.h+turicella.h+other.h)

##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
####Linear Regression####
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
EC_full_NF <- EC_full %>%
  filter(sample_type == "NF")


#baseline vs. oral or topical 
symbionts_model<-lm(Symbions_log~sample_intervention, data=EC_full_NF)
summary(symbionts_model)
confint(symbionts_model, level=0.95)
tbl_regression(symbionts_model, exponentiate = FALSE, intercept = TRUE)

moraxella_model<-lm(Moraxella_log~sample_intervention, data=EC_full_NF)
summary(moraxella_model)
confint(moraxella_model, level=0.95)
tbl_regression(moraxella_model, exponentiate = FALSE, intercept = TRUE)

haem_model<-lm(Haemophilus_log~sample_intervention, data=EC_full_NF)
summary(haem_model)
confint(haem_model, level=0.95)
tbl_regression(haem_model, exponentiate = FALSE, intercept = TRUE)

strep_model<-lm(Streptococcus_log~sample_intervention, data=EC_full_NF)
summary(strep_model)
confint(strep_model, level=0.95)
tbl_regression(strep_model, exponentiate = FALSE, intercept = TRUE)

other_model<-lm(others_log~sample_intervention, data=EC_full_NF)
summary(other_model)
confint(other_model, level=0.95)
tbl_regression(other_model, exponentiate = FALSE, intercept = TRUE)

#topical vs. oral
EC_full_NF_T2 <- EC_full_NF %>%
  filter(sample_timepoint == "T2")

symbionts_model<-lm(Symbions_log~sample_intervention, data=EC_full_NF_T2)
summary(symbionts_model)
confint(symbionts_model, level=0.95)
tbl_regression(symbionts_model, exponentiate = FALSE, intercept = TRUE)

moraxella_model<-lm(Moraxella_log~sample_intervention, data=EC_full_NF_T2)
summary(moraxella_model)
confint(moraxella_model, level=0.95)
tbl_regression(moraxella_model, exponentiate = FALSE, intercept = TRUE)

haem_model<-lm(Haemophilus_log~sample_intervention, data=EC_full_NF_T2)
summary(haem_model)
confint(haem_model, level=0.95)
tbl_regression(haem_model, exponentiate = FALSE, intercept = TRUE)

strep_model<-lm(Streptococcus_log~sample_intervention, data=EC_full_NF_T2)
summary(strep_model)
confint(strep_model, level=0.95)
tbl_regression(strep_model, exponentiate = FALSE, intercept = TRUE)

other_model<-lm(others_log~sample_intervention, data=EC_full_NF_T2)
summary(other_model)
confint(other_model, level=0.95)
tbl_regression(other_model, exponentiate = FALSE, intercept = TRUE)

##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
####Paired Analysis ####
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
library(lme4)
library(lmerTest)

EC_full_NF%>%tabyl(subject_number)
EC_full_NF_paired<-EC_full_NF%>%
  filter(subject_number != 1)
EC_full_NF_paired<-EC_full_NF_paired%>%
  filter(subject_number != 12)
EC_full_NF_paired<-EC_full_NF_paired%>%
  filter(subject_number != 17)
EC_full_NF_paired<-EC_full_NF_paired%>%
  filter(subject_number != 26)
EC_full_NF_paired<-EC_full_NF_paired%>%
  filter(subject_number != 45)



##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
####Spaghetti plots ####
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
df_long_NF <- EC_full_NF%>% pivot_longer(
  cols = Symbions:others)
df_long_NF$log_bacterial_load<-log10(df_long_NF$qpcr_pgul)


overall<-ggplot(df_long_NF, aes(x = sample_timepoint, y = log_bacterial_load, group = subject_number)) +
  geom_line(aes(color = as.factor(subject_number))) +  # Lines connecting the time points
  geom_point() +  # Points at each time point
  labs(x = "Timepoint", y = "log10 bacterial load", color = "Participant",
       title = "Total bacterial load") +
  scale_x_discrete(expand = c(0.1, 0.1)) +
  theme_classic() +
  theme(legend.position = "none")

spag_sym<-ggplot(df_long_NF, aes(x = sample_timepoint, y = Symbions_log, group = subject_number)) +
  geom_line(aes(color = as.factor(subject_number))) +  # Lines connecting the time points
  geom_point() +  # Points at each time point
  scale_x_discrete(expand = c(0.1, 0.1)) +
  labs(x = "Timepoint", y = "log10 EC", color = "Participant", 
       title = "EC Symbionts") +
  theme_classic() +
  theme(legend.position = "none")

spag_mor<-ggplot(df_long_NF, aes(x = sample_timepoint, y = Moraxella_log, group = subject_number)) +
  geom_line(aes(color = as.factor(subject_number))) +  # Lines connecting the time points
  geom_point() + 
  scale_x_discrete(expand = c(0.1, 0.1)) +
  labs(x = "Timepoint", y = "log10 EC", color = "Participant", 
       title = "EC Moraxella") +
  theme_classic() +
  theme(legend.position = "none")

spag_haem<-ggplot(df_long_NF, aes(x = sample_timepoint, y = Haemophilus_log, group = subject_number)) +
  geom_line(aes(color = as.factor(subject_number))) +  # Lines connecting the time points
  geom_point() + 
  scale_x_discrete(expand = c(0.1, 0.1)) +
  labs(x = "Timepoint", y = "log10 EC", color = "Participant", 
       title = "EC Haemophilus") +
  theme_classic() +
  theme(legend.position = "none")

spag_strep<-ggplot(df_long_NF, aes(x = sample_timepoint, y = Streptococcus_log, group = subject_number)) +
  geom_line(aes(color = as.factor(subject_number))) +  # Lines connecting the time points
  geom_point() +  
  scale_x_discrete(expand = c(0.1, 0.1)) +
  labs(x = "Timepoint", y = "log10 EC", color = "Participant", 
       title = "EC Streptococcus") +
  theme_classic() +
  theme(legend.position = "none")

spag_other<-ggplot(df_long_NF, aes(x = sample_timepoint, y = others_log, group = subject_number)) +
  geom_line(aes(color = as.factor(subject_number))) +  # Lines connecting the time points
  geom_point() + 
  scale_x_discrete(expand = c(0.1, 0.1)) +
  labs(x = "Timepoint", y = "log10 EC", color = "Participant", 
       title = "EC Other bacteria") +
  theme_classic() +
  theme(legend.position = "none")

(overall+spag_sym+spag_mor)/(spag_haem+spag_strep+spag_other)

######high bacterial load####
df_long_NF_h<-df_long_NF

ggplot(df_long_NF_h, aes(x = sample_timepoint, y = Symbions_log, group = subject_number)) +
  geom_line(aes(color = as.factor(subject_number))) +  # Lines connecting the time points
  geom_point() +  # Points at each time point
  stat_summary(aes(group = 1), geom = "point", fun.y = mean,
               size = 3, color="red")+
  labs(x = "Timepoint", y = "log10 EC", color = "Participant", 
       title = "EC Symbionts") +
  theme_classic() +
  theme(legend.position = "none")

ggplot(df_long_NF_h, aes(x = sample_timepoint, y = Moraxella_log, group = subject_number)) +
  geom_line(aes(color = as.factor(subject_number))) +  # Lines connecting the time points
  geom_point() +  # Points at each time point
  labs(x = "Timepoint", y = "log10 EC", color = "Participant", 
       title = "EC Moraxella") +
  theme_classic() +
  theme(legend.position = "none")

ggplot(df_long_NF_h, aes(x = sample_timepoint, y = Haemophilus_log, group = subject_number)) +
  geom_line(aes(color = as.factor(subject_number))) +  # Lines connecting the time points
  geom_point() +  # Points at each time point
  labs(x = "Timepoint", y = "log10 EC", color = "Participant", 
       title = "EC Haemophilus") +
  theme_classic() +
  theme(legend.position = "none")

ggplot(df_long_NF_h, aes(x = sample_timepoint, y = Streptococcus_log, group = subject_number)) +
  geom_line(aes(color = as.factor(subject_number))) +  # Lines connecting the time points
  geom_point() +  # Points at each time point
  labs(x = "Timepoint", y = "log10 EC", color = "Participant", 
       title = "EC Streptococcus") +
  theme_classic() +
  theme(legend.position = "none")

ggplot(df_long_NF_h, aes(x = sample_timepoint, y = others_log, group = subject_number)) +
  geom_line(aes(color = as.factor(subject_number))) +  # Lines connecting the time points
  geom_point() +  # Points at each time point
  labs(x = "Timepoint", y = "log10 EC", color = "Participant", 
       title = "EC Other bacteria") +
  theme_classic() +
  theme(legend.position = "none")


######treatment high bacterial load####
df_long_NF_h<-df_long_NF
df_long_NF_h$RAND_BLIND


overall.h<-ggplot(df_long_NF_h, aes(x = sample_timepoint, y = log_bacterial_load, group = subject_number)) +
  geom_line(aes(color =RAND_BLIND )) +  # Lines connecting the time points
  geom_point() +  # Points at each time point
  stat_summary(aes(group = 1), geom = "point", fun.y = mean,
               size = 3, color="red")+
  scale_color_bmj()+
  scale_x_discrete(expand = c(0.1, 0.1)) +
  labs(x = "Timepoint", y = "log10 bacterial load", color = "Participant",
       title = "Total bacterial load") +
  theme_classic() +
  theme(legend.position = "none")

sym.h<-ggplot(df_long_NF_h, aes(x = sample_timepoint, y = Symbions_log, group = subject_number)) +
  geom_line(aes(color =RAND_BLIND )) +  # Lines connecting the time points
  geom_point() +  # Points at each time point
  stat_summary(aes(group = 1), geom = "point", fun.y = mean,
               size = 3, color="red")+
  scale_color_bmj()+
  scale_x_discrete(expand = c(0.1, 0.1)) +
  labs(x = "Timepoint", y = "log10 EC", color = "Participant", 
       title = "EC Symbionts") +
  theme_classic() +
  theme(legend.position = "none")

mor.h<-ggplot(df_long_NF_h, aes(x = sample_timepoint, y = Moraxella_log, group = subject_number)) +
  geom_line(aes(color =RAND_BLIND )) +  # Lines connecting the time points
  geom_point() +  # Points at each time point
  stat_summary(aes(group = 1), geom = "point", fun.y = mean,
               size = 3, color="red")+
  scale_color_bmj()+
  scale_x_discrete(expand = c(0.1, 0.1)) +
  labs(x = "Timepoint", y = "log10 EC", color = "Participant", 
       title = "EC Moraxella") +
  theme_classic() +
  theme(legend.position = "right")

hae.h<-ggplot(df_long_NF_h, aes(x = sample_timepoint, y = Haemophilus_log, group = subject_number)) +
  geom_line(aes(color =RAND_BLIND )) +  # Lines connecting the time points
  geom_point() +  # Points at each time point
  stat_summary(aes(group = 1), geom = "point", fun.y = mean,
               size = 3, color="red")+
  scale_color_bmj()+
  scale_x_discrete(expand = c(0.1, 0.1)) +
  labs(x = "Timepoint", y = "log10 EC", color = "Participant", 
       title = "EC Haemophilus") +
  theme_classic() +
  theme(legend.position = "none")

strep.h<-ggplot(df_long_NF_h, aes(x = sample_timepoint, y = Streptococcus_log, group = subject_number)) +
  geom_line(aes(color =RAND_BLIND )) +  # Lines connecting the time points
  geom_point() +  # Points at each time point
  stat_summary(aes(group = 1), geom = "point", fun.y = mean,
               size = 3, color="red")+
  scale_color_bmj()+
  scale_x_discrete(expand = c(0.1, 0.1)) +
  labs(x = "Timepoint", y = "log10 EC", color = "Participant", 
       title = "EC Streptococcus") +
  theme_classic() +
  theme(legend.position = "none")

other.h<-ggplot(df_long_NF_h, aes(x = sample_timepoint, y = others_log, group = subject_number)) +
  geom_line(aes(color =RAND_BLIND )) +  # Lines connecting the time points
  geom_point() +  # Points at each time point
  stat_summary(aes(group = 1), geom = "point", fun.y = mean,
               size = 3, color="red")+
  scale_color_bmj()+
  scale_x_discrete(expand = c(0.1, 0.1)) +
  labs(x = "Timepoint", y = "log10 EC", color = "Participant", 
       title = "EC Other bacteria") +
  theme_classic() +
  theme(legend.position = "right")

(overall.h + sym.h +mor.h)/(hae.h+strep.h+other.h)


######facet treatment high bacterial load####
df_long_NF_h<-df_long_NF
df_long_NF_h$RAND_BLIND


overall.h<-ggplot(df_long_NF_h, aes(x = sample_timepoint, y = log_bacterial_load, group = subject_number)) +
  geom_line(aes(color =RAND_BLIND )) +  # Lines connecting the time points
  geom_point() +  # Points at each time point
  stat_summary(aes(group = 1), geom = "point", fun.y = mean,
               size = 3, color="red")+
  scale_color_bmj()+
  scale_x_discrete(expand = c(0.1, 0.1)) +
  labs(x = "Timepoint", y = "log10 bacterial load", color = "Participant",
       title = "Total bacterial load") +
  theme_classic() +
  theme(legend.position = "none")+ facet_grid(. ~ RAND_BLIND)

sym.h<-ggplot(df_long_NF_h, aes(x = sample_timepoint, y = Symbions_log, group = subject_number)) +
  geom_line(aes(color =RAND_BLIND )) +  # Lines connecting the time points
  geom_point() +  # Points at each time point
  stat_summary(aes(group = 1), geom = "point", fun.y = mean,
               size = 3, color="red")+
  scale_color_bmj()+
  scale_x_discrete(expand = c(0.1, 0.1)) +
  labs(x = "Timepoint", y = "log10 EC", color = "Participant", 
       title = "EC Symbionts") +
  theme_classic() +
  theme(legend.position = "none")+ facet_grid(. ~ RAND_BLIND)

mor.h<-ggplot(df_long_NF_h, aes(x = sample_timepoint, y = Moraxella_log, group = subject_number)) +
  geom_line(aes(color =RAND_BLIND )) +  # Lines connecting the time points
  geom_point() +  # Points at each time point
  stat_summary(aes(group = 1), geom = "point", fun.y = mean,
               size = 3, color="red")+
  scale_color_bmj()+
  scale_x_discrete(expand = c(0.1, 0.1)) +
  labs(x = "Timepoint", y = "log10 EC", color = "Participant", 
       title = "EC Moraxella") +
  theme_classic() +
  theme(legend.position = "none")+ facet_grid(. ~ RAND_BLIND)

hae.h<-ggplot(df_long_NF_h, aes(x = sample_timepoint, y = Haemophilus_log, group = subject_number)) +
  geom_line(aes(color =RAND_BLIND )) +  # Lines connecting the time points
  geom_point() +  # Points at each time point
  stat_summary(aes(group = 1), geom = "point", fun.y = mean,
               size = 3, color="red")+
  scale_color_bmj()+
  scale_x_discrete(expand = c(0.1, 0.1)) +
  labs(x = "Timepoint", y = "log10 EC", color = "Participant", 
       title = "EC Haemophilus") +
  theme_classic() +
  theme(legend.position = "none")+ facet_grid(. ~ RAND_BLIND)

strep.h<-ggplot(df_long_NF_h, aes(x = sample_timepoint, y = Streptococcus_log, group = subject_number)) +
  geom_line(aes(color =RAND_BLIND )) +  # Lines connecting the time points
  geom_point() +  # Points at each time point
  stat_summary(aes(group = 1), geom = "point", fun.y = mean,
               size = 3, color="red")+
  scale_color_bmj()+
  scale_x_discrete(expand = c(0.1, 0.1)) +
  labs(x = "Timepoint", y = "log10 EC", color = "Participant", 
       title = "EC Streptococcus") +
  theme_classic() +
  theme(legend.position = "none")+ facet_grid(. ~ RAND_BLIND)

other.h<-ggplot(df_long_NF_h, aes(x = sample_timepoint, y = others_log, group = subject_number)) +
  geom_line(aes(color =RAND_BLIND )) +  # Lines connecting the time points
  geom_point() +  # Points at each time point
  stat_summary(aes(group = 1), geom = "point", fun.y = mean,
               size = 3, color="red")+
  scale_color_bmj()+
  scale_x_discrete(expand = c(0.1, 0.1)) +
  labs(x = "Timepoint", y = "log10 EC", color = "Participant", 
       title = "EC Other bacteria") +
  theme_classic() +
  theme(legend.position = "none")+ facet_grid(. ~ RAND_BLIND)

(overall.h + sym.h +mor.h)/(hae.h+strep.h+other.h)

