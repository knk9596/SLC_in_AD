rm(list = ls())

####DEGs
require(limma)
require(Biobase)
require(ggplot2)
require(ggrepel)
require(WGCNA)

require(GOtest)

library(devtools)
require(dplyr)

## Path to filtered RNA-seq data
dir <- "/sc/arion/projects/zhangb03a/abbey/Data/ROSMAP/Mathys/QC/Filtered/"
## Path to formatted & recoded metadata
meta <- "/sc/arion/projects/zhangb03a/abbey/Data/ROSMAP/Mathys/QC/Mathys.metadata.recoded.RData"
# DEGs_Mathys
DEG_path <- "/sc/arion/projects/zhangb03a/abbey/Data/ROSMAP/Mathys/DEGs/"
# Load all DEGs from combined file
all_DEGs <- read.delim("/sc/arion/projects/zhangb03a/zhaoy14/pseudobulk/total_genes.tsv", header = TRUE, sep = "\t")  # update path if needed

####read the substrate info
library(readxl)
anno_dir<-'/sc/arion/projects/zhangb03a/zhaoy14'
anno<-read_excel(paste0(anno_dir,"/Dataset EV2.xlsx"), sheet = 1)
chemical_entity<-anno[,c('gene symbol','substrate name')]
colnames(chemical_entity)<- c('HGNC_symbol','ChEBI_term')

anno_dir<-'/sc/arion/projects/zhangb03a/zhaoy14/SLC_substrate_classification.csv'
SLC_gene<-read.csv(paste0(anno_dir),header = FALSE)
colnames(SLC_gene) <- c('Symbol','Substrate_class','classcolor','classorder')
substrate_entity<-SLC_gene[,c('Symbol','Substrate_class')]

# output
out_dir <- "/sc/arion/projects/zhangb03a/zhaoy14/pseudobulk/substrate_SLC_DEG_enrich_0914/"
if(!file.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

#### Load metadata ####
load(meta)

# Grab list of all pseudobulk clusters
cluster <- unique(metadata$Celltype)

# Table to hold overlap/enrichment test results
all_tests <- data.frame(Cluster = character(), Modules = character(), Direction = character(),
                        Overlap.size = numeric(), Contrast.Size = numeric(), Modules.Size = numeric(), Background.Size = numeric(),
                        FE = numeric(), Pvalue = numeric(), P.adj = numeric(), Overlap.Items = character())


gene_total<-'/sc/arion/projects/zhangb03a/zhaoy14/pseudobulk/'

# Loop through clusters
for(i in 1:length(cluster)){
  
  print(cluster[i])
  
  out <- paste0(out_dir, cluster[i])
  if(!dir.exists(out)){dir.create(out, recursive = TRUE)}
  
  prefix <- cluster[i]
  
  DEGs <- all_DEGs[all_DEGs$Celltype == cluster[i], ]

  if(sum(DEGs$adj.P.Val < 0.05 & abs(DEGs$logFC) >= log2(1.1)) > 0){
    DEGs <- DEGs[DEGs$adj.P.Val < 0.05 & abs(DEGs$logFC) >= log2(1.1), ]
    print(paste0(format(nrow(DEGs), big.mark = ","), " AD-associated DEGs"))

    expression <- read.csv(paste0(dir, cluster[i], ".filtered.csv"), header = TRUE)
    universe <- unique(expression$X)
    
    overlap_hyper <- data.frame()
    for(trait in unique(DEGs$AD_variable)){
      trait_DEGs <- DEGs[DEGs$AD_variable == trait, ]
      for(contr in unique(trait_DEGs$Contrast)){
        subset_DEGs <- trait_DEGs[trait_DEGs$Contrast == contr & trait_DEGs$Symbol %in% universe, ]
        SLC_gene_filter <- substrate_entity[substrate_entity$Symbol %in% universe, ]
        
        if(nrow(subset_DEGs) > 1){
          subset_DEGs$Direction <- ifelse(subset_DEGs$logFC > 0, "Up", "Down")
          if(min(table(subset_DEGs$Direction)) > 1){
            fit_hyper <- GOtest(
              x = subset_DEGs[, c("Symbol", "Direction")],
              go = SLC_gene_filter,
              query.population = universe,
              background = "query",
              name.x = gsub("-", "vs", contr),
              name.go = "Substrate_class",
              method = "hypergeometric"
            )
            
            if(!inherits(fit_hyper, 'try-error') && nrow(fit_hyper) > 0){
              fit_hyper <- fit_hyper[fit_hyper$P.adj < 1, ]
              if(nrow(fit_hyper) > 0){
                tmp <- cbind(fit_hyper, trait = trait, contr = contr)
                colnames(tmp) <- colnames(overlap_hyper)  # in case overlap_hyper was initialized empty
                overlap_hyper <- rbind(overlap_hyper, tmp)
              }
            }
          }
        }
      }
    }
    
    # Save if results exist
    if(nrow(overlap_hyper) > 0){
      print(paste0("Found ", sum(overlap_hyper$P.adj < 0.05), " significantly enriched DEGs"))
      write.csv(overlap_hyper, paste0(out_dir, cluster[i], "Substrate_class.SLC_substrate_DEG_overlap.csv"), row.names = FALSE)
      all_tests <- rbind(all_tests, data.frame("Cluster" = cluster[i], overlap_hyper))
      write.csv(all_tests, paste0(out_dir, "/Substrate_class", 'total_', ".AD.DEGoverlap.csv"), row.names = FALSE)
    } else {
      print("Not enough DEGs to test")
    }
  } else {
    print("no significant DEGs for this cluster")
  }

}
