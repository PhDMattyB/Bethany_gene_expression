setwd('~/Parsons_Postdoc/SKR_Hybrid_Gene_expression/topGO_data/')
setwd('~/Parsons_Postdoc/SKR_Hybrid_Gene_expression')
library(tidyverse)
library(topGO)

topDiffGenes <- function(allScore) {
  return(allScore == '1') # adjust based on your p-value cutoff
}


stick_GO_df = read_tsv('~/Parsons_Postdoc/SKR_Hybrid_Gene_expression/GCF_964276395.1-RS_2025_12_gene_ontology.gaf')


# TopGO - AMB GEO DIVERGENCE ----------------------------------------------


# Divergence 12 degrees ---------------------------------------------------


div_12_genes = read_tsv("Brain_eco_div_12_genes.txt", 
                                col_names = c('Gene', 
                                              'Expression')) 

div_12_genelist = div_12_genes$Gene

geneID2GO = readMappings(file = "Stickleback_Gene_GO_Map.txt") 
all_genes_universe = names(geneID2GO)

all_genelist = rep(0, length(all_genes_universe))
names(all_genelist) = all_genes_universe
all_genelist[names(all_genelist) %in% div_12_genelist] <- 1
div_12_genelist <- as.factor(all_genelist)

div_12_GOdata_BP <- new("topGOdata",
                           ontology = 'BP',              # Choose "BP", "MF", or "CC"
                           allGenes = div_12_genelist,          # Named vector of genes
                           geneSelectionFun = topDiffGenes,
                           nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                           annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                           gene2GO = geneID2GO)

div_12_GOdata_MF <- new("topGOdata",
                           ontology = 'MF',              # Choose "BP", "MF", or "CC"
                           allGenes = div_12_genelist,          # Named vector of genes
                           geneSelectionFun = topDiffGenes,
                           nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                           annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                           gene2GO = geneID2GO)

div_12_GOdata_CC <- new("topGOdata",
                           ontology = 'CC',              # Choose "BP", "MF", or "CC"
                           allGenes = div_12_genelist,          # Named vector of genes
                           geneSelectionFun = topDiffGenes,
                           nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                           annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                           gene2GO = geneID2GO)

div_12_resultFisher_BP <- runTest(
  div_12_GOdata_BP,
  algorithm = "weight01",
  statistic = "fisher")

div_12_resultFisher_MF <- runTest(
  div_12_GOdata_MF,
  algorithm = "weight01",
  statistic = "fisher")

div_12_resultFisher_CC <- runTest(
  div_12_GOdata_CC,
  algorithm = "weight01",
  statistic = "fisher")

div_12_GO_BP <- GenTable(
  div_12_GOdata_BP,
  weight01Fisher = div_12_resultFisher_BP,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(div_12_resultFisher_BP)))

# Molecular Function
div_12_GO_MF <- GenTable(
  div_12_GOdata_MF,
  weight01Fisher = div_12_resultFisher_MF,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(div_12_resultFisher_MF)))

# Cellular Component
div_12_GO_CC <- GenTable(
  div_12_GOdata_CC,
  weight01Fisher = div_12_resultFisher_CC,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(div_12_resultFisher_CC)))


div_12_GO_BP = div_12_GO_BP %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05)

div_12_GO_MF = div_12_GO_MF %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) 

div_12_GO_CC = div_12_GO_CC %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05)

div_12_BP_GO_genes = genesInTerm(
  div_12_GOdata_BP,
  div_12_GO_BP$GO.ID
)

div_12_BP_GO_genes_sig <- lapply(
  div_12_BP_GO_genes,
  function(genes) dplyr::intersect(genes, div_12_genes$Gene))


div_12_MF_GO_genes = genesInTerm(
  div_12_GOdata_MF,
  div_12_GO_MF$GO.ID
)

div_12_MF_GO_genes_sig <- lapply(
  div_12_MF_GO_genes,
  function(genes) dplyr::intersect(genes, div_12_genes$Gene))


div_12_CC_GO_genes = genesInTerm(
  div_12_GOdata_CC,
  div_12_GO_CC$GO.ID
)

div_12_CC_GO_genes_sig <- lapply(
  div_12_CC_GO_genes,
  function(genes) dplyr::intersect(genes, div_12_genes$Gene))



# Divergence 18 degrees ---------------------------------------------------

div_18_genes = read_tsv("Brain_eco_div_18_genes.txt", 
                        col_names = c('Gene', 
                                      'Expression')) 

div_18_genelist = div_18_genes$Gene

geneID2GO = readMappings(file = "Stickleback_Gene_GO_Map.txt") 
all_genes_universe = names(geneID2GO)

all_genelist = rep(0, length(all_genes_universe))
names(all_genelist) = all_genes_universe
all_genelist[names(all_genelist) %in% div_18_genelist] <- 1
div_18_genelist <- as.factor(all_genelist)

div_18_GOdata_BP <- new("topGOdata",
                        ontology = 'BP',              # Choose "BP", "MF", or "CC"
                        allGenes = div_18_genelist,          # Named vector of genes
                        geneSelectionFun = topDiffGenes,
                        nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                        annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                        gene2GO = geneID2GO)

div_18_GOdata_MF <- new("topGOdata",
                        ontology = 'MF',              # Choose "BP", "MF", or "CC"
                        allGenes = div_18_genelist,          # Named vector of genes
                        geneSelectionFun = topDiffGenes,
                        nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                        annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                        gene2GO = geneID2GO)

div_18_GOdata_CC <- new("topGOdata",
                        ontology = 'CC',              # Choose "BP", "MF", or "CC"
                        allGenes = div_18_genelist,          # Named vector of genes
                        geneSelectionFun = topDiffGenes,
                        nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                        annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                        gene2GO = geneID2GO)

div_18_resultFisher_BP <- runTest(
  div_18_GOdata_BP,
  algorithm = "weight01",
  statistic = "fisher")

div_18_resultFisher_MF <- runTest(
  div_18_GOdata_MF,
  algorithm = "weight01",
  statistic = "fisher")

div_18_resultFisher_CC <- runTest(
  div_18_GOdata_CC,
  algorithm = "weight01",
  statistic = "fisher")

div_18_GO_BP <- GenTable(
  div_18_GOdata_BP,
  weight01Fisher = div_18_resultFisher_BP,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(div_18_resultFisher_BP)))

# Molecular Function
div_18_GO_MF <- GenTable(
  div_18_GOdata_MF,
  weight01Fisher = div_18_resultFisher_MF,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(div_18_resultFisher_MF)))

# Cellular Component
div_18_GO_CC <- GenTable(
  div_18_GOdata_CC,
  weight01Fisher = div_18_resultFisher_CC,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(div_18_resultFisher_CC)))


div_18_GO_BP = div_18_GO_BP %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05)

div_18_GO_MF = div_18_GO_MF %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) 

div_18_GO_CC = div_18_GO_CC %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05)

div_18_BP_GO_genes = genesInTerm(
  div_18_GOdata_BP,
  div_18_GO_BP$GO.ID
)

div_18_BP_GO_genes_sig <- lapply(
  div_18_BP_GO_genes,
  function(genes) dplyr::intersect(genes, div_18_genes$Gene))


div_18_MF_GO_genes = genesInTerm(
  div_18_GOdata_MF,
  div_18_GO_MF$GO.ID
)

div_18_MF_GO_genes_sig <- lapply(
  div_18_MF_GO_genes,
  function(genes) dplyr::intersect(genes, div_18_genes$Gene))


div_18_CC_GO_genes = genesInTerm(
  div_18_GOdata_CC,
  div_18_GO_CC$GO.ID
)

div_18_CC_GO_genes_sig <- lapply(
  div_18_CC_GO_genes,
  function(genes) dplyr::intersect(genes, div_18_genes$Gene))

# topGO plastic genes -----------------------------------------------------

# Ambient plasticity ------------------------------------------------------
amb_plast_uniq_genes = read_tsv("Ambient_plastic_unique_genes.txt", 
                                col_names = c('Gene', 
                                              'Expression')) 


amb_plast_genelist = amb_plast_uniq_genes$Gene

geneID2GO = readMappings(file = "Stickleback_Gene_GO_Map.txt") 
all_genes_universe = names(geneID2GO)

all_genelist = rep(0, length(all_genes_universe))
names(all_genelist) = all_genes_universe
all_genelist[names(all_genelist) %in% amb_plast_genelist] <- 1
amb_plast_genelist <- as.factor(all_genelist)

amb_plast_GOdata_BP <- new("topGOdata",
                           ontology = 'BP',              # Choose "BP", "MF", or "CC"
                           allGenes = amb_plast_genelist,          # Named vector of genes
                           geneSelectionFun = topDiffGenes,
                           nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                           annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                           gene2GO = geneID2GO)

amb_plast_GOdata_MF <- new("topGOdata",
                           ontology = 'MF',              # Choose "BP", "MF", or "CC"
                           allGenes = amb_plast_genelist,          # Named vector of genes
                           geneSelectionFun = topDiffGenes,
                           nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                           annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                           gene2GO = geneID2GO)

amb_plast_GOdata_CC <- new("topGOdata",
                           ontology = 'CC',              # Choose "BP", "MF", or "CC"
                           allGenes = amb_plast_genelist,          # Named vector of genes
                           geneSelectionFun = topDiffGenes,
                           nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                           annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                           gene2GO = geneID2GO)

amb_plast_resultFisher_BP <- runTest(
  amb_plast_GOdata_BP,
  algorithm = "weight01",
  statistic = "fisher")

amb_plast_resultFisher_MF <- runTest(
  amb_plast_GOdata_MF,
  algorithm = "weight01",
  statistic = "fisher")

amb_plast_resultFisher_CC <- runTest(
  amb_plast_GOdata_CC,
  algorithm = "weight01",
  statistic = "fisher")

amb_plast_GO_BP <- GenTable(
  amb_plast_GOdata_BP,
  weight01Fisher = amb_plast_resultFisher_BP,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(amb_plast_resultFisher_BP)))

# Molecular Function
amb_plast_GO_MF <- GenTable(
  amb_plast_GOdata_MF,
  weight01Fisher = amb_plast_resultFisher_MF,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(amb_plast_resultFisher_MF)))

# Cellular Component
amb_plast_GO_CC <- GenTable(
  amb_plast_GOdata_CC,
  weight01Fisher = amb_plast_resultFisher_CC,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(amb_plast_resultFisher_CC)))


amb_plast_GO_BP = amb_plast_GO_BP %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05)

amb_plast_GO_MF = amb_plast_GO_MF %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) 

amb_plast_GO_CC = amb_plast_GO_CC %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05)

amb_plast_BP_GO_genes = genesInTerm(
  amb_plast_GOdata_BP,
  amb_plast_GO_BP$GO.ID
)

amb_plast_BP_GO_genes_sig <- lapply(
  amb_plast_BP_GO_genes,
  function(genes) intersect(genes, amb_plast_uniq_genes$Gene))


amb_plast_MF_GO_genes = genesInTerm(
  amb_plast_GOdata_MF,
  amb_plast_GO_MF$GO.ID
)

amb_plast_MF_GO_genes_sig <- lapply(
  amb_plast_MF_GO_genes,
  function(genes) intersect(genes, amb_plast_uniq_genes$Gene))


amb_plast_CC_GO_genes = genesInTerm(
  amb_plast_GOdata_CC,
  amb_plast_GO_CC$GO.ID
)

amb_plast_CC_GO_genes_sig <- lapply(
  amb_plast_CC_GO_genes,
  function(genes) intersect(genes, amb_plast_uniq_genes$Gene))




# Geothermal plasticity ---------------------------------------------------
geo_plast_uniq_genes = read_tsv("Geothermal_plastic_genes_unique.txt", 
                                col_names = c('Gene', 
                                              'Expression')) 

geo_plast_genelist = geo_plast_uniq_genes$Gene

geneID2GO = readMappings(file = "Stickleback_Gene_GO_Map.txt") 
all_genes_universe = names(geneID2GO)

all_genelist = rep(0, length(all_genes_universe))
names(all_genelist) = all_genes_universe
all_genelist[names(all_genelist) %in% geo_plast_genelist] <- 1
geo_plast_genelist <- as.factor(all_genelist)

geo_plast_GOdata_BP <- new("topGOdata",
                        ontology = 'BP',              # Choose "BP", "MF", or "CC"
                        allGenes = geo_plast_genelist,          # Named vector of genes
                        geneSelectionFun = topDiffGenes,
                        nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                        annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                        gene2GO = geneID2GO)

geo_plast_GOdata_MF <- new("topGOdata",
                        ontology = 'MF',              # Choose "BP", "MF", or "CC"
                        allGenes = geo_plast_genelist,          # Named vector of genes
                        geneSelectionFun = topDiffGenes,
                        nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                        annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                        gene2GO = geneID2GO)

geo_plast_GOdata_CC <- new("topGOdata",
                           ontology = 'CC',              # Choose "BP", "MF", or "CC"
                           allGenes = geo_plast_genelist,          # Named vector of genes
                           geneSelectionFun = topDiffGenes,
                           nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                           annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                           gene2GO = geneID2GO)

geo_plast_resultFisher_BP <- runTest(
  geo_plast_GOdata_BP,
  algorithm = "weight01",
  statistic = "fisher")

geo_plast_resultFisher_MF <- runTest(
  geo_plast_GOdata_MF,
  algorithm = "weight01",
  statistic = "fisher")

geo_plast_resultFisher_CC <- runTest(
  geo_plast_GOdata_CC,
  algorithm = "weight01",
  statistic = "fisher")

geo_plast_GO_BP <- GenTable(
  geo_plast_GOdata_BP,
  weight01Fisher = geo_plast_resultFisher_BP,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(geo_plast_resultFisher_BP)))

# Molecular Function
geo_plast_GO_MF <- GenTable(
  geo_plast_GOdata_MF,
  weight01Fisher = geo_plast_resultFisher_MF,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(geo_plast_resultFisher_MF)))

# Cellular Component
geo_plast_GO_CC <- GenTable(
  geo_plast_GOdata_CC,
  weight01Fisher = geo_plast_resultFisher_CC,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(geo_plast_resultFisher_CC)))


geo_plast_GO_BP = geo_plast_GO_BP %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05)

geo_plast_GO_MF = geo_plast_GO_MF %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) 

geo_plast_GO_CC = geo_plast_GO_CC %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05)

geo_plast_BP_GO_genes = genesInTerm(
  geo_plast_GOdata_BP,
  geo_plast_GO_BP$GO.ID
)

geo_plast_BP_GO_genes_sig <- lapply(
  geo_plast_BP_GO_genes,
  function(genes) intersect(genes, geo_plast_uniq_genes$Gene))


geo_plast_MF_GO_genes = genesInTerm(
  geo_plast_GOdata_MF,
  geo_plast_GO_MF$GO.ID
)

geo_plast_MF_GO_genes_sig <- lapply(
  geo_plast_MF_GO_genes,
  function(genes) intersect(genes, geo_plast_uniq_genes$Gene))


geo_plast_CC_GO_genes = genesInTerm(
  geo_plast_GOdata_CC,
  geo_plast_GO_CC$GO.ID
)

geo_plast_CC_GO_genes_sig <- lapply(
  geo_plast_CC_GO_genes,
  function(genes) intersect(genes, geo_plast_uniq_genes$Gene))


# hybrid plasticity -------------------------------------------------------

hyb_plast_uniq_genes = read_tsv("Hybrid_plastic_genes_unique.txt", 
                                col_names = c('Gene', 
                                              'Expression')) 

hyb_plast_genelist = hyb_plast_uniq_genes$Gene

geneID2GO = readMappings(file = "Stickleback_Gene_GO_Map.txt") 
all_genes_universe = names(geneID2GO)

all_genelist = rep(0, length(all_genes_universe))
names(all_genelist) = all_genes_universe
all_genelist[names(all_genelist) %in% hyb_plast_genelist] <- 1
hyb_plast_genelist <- as.factor(all_genelist)

hyb_plast_GOdata_BP <- new("topGOdata",
                           ontology = 'BP',              # Choose "BP", "MF", or "CC"
                           allGenes = hyb_plast_genelist,          # Named vector of genes
                           geneSelectionFun = topDiffGenes,
                           nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                           annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                           gene2GO = geneID2GO)

hyb_plast_GOdata_MF <- new("topGOdata",
                           ontology = 'MF',              # Choose "BP", "MF", or "CC"
                           allGenes = hyb_plast_genelist,          # Named vector of genes
                           geneSelectionFun = topDiffGenes,
                           nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                           annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                           gene2GO = geneID2GO)

hyb_plast_GOdata_CC <- new("topGOdata",
                           ontology = 'CC',              # Choose "BP", "MF", or "CC"
                           allGenes = hyb_plast_genelist,          # Named vector of genes
                           geneSelectionFun = topDiffGenes,
                           nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                           annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                           gene2GO = geneID2GO)

hyb_plast_resultFisher_BP <- runTest(
  hyb_plast_GOdata_BP,
  algorithm = "weight01",
  statistic = "fisher")

hyb_plast_resultFisher_MF <- runTest(
  hyb_plast_GOdata_MF,
  algorithm = "weight01",
  statistic = "fisher")

hyb_plast_resultFisher_CC <- runTest(
  hyb_plast_GOdata_CC,
  algorithm = "weight01",
  statistic = "fisher")

# Classical Fisher's exact test
# Biological Process
hyb_plast_GO_BP <- GenTable(
  hyb_plast_GOdata_BP,
  weight01Fisher = hyb_plast_resultFisher_BP,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(hyb_plast_resultFisher_BP)))

# Molecular Function
hyb_plast_GO_MF <- GenTable(
  hyb_plast_GOdata_MF,
  weight01Fisher = hyb_plast_resultFisher_MF,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(hyb_plast_resultFisher_MF)))

# Cellular Component
hyb_plast_GO_CC <- GenTable(
  hyb_plast_GOdata_CC,
  weight01Fisher = hyb_plast_resultFisher_CC,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(hyb_plast_resultFisher_CC)))


hyb_plast_GO_BP = hyb_plast_GO_BP %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05)

hyb_plast_GO_MF = hyb_plast_GO_MF %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) 

hyb_plast_GO_CC = hyb_plast_GO_CC %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05)

hyb_plast_BP_GO_genes = genesInTerm(
  hyb_plast_GOdata_BP,
  hyb_plast_GO_BP$GO.ID
)

hyb_plast_BP_GO_genes_sig <- lapply(
  hyb_plast_BP_GO_genes,
  function(genes) intersect(genes, hyb_plast_uniq_genes$Gene))


hyb_plast_MF_GO_genes = genesInTerm(
  hyb_plast_GOdata_MF,
  hyb_plast_GO_MF$GO.ID
)

hyb_plast_MF_GO_genes_sig <- lapply(
  hyb_plast_MF_GO_genes,
  function(genes) intersect(genes, hyb_plast_uniq_genes$Gene))


hyb_plast_CC_GO_genes = genesInTerm(
  hyb_plast_GOdata_CC,
  hyb_plast_GO_CC$GO.ID
)

hyb_plast_CC_GO_genes_sig <- lapply(
  hyb_plast_CC_GO_genes,
  function(genes) intersect(genes, hyb_plast_uniq_genes$Gene))



# Ecotype overlap plasticity ----------------------------------------------

overlap_plast_uniq_genes = read_tsv("Overlapping_plasticity_genes_allecotypes.txt", 
                                col_names = c('Gene', 
                                              'Expression')) 

overlap_plast_genelist = overlap_plast_uniq_genes$Gene

geneID2GO = readMappings(file = "Stickleback_Gene_GO_Map.txt") 
all_genes_universe = names(geneID2GO)

all_genelist = rep(0, length(all_genes_universe))
names(all_genelist) = all_genes_universe
all_genelist[names(all_genelist) %in% overlap_plast_genelist] <- 1
overlap_plast_genelist <- as.factor(all_genelist)

overlap_plast_GOdata_BP <- new("topGOdata",
                           ontology = 'BP',              # Choose "BP", "MF", or "CC"
                           allGenes = overlap_plast_genelist,          # Named vector of genes
                           geneSelectionFun = topDiffGenes,
                           nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                           annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                           gene2GO = geneID2GO)

overlap_plast_GOdata_MF <- new("topGOdata",
                           ontology = 'MF',              # Choose "BP", "MF", or "CC"
                           allGenes = overlap_plast_genelist,          # Named vector of genes
                           geneSelectionFun = topDiffGenes,
                           nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                           annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                           gene2GO = geneID2GO)

overlap_plast_GOdata_CC <- new("topGOdata",
                           ontology = 'CC',              # Choose "BP", "MF", or "CC"
                           allGenes = overlap_plast_genelist,          # Named vector of genes
                           geneSelectionFun = topDiffGenes,
                           nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                           annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                           gene2GO = geneID2GO)

overlap_plast_resultFisher_BP <- runTest(
  overlap_plast_GOdata_BP,
  algorithm = "weight01",
  statistic = "fisher")

overlap_plast_resultFisher_MF <- runTest(
  overlap_plast_GOdata_MF,
  algorithm = "weight01",
  statistic = "fisher")

overlap_plast_resultFisher_CC <- runTest(
  overlap_plast_GOdata_CC,
  algorithm = "weight01",
  statistic = "fisher")


# Biological Process
overlap_plast_GO_BP <- GenTable(
  overlap_plast_GOdata_BP,
  weight01Fisher = overlap_plast_resultFisher_BP,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(overlap_plast_resultFisher_BP)))

# Molecular Function
overlap_plast_GO_MF <- GenTable(
  overlap_plast_GOdata_MF,
  weight01Fisher = overlap_plast_resultFisher_MF,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(overlap_plast_resultFisher_MF)))

# Cellular Component
overlap_plast_GO_CC <- GenTable(
  overlap_plast_GOdata_CC,
  weight01Fisher = overlap_plast_resultFisher_CC,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(overlap_plast_resultFisher_CC)))


overlap_plast_GO_BP = overlap_plast_GO_BP %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05)

overlap_plast_GO_MF = overlap_plast_GO_MF %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) 

overlap_plast_GO_CC = overlap_plast_GO_CC %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05)

overlap_plast_BP_GO_genes = genesInTerm(
  overlap_plast_GOdata_BP,
  overlap_plast_GO_BP$GO.ID
)

overlap_plast_BP_GO_genes_sig <- lapply(
  overlap_plast_BP_GO_genes,
  function(genes) intersect(genes, overlap_plast_uniq_genes$Gene))


overlap_plast_MF_GO_genes = genesInTerm(
  overlap_plast_GOdata_MF,
  overlap_plast_GO_MF$GO.ID
)

overlap_plast_MF_GO_genes_sig <- lapply(
  overlap_plast_MF_GO_genes,
  function(genes) intersect(genes, overlap_plast_uniq_genes$Gene))


overlap_plast_CC_GO_genes = genesInTerm(
  overlap_plast_GOdata_CC,
  overlap_plast_GO_CC$GO.ID
)

overlap_plast_CC_GO_genes_sig <- lapply(
  overlap_plast_CC_GO_genes,
  function(genes) intersect(genes, overlap_plast_uniq_genes$Gene))





# Div amb hyb 12 ----------------------------------------------------------
div_amb_hyb_12_genes = read_tsv("Brain_amb_hyb_12_div_genes.txt", 
                        col_names = c('Gene', 
                                      'Expression')) 

div_amb_hyb_12_genelist = div_amb_hyb_12_genes$Gene

geneID2GO = readMappings(file = "Stickleback_Gene_GO_Map.txt") 
all_genes_universe = names(geneID2GO)

all_genelist = rep(0, length(all_genes_universe))
names(all_genelist) = all_genes_universe
all_genelist[names(all_genelist) %in% div_amb_hyb_12_genelist] <- 1
div_amb_hyb_12_genelist <- as.factor(all_genelist)

div_amb_hyb_12_GOdata_BP <- new("topGOdata",
                        ontology = 'BP',              # Choose "BP", "MF", or "CC"
                        allGenes = div_amb_hyb_12_genelist,          # Named vector of genes
                        geneSelectionFun = topDiffGenes,
                        nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                        annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                        gene2GO = geneID2GO)

div_amb_hyb_12_GOdata_MF <- new("topGOdata",
                        ontology = 'MF',              # Choose "BP", "MF", or "CC"
                        allGenes = div_amb_hyb_12_genelist,          # Named vector of genes
                        geneSelectionFun = topDiffGenes,
                        nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                        annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                        gene2GO = geneID2GO)

div_amb_hyb_12_GOdata_CC <- new("topGOdata",
                        ontology = 'CC',              # Choose "BP", "MF", or "CC"
                        allGenes = div_amb_hyb_12_genelist,          # Named vector of genes
                        geneSelectionFun = topDiffGenes,
                        nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                        annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                        gene2GO = geneID2GO)

div_amb_hyb_12_resultFisher_BP <- runTest(
  div_amb_hyb_12_GOdata_BP,
  algorithm = "weight01",
  statistic = "fisher")

div_amb_hyb_12_resultFisher_MF <- runTest(
  div_amb_hyb_12_GOdata_MF,
  algorithm = "weight01",
  statistic = "fisher")

div_amb_hyb_12_resultFisher_CC <- runTest(
  div_amb_hyb_12_GOdata_CC,
  algorithm = "weight01",
  statistic = "fisher")

div_amb_hyb_12_GO_BP <- GenTable(
  div_amb_hyb_12_GOdata_BP,
  weight01Fisher = div_amb_hyb_12_resultFisher_BP,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(div_amb_hyb_12_resultFisher_BP)))

# Molecular Function
div_amb_hyb_12_GO_MF <- GenTable(
  div_amb_hyb_12_GOdata_MF,
  weight01Fisher = div_amb_hyb_12_resultFisher_MF,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(div_amb_hyb_12_resultFisher_MF)))

# Cellular Component
div_amb_hyb_12_GO_CC <- GenTable(
  div_amb_hyb_12_GOdata_CC,
  weight01Fisher = div_amb_hyb_12_resultFisher_CC,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(div_amb_hyb_12_resultFisher_CC)))


div_amb_hyb_12_GO_BP = div_amb_hyb_12_GO_BP %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05)

div_amb_hyb_12_GO_MF = div_amb_hyb_12_GO_MF %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) 

div_amb_hyb_12_GO_CC = div_amb_hyb_12_GO_CC %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05)

div_amb_hyb_12_BP_GO_genes = genesInTerm(
  div_amb_hyb_12_GOdata_BP,
  div_amb_hyb_12_GO_BP$GO.ID
)

div_amb_hyb_12_BP_GO_genes_sig <- lapply(
  div_amb_hyb_12_BP_GO_genes,
  function(genes) dplyr::intersect(genes, div_amb_hyb_12_genes$Gene))


div_amb_hyb_12_MF_GO_genes = genesInTerm(
  div_amb_hyb_12_GOdata_MF,
  div_amb_hyb_12_GO_MF$GO.ID
)

div_amb_hyb_12_MF_GO_genes_sig <- lapply(
  div_amb_hyb_12_MF_GO_genes,
  function(genes) dplyr::intersect(genes, div_amb_hyb_12_genes$Gene))


div_amb_hyb_12_CC_GO_genes = genesInTerm(
  div_amb_hyb_12_GOdata_CC,
  div_amb_hyb_12_GO_CC$GO.ID
)

div_amb_hyb_12_CC_GO_genes_sig <- lapply(
  div_amb_hyb_12_CC_GO_genes,
  function(genes) dplyr::intersect(genes, div_amb_hyb_12_genes$Gene))


# Div amb hyb 18 ----------------------------------------------------------
div_amb_hyb_18_genes = read_tsv("Brain_amb_hyb_18_div_genes.txt", 
                                col_names = c('Gene', 
                                              'Expression')) 

div_amb_hyb_18_genelist = div_amb_hyb_18_genes$Gene

geneID2GO = readMappings(file = "Stickleback_Gene_GO_Map.txt") 
all_genes_universe = names(geneID2GO)

all_genelist = rep(0, length(all_genes_universe))
names(all_genelist) = all_genes_universe
all_genelist[names(all_genelist) %in% div_amb_hyb_18_genelist] <- 1
div_amb_hyb_18_genelist <- as.factor(all_genelist)

div_amb_hyb_18_GOdata_BP <- new("topGOdata",
                                ontology = 'BP',              # Choose "BP", "MF", or "CC"
                                allGenes = div_amb_hyb_18_genelist,          # Named vector of genes
                                geneSelectionFun = topDiffGenes,
                                nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                gene2GO = geneID2GO)

div_amb_hyb_18_GOdata_MF <- new("topGOdata",
                                ontology = 'MF',              # Choose "BP", "MF", or "CC"
                                allGenes = div_amb_hyb_18_genelist,          # Named vector of genes
                                geneSelectionFun = topDiffGenes,
                                nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                gene2GO = geneID2GO)

div_amb_hyb_18_GOdata_CC <- new("topGOdata",
                                ontology = 'CC',              # Choose "BP", "MF", or "CC"
                                allGenes = div_amb_hyb_18_genelist,          # Named vector of genes
                                geneSelectionFun = topDiffGenes,
                                nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                gene2GO = geneID2GO)

div_amb_hyb_18_resultFisher_BP <- runTest(
  div_amb_hyb_18_GOdata_BP,
  algorithm = "weight01",
  statistic = "fisher")

div_amb_hyb_18_resultFisher_MF <- runTest(
  div_amb_hyb_18_GOdata_MF,
  algorithm = "weight01",
  statistic = "fisher")

div_amb_hyb_18_resultFisher_CC <- runTest(
  div_amb_hyb_18_GOdata_CC,
  algorithm = "weight01",
  statistic = "fisher")

div_amb_hyb_18_GO_BP <- GenTable(
  div_amb_hyb_18_GOdata_BP,
  weight01Fisher = div_amb_hyb_18_resultFisher_BP,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(div_amb_hyb_18_resultFisher_BP)))

# Molecular Function
div_amb_hyb_18_GO_MF <- GenTable(
  div_amb_hyb_18_GOdata_MF,
  weight01Fisher = div_amb_hyb_18_resultFisher_MF,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(div_amb_hyb_18_resultFisher_MF)))

# Cellular Component
div_amb_hyb_18_GO_CC <- GenTable(
  div_amb_hyb_18_GOdata_CC,
  weight01Fisher = div_amb_hyb_18_resultFisher_CC,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(div_amb_hyb_18_resultFisher_CC)))


div_amb_hyb_18_GO_BP = div_amb_hyb_18_GO_BP %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05)

div_amb_hyb_18_GO_MF = div_amb_hyb_18_GO_MF %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) 

div_amb_hyb_18_GO_CC = div_amb_hyb_18_GO_CC %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05)

div_amb_hyb_18_BP_GO_genes = genesInTerm(
  div_amb_hyb_18_GOdata_BP,
  div_amb_hyb_18_GO_BP$GO.ID
)

div_amb_hyb_18_BP_GO_genes_sig <- lapply(
  div_amb_hyb_18_BP_GO_genes,
  function(genes) dplyr::intersect(genes, div_amb_hyb_18_genes$Gene))


div_amb_hyb_18_MF_GO_genes = genesInTerm(
  div_amb_hyb_18_GOdata_MF,
  div_amb_hyb_18_GO_MF$GO.ID
)

div_amb_hyb_18_MF_GO_genes_sig <- lapply(
  div_amb_hyb_18_MF_GO_genes,
  function(genes) dplyr::intersect(genes, div_amb_hyb_18_genes$Gene))


div_amb_hyb_18_CC_GO_genes = genesInTerm(
  div_amb_hyb_18_GOdata_CC,
  div_amb_hyb_18_GO_CC$GO.ID
)

div_amb_hyb_18_CC_GO_genes_sig <- lapply(
  div_amb_hyb_18_CC_GO_genes,
  function(genes) dplyr::intersect(genes, div_amb_hyb_18_genes$Gene))


# Div geo hyb 12 ----------------------------------------------------------

div_geo_hyb_12_genes = read_tsv("Brain_geo_hyb_12_div_genes.txt", 
                                col_names = c('Gene', 
                                              'Expression')) 

div_geo_hyb_12_genelist = div_geo_hyb_12_genes$Gene

geneID2GO = readMappings(file = "Stickleback_Gene_GO_Map.txt") 
all_genes_universe = names(geneID2GO)

all_genelist = rep(0, length(all_genes_universe))
names(all_genelist) = all_genes_universe
all_genelist[names(all_genelist) %in% div_geo_hyb_12_genelist] <- 1
div_geo_hyb_12_genelist <- as.factor(all_genelist)

div_geo_hyb_12_GOdata_BP <- new("topGOdata",
                                ontology = 'BP',              # Choose "BP", "MF", or "CC"
                                allGenes = div_geo_hyb_12_genelist,          # Named vector of genes
                                geneSelectionFun = topDiffGenes,
                                nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                gene2GO = geneID2GO)

div_geo_hyb_12_GOdata_MF <- new("topGOdata",
                                ontology = 'MF',              # Choose "BP", "MF", or "CC"
                                allGenes = div_geo_hyb_12_genelist,          # Named vector of genes
                                geneSelectionFun = topDiffGenes,
                                nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                gene2GO = geneID2GO)

div_geo_hyb_12_GOdata_CC <- new("topGOdata",
                                ontology = 'CC',              # Choose "BP", "MF", or "CC"
                                allGenes = div_geo_hyb_12_genelist,          # Named vector of genes
                                geneSelectionFun = topDiffGenes,
                                nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                gene2GO = geneID2GO)

div_geo_hyb_12_resultFisher_BP <- runTest(
  div_geo_hyb_12_GOdata_BP,
  algorithm = "weight01",
  statistic = "fisher")

div_geo_hyb_12_resultFisher_MF <- runTest(
  div_geo_hyb_12_GOdata_MF,
  algorithm = "weight01",
  statistic = "fisher")

div_geo_hyb_12_resultFisher_CC <- runTest(
  div_geo_hyb_12_GOdata_CC,
  algorithm = "weight01",
  statistic = "fisher")

div_geo_hyb_12_GO_BP <- GenTable(
  div_geo_hyb_12_GOdata_BP,
  weight01Fisher = div_geo_hyb_12_resultFisher_BP,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(div_geo_hyb_12_resultFisher_BP)))

# Molecular Function
div_geo_hyb_12_GO_MF <- GenTable(
  div_geo_hyb_12_GOdata_MF,
  weight01Fisher = div_geo_hyb_12_resultFisher_MF,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(div_geo_hyb_12_resultFisher_MF)))

# Cellular Component
div_geo_hyb_12_GO_CC <- GenTable(
  div_geo_hyb_12_GOdata_CC,
  weight01Fisher = div_geo_hyb_12_resultFisher_CC,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(div_geo_hyb_12_resultFisher_CC)))


div_geo_hyb_12_GO_BP = div_geo_hyb_12_GO_BP %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05)

div_geo_hyb_12_GO_MF = div_geo_hyb_12_GO_MF %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) 

div_geo_hyb_12_GO_CC = div_geo_hyb_12_GO_CC %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05)

div_geo_hyb_12_BP_GO_genes = genesInTerm(
  div_geo_hyb_12_GOdata_BP,
  div_geo_hyb_12_GO_BP$GO.ID
)

div_geo_hyb_12_BP_GO_genes_sig <- lapply(
  div_geo_hyb_12_BP_GO_genes,
  function(genes) dplyr::intersect(genes, div_geo_hyb_12_genes$Gene))


div_geo_hyb_12_MF_GO_genes = genesInTerm(
  div_geo_hyb_12_GOdata_MF,
  div_geo_hyb_12_GO_MF$GO.ID
)

div_geo_hyb_12_MF_GO_genes_sig <- lapply(
  div_geo_hyb_12_MF_GO_genes,
  function(genes) dplyr::intersect(genes, div_geo_hyb_12_genes$Gene))


div_geo_hyb_12_CC_GO_genes = genesInTerm(
  div_geo_hyb_12_GOdata_CC,
  div_geo_hyb_12_GO_CC$GO.ID
)

div_geo_hyb_12_CC_GO_genes_sig <- lapply(
  div_geo_hyb_12_CC_GO_genes,
  function(genes) dplyr::intersect(genes, div_geo_hyb_12_genes$Gene))


# Div geo hyb 18 ----------------------------------------------------------

div_geo_hyb_18_genes = read_tsv("Brain_geo_hyb_18_div_genes.txt", 
                                col_names = c('Gene', 
                                              'Expression')) 

div_geo_hyb_18_genelist = div_geo_hyb_18_genes$Gene

geneID2GO = readMappings(file = "Stickleback_Gene_GO_Map.txt") 
all_genes_universe = names(geneID2GO)

all_genelist = rep(0, length(all_genes_universe))
names(all_genelist) = all_genes_universe
all_genelist[names(all_genelist) %in% div_geo_hyb_18_genelist] <- 1
div_geo_hyb_18_genelist <- as.factor(all_genelist)

div_geo_hyb_18_GOdata_BP <- new("topGOdata",
                                ontology = 'BP',              # Choose "BP", "MF", or "CC"
                                allGenes = div_geo_hyb_18_genelist,          # Named vector of genes
                                geneSelectionFun = topDiffGenes,
                                nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                gene2GO = geneID2GO)

div_geo_hyb_18_GOdata_MF <- new("topGOdata",
                                ontology = 'MF',              # Choose "BP", "MF", or "CC"
                                allGenes = div_geo_hyb_18_genelist,          # Named vector of genes
                                geneSelectionFun = topDiffGenes,
                                nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                gene2GO = geneID2GO)

div_geo_hyb_18_GOdata_CC <- new("topGOdata",
                                ontology = 'CC',              # Choose "BP", "MF", or "CC"
                                allGenes = div_geo_hyb_18_genelist,          # Named vector of genes
                                geneSelectionFun = topDiffGenes,
                                nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                gene2GO = geneID2GO)

div_geo_hyb_18_resultFisher_BP <- runTest(
  div_geo_hyb_18_GOdata_BP,
  algorithm = "weight01",
  statistic = "fisher")

div_geo_hyb_18_resultFisher_MF <- runTest(
  div_geo_hyb_18_GOdata_MF,
  algorithm = "weight01",
  statistic = "fisher")

div_geo_hyb_18_resultFisher_CC <- runTest(
  div_geo_hyb_18_GOdata_CC,
  algorithm = "weight01",
  statistic = "fisher")

div_geo_hyb_18_GO_BP <- GenTable(
  div_geo_hyb_18_GOdata_BP,
  weight01Fisher = div_geo_hyb_18_resultFisher_BP,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(div_geo_hyb_18_resultFisher_BP)))

# Molecular Function
div_geo_hyb_18_GO_MF <- GenTable(
  div_geo_hyb_18_GOdata_MF,
  weight01Fisher = div_geo_hyb_18_resultFisher_MF,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(div_geo_hyb_18_resultFisher_MF)))

# Cellular Component
div_geo_hyb_18_GO_CC <- GenTable(
  div_geo_hyb_18_GOdata_CC,
  weight01Fisher = div_geo_hyb_18_resultFisher_CC,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(div_geo_hyb_18_resultFisher_CC)))


div_geo_hyb_18_GO_BP = div_geo_hyb_18_GO_BP %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05)

div_geo_hyb_18_GO_MF = div_geo_hyb_18_GO_MF %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) 

div_geo_hyb_18_GO_CC = div_geo_hyb_18_GO_CC %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05)

div_geo_hyb_18_BP_GO_genes = genesInTerm(
  div_geo_hyb_18_GOdata_BP,
  div_geo_hyb_18_GO_BP$GO.ID
)

div_geo_hyb_18_BP_GO_genes_sig <- lapply(
  div_geo_hyb_18_BP_GO_genes,
  function(genes) dplyr::intersect(genes, div_geo_hyb_18_genes$Gene))


div_geo_hyb_18_MF_GO_genes = genesInTerm(
  div_geo_hyb_18_GOdata_MF,
  div_geo_hyb_18_GO_MF$GO.ID
)

div_geo_hyb_18_MF_GO_genes_sig <- lapply(
  div_geo_hyb_18_MF_GO_genes,
  function(genes) dplyr::intersect(genes, div_geo_hyb_18_genes$Gene))


div_geo_hyb_18_CC_GO_genes = genesInTerm(
  div_geo_hyb_18_GOdata_CC,
  div_geo_hyb_18_GO_CC$GO.ID
)

div_geo_hyb_18_CC_GO_genes_sig <- lapply(
  div_geo_hyb_18_CC_GO_genes,
  function(genes) dplyr::intersect(genes, div_geo_hyb_18_genes$Gene))


# Trans 12 pure vs hyb ----------------------------------------------------

trans_12_pure_hyb_genes = read_tsv("Trans_12_Pure_vs_hyb_genelist.txt") %>% 
  dplyr::rename(Gene = gene_name)

trans_12_pure_hyb_genelist = trans_12_pure_hyb_genes$Gene

geneID2GO = readMappings(file = "Stickleback_Gene_GO_Map.txt") 
all_genes_universe = names(geneID2GO)

all_genelist = rep(0, length(all_genes_universe))
names(all_genelist) = all_genes_universe
all_genelist[names(all_genelist) %in% trans_12_pure_hyb_genelist] <- 1
trans_12_pure_hyb_genelist <- as.factor(all_genelist)

trans_12_pure_hyb_GOdata_BP <- new("topGOdata",
                                ontology = 'BP',              # Choose "BP", "MF", or "CC"
                                allGenes = trans_12_pure_hyb_genelist,          # Named vector of genes
                                geneSelectionFun = topDiffGenes,
                                nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                gene2GO = geneID2GO)

trans_12_pure_hyb_GOdata_MF <- new("topGOdata",
                                ontology = 'MF',              # Choose "BP", "MF", or "CC"
                                allGenes = trans_12_pure_hyb_genelist,          # Named vector of genes
                                geneSelectionFun = topDiffGenes,
                                nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                gene2GO = geneID2GO)

trans_12_pure_hyb_GOdata_CC <- new("topGOdata",
                                ontology = 'CC',              # Choose "BP", "MF", or "CC"
                                allGenes = trans_12_pure_hyb_genelist,          # Named vector of genes
                                geneSelectionFun = topDiffGenes,
                                nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                gene2GO = geneID2GO)

trans_12_pure_hyb_resultFisher_BP <- runTest(
  trans_12_pure_hyb_GOdata_BP,
  algorithm = "weight01",
  statistic = "fisher")

trans_12_pure_hyb_resultFisher_MF <- runTest(
  trans_12_pure_hyb_GOdata_MF,
  algorithm = "weight01",
  statistic = "fisher")

trans_12_pure_hyb_resultFisher_CC <- runTest(
  trans_12_pure_hyb_GOdata_CC,
  algorithm = "weight01",
  statistic = "fisher")

trans_12_pure_hyb_GO_BP <- GenTable(
  trans_12_pure_hyb_GOdata_BP,
  weight01Fisher = trans_12_pure_hyb_resultFisher_BP,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(trans_12_pure_hyb_resultFisher_BP)))

# Molecular Function
trans_12_pure_hyb_GO_MF <- GenTable(
  trans_12_pure_hyb_GOdata_MF,
  weight01Fisher = trans_12_pure_hyb_resultFisher_MF,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(trans_12_pure_hyb_resultFisher_MF)))

# Cellular Component
trans_12_pure_hyb_GO_CC <- GenTable(
  trans_12_pure_hyb_GOdata_CC,
  weight01Fisher = trans_12_pure_hyb_resultFisher_CC,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(trans_12_pure_hyb_resultFisher_CC)))


trans_12_pure_hyb_GO_BP = trans_12_pure_hyb_GO_BP %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(process = 'BP')

trans_12_pure_hyb_GO_MF = trans_12_pure_hyb_GO_MF %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(process = 'MF')

trans_12_pure_hyb_GO_CC = trans_12_pure_hyb_GO_CC %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(process = 'CC')

bind_rows(trans_12_pure_hyb_GO_BP, 
          trans_12_pure_hyb_GO_MF, 
          trans_12_pure_hyb_GO_CC) %>% 
  write_csv('TopGO_DEG_trans_12_pure_hyb_results.csv')

trans_12_pure_hyb_BP_GO_genes = genesInTerm(
  trans_12_pure_hyb_GOdata_BP,
  trans_12_pure_hyb_GO_BP$GO.ID
)

trans_12_pure_hyb_BP_GO_genes_sig <- lapply(
  trans_12_pure_hyb_BP_GO_genes,
  function(genes) dplyr::intersect(genes, trans_12_pure_hyb_genes$Gene))


trans_12_pure_hyb_MF_GO_genes = genesInTerm(
  trans_12_pure_hyb_GOdata_MF,
  trans_12_pure_hyb_GO_MF$GO.ID
)

trans_12_pure_hyb_MF_GO_genes_sig <- lapply(
  trans_12_pure_hyb_MF_GO_genes,
  function(genes) dplyr::intersect(genes, trans_12_pure_hyb_genes$Gene))


trans_12_pure_hyb_CC_GO_genes = genesInTerm(
  trans_12_pure_hyb_GOdata_CC,
  trans_12_pure_hyb_GO_CC$GO.ID
)

trans_12_pure_hyb_CC_GO_genes_sig <- lapply(
  trans_12_pure_hyb_CC_GO_genes,
  function(genes) dplyr::intersect(genes, trans_12_pure_hyb_genes$Gene))


# Trans 18 pure vs hyb ----------------------------------------------------

trans_18_pure_hyb_genes = read_tsv("Trans_18_Pure_vs_hyb_genelist.txt") %>% 
  dplyr::rename(Gene = gene_name)

trans_18_pure_hyb_genelist = trans_18_pure_hyb_genes$Gene

geneID2GO = readMappings(file = "Stickleback_Gene_GO_Map.txt") 
all_genes_universe = names(geneID2GO)

all_genelist = rep(0, length(all_genes_universe))
names(all_genelist) = all_genes_universe
all_genelist[names(all_genelist) %in% trans_18_pure_hyb_genelist] <- 1
trans_18_pure_hyb_genelist <- as.factor(all_genelist)

trans_18_pure_hyb_GOdata_BP <- new("topGOdata",
                                   ontology = 'BP',              # Choose "BP", "MF", or "CC"
                                   allGenes = trans_18_pure_hyb_genelist,          # Named vector of genes
                                   geneSelectionFun = topDiffGenes,
                                   nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                   annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                   gene2GO = geneID2GO)

trans_18_pure_hyb_GOdata_MF <- new("topGOdata",
                                   ontology = 'MF',              # Choose "BP", "MF", or "CC"
                                   allGenes = trans_18_pure_hyb_genelist,          # Named vector of genes
                                   geneSelectionFun = topDiffGenes,
                                   nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                   annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                   gene2GO = geneID2GO)

trans_18_pure_hyb_GOdata_CC <- new("topGOdata",
                                   ontology = 'CC',              # Choose "BP", "MF", or "CC"
                                   allGenes = trans_18_pure_hyb_genelist,          # Named vector of genes
                                   geneSelectionFun = topDiffGenes,
                                   nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                   annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                   gene2GO = geneID2GO)

trans_18_pure_hyb_resultFisher_BP <- runTest(
  trans_18_pure_hyb_GOdata_BP,
  algorithm = "weight01",
  statistic = "fisher")

trans_18_pure_hyb_resultFisher_MF <- runTest(
  trans_18_pure_hyb_GOdata_MF,
  algorithm = "weight01",
  statistic = "fisher")

trans_18_pure_hyb_resultFisher_CC <- runTest(
  trans_18_pure_hyb_GOdata_CC,
  algorithm = "weight01",
  statistic = "fisher")

trans_18_pure_hyb_GO_BP <- GenTable(
  trans_18_pure_hyb_GOdata_BP,
  weight01Fisher = trans_18_pure_hyb_resultFisher_BP,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(trans_18_pure_hyb_resultFisher_BP)))

# Molecular Function
trans_18_pure_hyb_GO_MF <- GenTable(
  trans_18_pure_hyb_GOdata_MF,
  weight01Fisher = trans_18_pure_hyb_resultFisher_MF,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(trans_18_pure_hyb_resultFisher_MF)))

# Cellular Component
trans_18_pure_hyb_GO_CC <- GenTable(
  trans_18_pure_hyb_GOdata_CC,
  weight01Fisher = trans_18_pure_hyb_resultFisher_CC,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(trans_18_pure_hyb_resultFisher_CC)))


trans_18_pure_hyb_GO_BP = trans_18_pure_hyb_GO_BP %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(process = 'BP')

trans_18_pure_hyb_GO_MF = trans_18_pure_hyb_GO_MF %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(process = 'MF')

trans_18_pure_hyb_GO_CC = trans_18_pure_hyb_GO_CC %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(process = 'CC')

bind_rows(trans_18_pure_hyb_GO_BP, 
          trans_18_pure_hyb_GO_MF, 
          trans_18_pure_hyb_GO_CC) %>% 
  write_csv('TopGO_DEG_trans_18_pure_hyb_results.csv')


trans_18_pure_hyb_BP_GO_genes = genesInTerm(
  trans_18_pure_hyb_GOdata_BP,
  trans_18_pure_hyb_GO_BP$GO.ID
)

trans_18_pure_hyb_BP_GO_genes_sig <- lapply(
  trans_18_pure_hyb_BP_GO_genes,
  function(genes) dplyr::intersect(genes, trans_18_pure_hyb_genes$Gene))


trans_18_pure_hyb_MF_GO_genes = genesInTerm(
  trans_18_pure_hyb_GOdata_MF,
  trans_18_pure_hyb_GO_MF$GO.ID
)

trans_18_pure_hyb_MF_GO_genes_sig <- lapply(
  trans_18_pure_hyb_MF_GO_genes,
  function(genes) dplyr::intersect(genes, trans_18_pure_hyb_genes$Gene))


trans_18_pure_hyb_CC_GO_genes = genesInTerm(
  trans_18_pure_hyb_GOdata_CC,
  trans_18_pure_hyb_GO_CC$GO.ID
)

trans_18_pure_hyb_CC_GO_genes_sig <- lapply(
  trans_18_pure_hyb_CC_GO_genes,
  function(genes) dplyr::intersect(genes, trans_18_pure_hyb_genes$Gene))
trans_18_pure_hyb_CC_GO_genes_sig$`GO:0005777`


# Trans 12 UP -------------------------------------------------------------
trans_12_UP_pure_hyb_genes = read_tsv("Trans_12_UP_Pure_vs_hyb_genelist.txt") %>% 
  dplyr::rename(Gene = gene_name)

trans_12_UP_pure_hyb_genelist = trans_12_UP_pure_hyb_genes$Gene

geneID2GO = readMappings(file = "Stickleback_Gene_GO_Map.txt") 
all_genes_universe = names(geneID2GO)

all_genelist = rep(0, length(all_genes_universe))
names(all_genelist) = all_genes_universe
all_genelist[names(all_genelist) %in% trans_12_UP_pure_hyb_genelist] <- 1
trans_12_UP_pure_hyb_genelist <- as.factor(all_genelist)

trans_12_UP_pure_hyb_GOdata_BP <- new("topGOdata",
                                   ontology = 'BP',              # Choose "BP", "MF", or "CC"
                                   allGenes = trans_12_UP_pure_hyb_genelist,          # Named vector of genes
                                   geneSelectionFun = topDiffGenes,
                                   nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                   annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                   gene2GO = geneID2GO)

trans_12_UP_pure_hyb_GOdata_MF <- new("topGOdata",
                                   ontology = 'MF',              # Choose "BP", "MF", or "CC"
                                   allGenes = trans_12_UP_pure_hyb_genelist,          # Named vector of genes
                                   geneSelectionFun = topDiffGenes,
                                   nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                   annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                   gene2GO = geneID2GO)

trans_12_UP_pure_hyb_GOdata_CC <- new("topGOdata",
                                   ontology = 'CC',              # Choose "BP", "MF", or "CC"
                                   allGenes = trans_12_UP_pure_hyb_genelist,          # Named vector of genes
                                   geneSelectionFun = topDiffGenes,
                                   nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                   annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                   gene2GO = geneID2GO)

trans_12_UP_pure_hyb_resultFisher_BP <- runTest(
  trans_12_UP_pure_hyb_GOdata_BP,
  algorithm = "weight01",
  statistic = "fisher")

trans_12_UP_pure_hyb_resultFisher_MF <- runTest(
  trans_12_UP_pure_hyb_GOdata_MF,
  algorithm = "weight01",
  statistic = "fisher")

trans_12_UP_pure_hyb_resultFisher_CC <- runTest(
  trans_12_UP_pure_hyb_GOdata_CC,
  algorithm = "weight01",
  statistic = "fisher")

trans_12_UP_pure_hyb_GO_BP <- GenTable(
  trans_12_UP_pure_hyb_GOdata_BP,
  weight01Fisher = trans_12_UP_pure_hyb_resultFisher_BP,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(trans_12_UP_pure_hyb_resultFisher_BP)))

# Molecular Function
trans_12_UP_pure_hyb_GO_MF <- GenTable(
  trans_12_UP_pure_hyb_GOdata_MF,
  weight01Fisher = trans_12_UP_pure_hyb_resultFisher_MF,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(trans_12_UP_pure_hyb_resultFisher_MF)))

# Cellular Component
trans_12_UP_pure_hyb_GO_CC <- GenTable(
  trans_12_UP_pure_hyb_GOdata_CC,
  weight01Fisher = trans_12_UP_pure_hyb_resultFisher_CC,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(trans_12_UP_pure_hyb_resultFisher_CC)))


trans_12_UP_pure_hyb_GO_BP = trans_12_UP_pure_hyb_GO_BP %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05)

trans_12_UP_pure_hyb_GO_MF = trans_12_UP_pure_hyb_GO_MF %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) 

trans_12_UP_pure_hyb_GO_CC = trans_12_UP_pure_hyb_GO_CC %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05)

trans_12_UP_pure_hyb_BP_GO_genes = genesInTerm(
  trans_12_UP_pure_hyb_GOdata_BP,
  trans_12_UP_pure_hyb_GO_BP$GO.ID
)

trans_12_UP_pure_hyb_BP_GO_genes_sig <- lapply(
  trans_12_UP_pure_hyb_BP_GO_genes,
  function(genes) dplyr::intersect(genes, trans_12_UP_pure_hyb_genes$Gene))


trans_12_UP_pure_hyb_MF_GO_genes = genesInTerm(
  trans_12_UP_pure_hyb_GOdata_MF,
  trans_12_UP_pure_hyb_GO_MF$GO.ID
)

trans_12_UP_pure_hyb_MF_GO_genes_sig <- lapply(
  trans_12_UP_pure_hyb_MF_GO_genes,
  function(genes) dplyr::intersect(genes, trans_12_UP_pure_hyb_genes$Gene))


trans_12_UP_pure_hyb_CC_GO_genes = genesInTerm(
  trans_12_UP_pure_hyb_GOdata_CC,
  trans_12_UP_pure_hyb_GO_CC$GO.ID
)

trans_12_UP_pure_hyb_CC_GO_genes_sig <- lapply(
  trans_12_UP_pure_hyb_CC_GO_genes,
  function(genes) dplyr::intersect(genes, trans_12_UP_pure_hyb_genes$Gene))



# Trans 12 DOWN -----------------------------------------------------------

trans_12_DOWN_pure_hyb_genes = read_tsv("Trans_12_DOWN_Pure_vs_hyb_genelist.txt") %>% 
  dplyr::rename(Gene = gene_name)

trans_12_DOWN_pure_hyb_genelist = trans_12_DOWN_pure_hyb_genes$Gene

geneID2GO = readMappings(file = "Stickleback_Gene_GO_Map.txt") 
all_genes_universe = names(geneID2GO)

all_genelist = rep(0, length(all_genes_universe))
names(all_genelist) = all_genes_universe
all_genelist[names(all_genelist) %in% trans_12_DOWN_pure_hyb_genelist] <- 1
trans_12_DOWN_pure_hyb_genelist <- as.factor(all_genelist)

trans_12_DOWN_pure_hyb_GOdata_BP <- new("topGOdata",
                                      ontology = 'BP',              # Choose "BP", "MF", or "CC"
                                      allGenes = trans_12_DOWN_pure_hyb_genelist,          # Named vector of genes
                                      geneSelectionFun = topDiffGenes,
                                      nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                      annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                      gene2GO = geneID2GO)

trans_12_DOWN_pure_hyb_GOdata_MF <- new("topGOdata",
                                      ontology = 'MF',              # Choose "BP", "MF", or "CC"
                                      allGenes = trans_12_DOWN_pure_hyb_genelist,          # Named vector of genes
                                      geneSelectionFun = topDiffGenes,
                                      nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                      annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                      gene2GO = geneID2GO)

trans_12_DOWN_pure_hyb_GOdata_CC <- new("topGOdata",
                                      ontology = 'CC',              # Choose "BP", "MF", or "CC"
                                      allGenes = trans_12_DOWN_pure_hyb_genelist,          # Named vector of genes
                                      geneSelectionFun = topDiffGenes,
                                      nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                      annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                      gene2GO = geneID2GO)

trans_12_DOWN_pure_hyb_resultFisher_BP <- runTest(
  trans_12_DOWN_pure_hyb_GOdata_BP,
  algorithm = "weight01",
  statistic = "fisher")

trans_12_DOWN_pure_hyb_resultFisher_MF <- runTest(
  trans_12_DOWN_pure_hyb_GOdata_MF,
  algorithm = "weight01",
  statistic = "fisher")

trans_12_DOWN_pure_hyb_resultFisher_CC <- runTest(
  trans_12_DOWN_pure_hyb_GOdata_CC,
  algorithm = "weight01",
  statistic = "fisher")

trans_12_DOWN_pure_hyb_GO_BP <- GenTable(
  trans_12_DOWN_pure_hyb_GOdata_BP,
  weight01Fisher = trans_12_DOWN_pure_hyb_resultFisher_BP,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(trans_12_DOWN_pure_hyb_resultFisher_BP)))

# Molecular Function
trans_12_DOWN_pure_hyb_GO_MF <- GenTable(
  trans_12_DOWN_pure_hyb_GOdata_MF,
  weight01Fisher = trans_12_DOWN_pure_hyb_resultFisher_MF,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(trans_12_DOWN_pure_hyb_resultFisher_MF)))

# Cellular Component
trans_12_DOWN_pure_hyb_GO_CC <- GenTable(
  trans_12_DOWN_pure_hyb_GOdata_CC,
  weight01Fisher = trans_12_DOWN_pure_hyb_resultFisher_CC,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(trans_12_DOWN_pure_hyb_resultFisher_CC)))


trans_12_DOWN_pure_hyb_GO_BP = trans_12_DOWN_pure_hyb_GO_BP %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05)

trans_12_DOWN_pure_hyb_GO_MF = trans_12_DOWN_pure_hyb_GO_MF %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) 

trans_12_DOWN_pure_hyb_GO_CC = trans_12_DOWN_pure_hyb_GO_CC %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05)

trans_12_DOWN_pure_hyb_BP_GO_genes = genesInTerm(
  trans_12_DOWN_pure_hyb_GOdata_BP,
  trans_12_DOWN_pure_hyb_GO_BP$GO.ID
)

trans_12_DOWN_pure_hyb_BP_GO_genes_sig <- lapply(
  trans_12_DOWN_pure_hyb_BP_GO_genes,
  function(genes) dplyr::intersect(genes, trans_12_DOWN_pure_hyb_genes$Gene))


trans_12_DOWN_pure_hyb_MF_GO_genes = genesInTerm(
  trans_12_DOWN_pure_hyb_GOdata_MF,
  trans_12_DOWN_pure_hyb_GO_MF$GO.ID
)

trans_12_DOWN_pure_hyb_MF_GO_genes_sig <- lapply(
  trans_12_DOWN_pure_hyb_MF_GO_genes,
  function(genes) dplyr::intersect(genes, trans_12_DOWN_pure_hyb_genes$Gene))


trans_12_DOWN_pure_hyb_CC_GO_genes = genesInTerm(
  trans_12_DOWN_pure_hyb_GOdata_CC,
  trans_12_DOWN_pure_hyb_GO_CC$GO.ID
)

trans_12_DOWN_pure_hyb_CC_GO_genes_sig <- lapply(
  trans_12_DOWN_pure_hyb_CC_GO_genes,
  function(genes) dplyr::intersect(genes, trans_12_DOWN_pure_hyb_genes$Gene))



# Trans 18 UP -------------------------------------------------------------
trans_18_UP_pure_hyb_genes = read_tsv("Trans_18_UP_Pure_vs_hyb_genelist.txt") %>% 
  dplyr::rename(Gene = gene_name)

trans_18_UP_pure_hyb_genelist = trans_18_UP_pure_hyb_genes$Gene

geneID2GO = readMappings(file = "Stickleback_Gene_GO_Map.txt") 
all_genes_universe = names(geneID2GO)

all_genelist = rep(0, length(all_genes_universe))
names(all_genelist) = all_genes_universe
all_genelist[names(all_genelist) %in% trans_18_UP_pure_hyb_genelist] <- 1
trans_18_UP_pure_hyb_genelist <- as.factor(all_genelist)

trans_18_UP_pure_hyb_GOdata_BP <- new("topGOdata",
                                      ontology = 'BP',              # Choose "BP", "MF", or "CC"
                                      allGenes = trans_18_UP_pure_hyb_genelist,          # Named vector of genes
                                      geneSelectionFun = topDiffGenes,
                                      nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                      annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                      gene2GO = geneID2GO)

trans_18_UP_pure_hyb_GOdata_MF <- new("topGOdata",
                                      ontology = 'MF',              # Choose "BP", "MF", or "CC"
                                      allGenes = trans_18_UP_pure_hyb_genelist,          # Named vector of genes
                                      geneSelectionFun = topDiffGenes,
                                      nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                      annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                      gene2GO = geneID2GO)

trans_18_UP_pure_hyb_GOdata_CC <- new("topGOdata",
                                      ontology = 'CC',              # Choose "BP", "MF", or "CC"
                                      allGenes = trans_18_UP_pure_hyb_genelist,          # Named vector of genes
                                      geneSelectionFun = topDiffGenes,
                                      nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                      annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                      gene2GO = geneID2GO)

trans_18_UP_pure_hyb_resultFisher_BP <- runTest(
  trans_18_UP_pure_hyb_GOdata_BP,
  algorithm = "weight01",
  statistic = "fisher")

trans_18_UP_pure_hyb_resultFisher_MF <- runTest(
  trans_18_UP_pure_hyb_GOdata_MF,
  algorithm = "weight01",
  statistic = "fisher")

trans_18_UP_pure_hyb_resultFisher_CC <- runTest(
  trans_18_UP_pure_hyb_GOdata_CC,
  algorithm = "weight01",
  statistic = "fisher")

trans_18_UP_pure_hyb_GO_BP <- GenTable(
  trans_18_UP_pure_hyb_GOdata_BP,
  weight01Fisher = trans_18_UP_pure_hyb_resultFisher_BP,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(trans_18_UP_pure_hyb_resultFisher_BP)))

# Molecular Function
trans_18_UP_pure_hyb_GO_MF <- GenTable(
  trans_18_UP_pure_hyb_GOdata_MF,
  weight01Fisher = trans_18_UP_pure_hyb_resultFisher_MF,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(trans_18_UP_pure_hyb_resultFisher_MF)))

# Cellular Component
trans_18_UP_pure_hyb_GO_CC <- GenTable(
  trans_18_UP_pure_hyb_GOdata_CC,
  weight01Fisher = trans_18_UP_pure_hyb_resultFisher_CC,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(trans_18_UP_pure_hyb_resultFisher_CC)))


trans_18_UP_pure_hyb_GO_BP = trans_18_UP_pure_hyb_GO_BP %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05)

trans_18_UP_pure_hyb_GO_MF = trans_18_UP_pure_hyb_GO_MF %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) 

trans_18_UP_pure_hyb_GO_CC = trans_18_UP_pure_hyb_GO_CC %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05)

trans_18_UP_pure_hyb_BP_GO_genes = genesInTerm(
  trans_18_UP_pure_hyb_GOdata_BP,
  trans_18_UP_pure_hyb_GO_BP$GO.ID
)

trans_18_UP_pure_hyb_BP_GO_genes_sig <- lapply(
  trans_18_UP_pure_hyb_BP_GO_genes,
  function(genes) dplyr::intersect(genes, trans_18_UP_pure_hyb_genes$Gene))


trans_18_UP_pure_hyb_MF_GO_genes = genesInTerm(
  trans_18_UP_pure_hyb_GOdata_MF,
  trans_18_UP_pure_hyb_GO_MF$GO.ID
)

trans_18_UP_pure_hyb_MF_GO_genes_sig <- lapply(
  trans_18_UP_pure_hyb_MF_GO_genes,
  function(genes) dplyr::intersect(genes, trans_18_UP_pure_hyb_genes$Gene))


trans_18_UP_pure_hyb_CC_GO_genes = genesInTerm(
  trans_18_UP_pure_hyb_GOdata_CC,
  trans_18_UP_pure_hyb_GO_CC$GO.ID
)

trans_18_UP_pure_hyb_CC_GO_genes_sig <- lapply(
  trans_18_UP_pure_hyb_CC_GO_genes,
  function(genes) dplyr::intersect(genes, trans_18_UP_pure_hyb_genes$Gene))




# Trans 18 DOWN -----------------------------------------------------------

trans_18_DOWN_pure_hyb_genes = read_tsv("Trans_18_DOWN_Pure_vs_hyb_genelist.txt") %>% 
  dplyr::rename(Gene = gene_name)

trans_18_DOWN_pure_hyb_genelist = trans_18_DOWN_pure_hyb_genes$Gene

geneID2GO = readMappings(file = "Stickleback_Gene_GO_Map.txt") 
all_genes_universe = names(geneID2GO)

all_genelist = rep(0, length(all_genes_universe))
names(all_genelist) = all_genes_universe
all_genelist[names(all_genelist) %in% trans_18_DOWN_pure_hyb_genelist] <- 1
trans_18_DOWN_pure_hyb_genelist <- as.factor(all_genelist)

trans_18_DOWN_pure_hyb_GOdata_BP <- new("topGOdata",
                                      ontology = 'BP',              # Choose "BP", "MF", or "CC"
                                      allGenes = trans_18_DOWN_pure_hyb_genelist,          # Named vector of genes
                                      geneSelectionFun = topDiffGenes,
                                      nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                      annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                      gene2GO = geneID2GO)

trans_18_DOWN_pure_hyb_GOdata_MF <- new("topGOdata",
                                      ontology = 'MF',              # Choose "BP", "MF", or "CC"
                                      allGenes = trans_18_DOWN_pure_hyb_genelist,          # Named vector of genes
                                      geneSelectionFun = topDiffGenes,
                                      nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                      annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                      gene2GO = geneID2GO)

trans_18_DOWN_pure_hyb_GOdata_CC <- new("topGOdata",
                                      ontology = 'CC',              # Choose "BP", "MF", or "CC"
                                      allGenes = trans_18_DOWN_pure_hyb_genelist,          # Named vector of genes
                                      geneSelectionFun = topDiffGenes,
                                      nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                      annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                      gene2GO = geneID2GO)

trans_18_DOWN_pure_hyb_resultFisher_BP <- runTest(
  trans_18_DOWN_pure_hyb_GOdata_BP,
  algorithm = "weight01",
  statistic = "fisher")

trans_18_DOWN_pure_hyb_resultFisher_MF <- runTest(
  trans_18_DOWN_pure_hyb_GOdata_MF,
  algorithm = "weight01",
  statistic = "fisher")

trans_18_DOWN_pure_hyb_resultFisher_CC <- runTest(
  trans_18_DOWN_pure_hyb_GOdata_CC,
  algorithm = "weight01",
  statistic = "fisher")

trans_18_DOWN_pure_hyb_GO_BP <- GenTable(
  trans_18_DOWN_pure_hyb_GOdata_BP,
  weight01Fisher = trans_18_DOWN_pure_hyb_resultFisher_BP,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(trans_18_DOWN_pure_hyb_resultFisher_BP)))

# Molecular Function
trans_18_DOWN_pure_hyb_GO_MF <- GenTable(
  trans_18_DOWN_pure_hyb_GOdata_MF,
  weight01Fisher = trans_18_DOWN_pure_hyb_resultFisher_MF,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(trans_18_DOWN_pure_hyb_resultFisher_MF)))

# Cellular Component
trans_18_DOWN_pure_hyb_GO_CC <- GenTable(
  trans_18_DOWN_pure_hyb_GOdata_CC,
  weight01Fisher = trans_18_DOWN_pure_hyb_resultFisher_CC,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(trans_18_DOWN_pure_hyb_resultFisher_CC)))


trans_18_DOWN_pure_hyb_GO_BP = trans_18_DOWN_pure_hyb_GO_BP %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05)

trans_18_DOWN_pure_hyb_GO_MF = trans_18_DOWN_pure_hyb_GO_MF %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) 

trans_18_DOWN_pure_hyb_GO_CC = trans_18_DOWN_pure_hyb_GO_CC %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05)

trans_18_DOWN_pure_hyb_BP_GO_genes = genesInTerm(
  trans_18_DOWN_pure_hyb_GOdata_BP,
  trans_18_DOWN_pure_hyb_GO_BP$GO.ID
)

trans_18_DOWN_pure_hyb_BP_GO_genes_sig <- lapply(
  trans_18_DOWN_pure_hyb_BP_GO_genes,
  function(genes) dplyr::intersect(genes, trans_18_DOWN_pure_hyb_genes$Gene))


trans_18_DOWN_pure_hyb_MF_GO_genes = genesInTerm(
  trans_18_DOWN_pure_hyb_GOdata_MF,
  trans_18_DOWN_pure_hyb_GO_MF$GO.ID
)

trans_18_DOWN_pure_hyb_MF_GO_genes_sig <- lapply(
  trans_18_DOWN_pure_hyb_MF_GO_genes,
  function(genes) dplyr::intersect(genes, trans_18_DOWN_pure_hyb_genes$Gene))


trans_18_DOWN_pure_hyb_CC_GO_genes = genesInTerm(
  trans_18_DOWN_pure_hyb_GOdata_CC,
  trans_18_DOWN_pure_hyb_GO_CC$GO.ID
)

trans_18_DOWN_pure_hyb_CC_GO_genes_sig <- lapply(
  trans_18_DOWN_pure_hyb_CC_GO_genes,
  function(genes) dplyr::intersect(genes, trans_18_DOWN_pure_hyb_genes$Gene))



# DEG AS mismatch 12 ------------------------------------------------------
mismatch_12_pure_hyb_genes = read_tsv("Mismatch_AS_DEG_genes_12.txt", 
                                      col_names = 'Gene') 

# %>% 
#   dplyr::rename(Gene = gene_name)

mismatch_12_pure_hyb_genelist = mismatch_12_pure_hyb_genes$Gene

geneID2GO = readMappings(file = "Stickleback_Gene_GO_Map.txt") 
all_genes_universe = names(geneID2GO)

all_genelist = rep(0, length(all_genes_universe))
names(all_genelist) = all_genes_universe
all_genelist[names(all_genelist) %in% mismatch_12_pure_hyb_genelist] <- 1
mismatch_12_pure_hyb_genelist <- as.factor(all_genelist)

mismatch_12_pure_hyb_GOdata_BP <- new("topGOdata",
                                        ontology = 'BP',              # Choose "BP", "MF", or "CC"
                                        allGenes = mismatch_12_pure_hyb_genelist,          # Named vector of genes
                                        geneSelectionFun = topDiffGenes,
                                        nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                        annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                        gene2GO = geneID2GO)

mismatch_12_pure_hyb_GOdata_MF <- new("topGOdata",
                                        ontology = 'MF',              # Choose "BP", "MF", or "CC"
                                        allGenes = mismatch_12_pure_hyb_genelist,          # Named vector of genes
                                        geneSelectionFun = topDiffGenes,
                                        nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                        annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                        gene2GO = geneID2GO)

mismatch_12_pure_hyb_GOdata_CC <- new("topGOdata",
                                        ontology = 'CC',              # Choose "BP", "MF", or "CC"
                                        allGenes = mismatch_12_pure_hyb_genelist,          # Named vector of genes
                                        geneSelectionFun = topDiffGenes,
                                        nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                        annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                        gene2GO = geneID2GO)

mismatch_12_pure_hyb_resultFisher_BP <- runTest(
  mismatch_12_pure_hyb_GOdata_BP,
  algorithm = "weight01",
  statistic = "fisher")

mismatch_12_pure_hyb_resultFisher_MF <- runTest(
  mismatch_12_pure_hyb_GOdata_MF,
  algorithm = "weight01",
  statistic = "fisher")

mismatch_12_pure_hyb_resultFisher_CC <- runTest(
  mismatch_12_pure_hyb_GOdata_CC,
  algorithm = "weight01",
  statistic = "fisher")

mismatch_12_pure_hyb_GO_BP <- GenTable(
  mismatch_12_pure_hyb_GOdata_BP,
  weight01Fisher = mismatch_12_pure_hyb_resultFisher_BP,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(mismatch_12_pure_hyb_resultFisher_BP)))

# Molecular Function
mismatch_12_pure_hyb_GO_MF <- GenTable(
  mismatch_12_pure_hyb_GOdata_MF,
  weight01Fisher = mismatch_12_pure_hyb_resultFisher_MF,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(mismatch_12_pure_hyb_resultFisher_MF)))

# Cellular Component
mismatch_12_pure_hyb_GO_CC <- GenTable(
  mismatch_12_pure_hyb_GOdata_CC,
  weight01Fisher = mismatch_12_pure_hyb_resultFisher_CC,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(mismatch_12_pure_hyb_resultFisher_CC)))


mismatch_12_pure_hyb_GO_BP = mismatch_12_pure_hyb_GO_BP %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(GO_process = 'BP')

mismatch_12_pure_hyb_GO_MF = mismatch_12_pure_hyb_GO_MF %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(GO_process = 'MF')

mismatch_12_pure_hyb_GO_CC = mismatch_12_pure_hyb_GO_CC %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(GO_process = 'CC')

bind_rows(mismatch_12_pure_hyb_GO_BP, 
          mismatch_12_pure_hyb_GO_MF, 
          mismatch_12_pure_hyb_GO_CC) %>% 
  write_csv('Mismatch_12_DEG_AS_TopGO.csv')


mismatch_12_pure_hyb_BP_GO_genes = genesInTerm(
  mismatch_12_pure_hyb_GOdata_BP,
  mismatch_12_pure_hyb_GO_BP$GO.ID
)

mismatch_12_pure_hyb_BP_GO_genes_sig <- lapply(
  mismatch_12_pure_hyb_BP_GO_genes,
  function(genes) dplyr::intersect(genes, mismatch_12_pure_hyb_genes$Gene))


mismatch_12_pure_hyb_MF_GO_genes = genesInTerm(
  mismatch_12_pure_hyb_GOdata_MF,
  mismatch_12_pure_hyb_GO_MF$GO.ID
)

mismatch_12_pure_hyb_MF_GO_genes_sig <- lapply(
  mismatch_12_pure_hyb_MF_GO_genes,
  function(genes) dplyr::intersect(genes, mismatch_12_pure_hyb_genes$Gene))


mismatch_12_pure_hyb_CC_GO_genes = genesInTerm(
  mismatch_12_pure_hyb_GOdata_CC,
  mismatch_12_pure_hyb_GO_CC$GO.ID
)

mismatch_12_pure_hyb_CC_GO_genes_sig <- lapply(
  mismatch_12_pure_hyb_CC_GO_genes,
  function(genes) dplyr::intersect(genes, mismatch_12_pure_hyb_genes$Gene))


# DEG AS mismatch 18 ------------------------------------------------------

mismatch_18_pure_hyb_genes = read_tsv("Mismatch_AS_DEG_genes_18.txt", 
                                      col_names = 'Gene') 

# %>% 
#   dplyr::rename(Gene = gene_name)

mismatch_18_pure_hyb_genelist = mismatch_18_pure_hyb_genes$Gene

geneID2GO = readMappings(file = "Stickleback_Gene_GO_Map.txt") 
all_genes_universe = names(geneID2GO)

all_genelist = rep(0, length(all_genes_universe))
names(all_genelist) = all_genes_universe
all_genelist[names(all_genelist) %in% mismatch_18_pure_hyb_genelist] <- 1
mismatch_18_pure_hyb_genelist <- as.factor(all_genelist)

mismatch_18_pure_hyb_GOdata_BP <- new("topGOdata",
                                      ontology = 'BP',              # Choose "BP", "MF", or "CC"
                                      allGenes = mismatch_18_pure_hyb_genelist,          # Named vector of genes
                                      geneSelectionFun = topDiffGenes,
                                      nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                      annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                      gene2GO = geneID2GO)

mismatch_18_pure_hyb_GOdata_MF <- new("topGOdata",
                                      ontology = 'MF',              # Choose "BP", "MF", or "CC"
                                      allGenes = mismatch_18_pure_hyb_genelist,          # Named vector of genes
                                      geneSelectionFun = topDiffGenes,
                                      nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                      annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                      gene2GO = geneID2GO)

mismatch_18_pure_hyb_GOdata_CC <- new("topGOdata",
                                      ontology = 'CC',              # Choose "BP", "MF", or "CC"
                                      allGenes = mismatch_18_pure_hyb_genelist,          # Named vector of genes
                                      geneSelectionFun = topDiffGenes,
                                      nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                      annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                      gene2GO = geneID2GO)

mismatch_18_pure_hyb_resultFisher_BP <- runTest(
  mismatch_18_pure_hyb_GOdata_BP,
  algorithm = "weight01",
  statistic = "fisher")

mismatch_18_pure_hyb_resultFisher_MF <- runTest(
  mismatch_18_pure_hyb_GOdata_MF,
  algorithm = "weight01",
  statistic = "fisher")

mismatch_18_pure_hyb_resultFisher_CC <- runTest(
  mismatch_18_pure_hyb_GOdata_CC,
  algorithm = "weight01",
  statistic = "fisher")

mismatch_18_pure_hyb_GO_BP <- GenTable(
  mismatch_18_pure_hyb_GOdata_BP,
  weight01Fisher = mismatch_18_pure_hyb_resultFisher_BP,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(mismatch_18_pure_hyb_resultFisher_BP)))

# Molecular Function
mismatch_18_pure_hyb_GO_MF <- GenTable(
  mismatch_18_pure_hyb_GOdata_MF,
  weight01Fisher = mismatch_18_pure_hyb_resultFisher_MF,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(mismatch_18_pure_hyb_resultFisher_MF)))

# Cellular Component
mismatch_18_pure_hyb_GO_CC <- GenTable(
  mismatch_18_pure_hyb_GOdata_CC,
  weight01Fisher = mismatch_18_pure_hyb_resultFisher_CC,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(mismatch_18_pure_hyb_resultFisher_CC)))


mismatch_18_pure_hyb_GO_BP = mismatch_18_pure_hyb_GO_BP %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(GO_process = 'BP')

mismatch_18_pure_hyb_GO_MF = mismatch_18_pure_hyb_GO_MF %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(GO_process = 'MF')

mismatch_18_pure_hyb_GO_CC = mismatch_18_pure_hyb_GO_CC %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(GO_process = 'CC')

bind_rows(mismatch_18_pure_hyb_GO_BP, 
          mismatch_18_pure_hyb_GO_MF, 
          mismatch_18_pure_hyb_GO_CC) %>% 
  write_csv('mismatch_18_DEG_AS_TopGO.csv')


mismatch_18_pure_hyb_BP_GO_genes = genesInTerm(
  mismatch_18_pure_hyb_GOdata_BP,
  mismatch_18_pure_hyb_GO_BP$GO.ID
)

mismatch_18_pure_hyb_BP_GO_genes_sig <- lapply(
  mismatch_18_pure_hyb_BP_GO_genes,
  function(genes) dplyr::intersect(genes, mismatch_18_pure_hyb_genes$Gene))


mismatch_18_pure_hyb_MF_GO_genes = genesInTerm(
  mismatch_18_pure_hyb_GOdata_MF,
  mismatch_18_pure_hyb_GO_MF$GO.ID
)

mismatch_18_pure_hyb_MF_GO_genes_sig <- lapply(
  mismatch_18_pure_hyb_MF_GO_genes,
  function(genes) dplyr::intersect(genes, mismatch_18_pure_hyb_genes$Gene))


mismatch_18_pure_hyb_CC_GO_genes = genesInTerm(
  mismatch_18_pure_hyb_GOdata_CC,
  mismatch_18_pure_hyb_GO_CC$GO.ID
)

mismatch_18_pure_hyb_CC_GO_genes_sig <- lapply(
  mismatch_18_pure_hyb_CC_GO_genes,
  function(genes) dplyr::intersect(genes, mismatch_18_pure_hyb_genes$Gene))


# mismatch DEG AS ribo 12 -------------------------------------------------
mismatch_12_ribo_pure_hyb_genes = read_tsv("Mismatch_AS_DEG_genes_12_RIBOSOMAL.txt", 
                                      col_names = 'Gene') 

# %>% 
#   dplyr::rename(Gene = gene_name)

mismatch_12_ribo_pure_hyb_genelist = mismatch_12_ribo_pure_hyb_genes$Gene

geneID2GO = readMappings(file = "Stickleback_Gene_GO_Map.txt") 
all_genes_universe = names(geneID2GO)

all_genelist = rep(0, length(all_genes_universe))
names(all_genelist) = all_genes_universe
all_genelist[names(all_genelist) %in% mismatch_12_ribo_pure_hyb_genelist] <- 1
mismatch_12_ribo_pure_hyb_genelist <- as.factor(all_genelist)

mismatch_12_ribo_pure_hyb_GOdata_BP <- new("topGOdata",
                                      ontology = 'BP',              # Choose "BP", "MF", or "CC"
                                      allGenes = mismatch_12_ribo_pure_hyb_genelist,          # Named vector of genes
                                      geneSelectionFun = topDiffGenes,
                                      nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                      annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                      gene2GO = geneID2GO)

mismatch_12_ribo_pure_hyb_GOdata_MF <- new("topGOdata",
                                      ontology = 'MF',              # Choose "BP", "MF", or "CC"
                                      allGenes = mismatch_12_ribo_pure_hyb_genelist,          # Named vector of genes
                                      geneSelectionFun = topDiffGenes,
                                      nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                      annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                      gene2GO = geneID2GO)

mismatch_12_ribo_pure_hyb_GOdata_CC <- new("topGOdata",
                                      ontology = 'CC',              # Choose "BP", "MF", or "CC"
                                      allGenes = mismatch_12_ribo_pure_hyb_genelist,          # Named vector of genes
                                      geneSelectionFun = topDiffGenes,
                                      nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                      annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                      gene2GO = geneID2GO)

mismatch_12_ribo_pure_hyb_resultFisher_BP <- runTest(
  mismatch_12_ribo_pure_hyb_GOdata_BP,
  algorithm = "weight01",
  statistic = "fisher")

mismatch_12_ribo_pure_hyb_resultFisher_MF <- runTest(
  mismatch_12_ribo_pure_hyb_GOdata_MF,
  algorithm = "weight01",
  statistic = "fisher")

mismatch_12_ribo_pure_hyb_resultFisher_CC <- runTest(
  mismatch_12_ribo_pure_hyb_GOdata_CC,
  algorithm = "weight01",
  statistic = "fisher")

mismatch_12_ribo_pure_hyb_GO_BP <- GenTable(
  mismatch_12_ribo_pure_hyb_GOdata_BP,
  weight01Fisher = mismatch_12_ribo_pure_hyb_resultFisher_BP,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(mismatch_12_ribo_pure_hyb_resultFisher_BP)))

# Molecular Function
mismatch_12_ribo_pure_hyb_GO_MF <- GenTable(
  mismatch_12_ribo_pure_hyb_GOdata_MF,
  weight01Fisher = mismatch_12_ribo_pure_hyb_resultFisher_MF,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(mismatch_12_ribo_pure_hyb_resultFisher_MF)))

# Cellular Component
mismatch_12_ribo_pure_hyb_GO_CC <- GenTable(
  mismatch_12_ribo_pure_hyb_GOdata_CC,
  weight01Fisher = mismatch_12_ribo_pure_hyb_resultFisher_CC,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(mismatch_12_ribo_pure_hyb_resultFisher_CC)))


mismatch_12_ribo_pure_hyb_GO_BP = mismatch_12_ribo_pure_hyb_GO_BP %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(GO_process = 'BP')

mismatch_12_ribo_pure_hyb_GO_MF = mismatch_12_ribo_pure_hyb_GO_MF %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(GO_process = 'MF')

mismatch_12_ribo_pure_hyb_GO_CC = mismatch_12_ribo_pure_hyb_GO_CC %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(GO_process = 'CC')

bind_rows(mismatch_12_ribo_pure_hyb_GO_BP, 
          mismatch_12_ribo_pure_hyb_GO_MF, 
          mismatch_12_ribo_pure_hyb_GO_CC) %>% 
  write_csv('mismatch_12_ribo_DEG_AS_TopGO.csv')


mismatch_12_ribo_pure_hyb_BP_GO_genes = genesInTerm(
  mismatch_12_ribo_pure_hyb_GOdata_BP,
  mismatch_12_ribo_pure_hyb_GO_BP$GO.ID
)

mismatch_12_ribo_pure_hyb_BP_GO_genes_sig <- lapply(
  mismatch_12_ribo_pure_hyb_BP_GO_genes,
  function(genes) dplyr::intersect(genes, mismatch_12_ribo_pure_hyb_genes$Gene))


mismatch_12_ribo_pure_hyb_MF_GO_genes = genesInTerm(
  mismatch_12_ribo_pure_hyb_GOdata_MF,
  mismatch_12_ribo_pure_hyb_GO_MF$GO.ID
)

mismatch_12_ribo_pure_hyb_MF_GO_genes_sig <- lapply(
  mismatch_12_ribo_pure_hyb_MF_GO_genes,
  function(genes) dplyr::intersect(genes, mismatch_12_ribo_pure_hyb_genes$Gene))


mismatch_12_ribo_pure_hyb_CC_GO_genes = genesInTerm(
  mismatch_12_ribo_pure_hyb_GOdata_CC,
  mismatch_12_ribo_pure_hyb_GO_CC$GO.ID
)

mismatch_12_ribo_pure_hyb_CC_GO_genes_sig <- lapply(
  mismatch_12_ribo_pure_hyb_CC_GO_genes,
  function(genes) dplyr::intersect(genes, mismatch_12_ribo_pure_hyb_genes$Gene))



# mismatch DEG AS ribo 18 -------------------------------------------------
mismatch_18_ribo_pure_hyb_genes = read_tsv("Mismatch_AS_DEG_genes_18_RIBOSOMAL.txt", 
                                           col_names = 'Gene') 

# %>% 
#   dplyr::rename(Gene = gene_name)

mismatch_18_ribo_pure_hyb_genelist = mismatch_18_ribo_pure_hyb_genes$Gene

geneID2GO = readMappings(file = "Stickleback_Gene_GO_Map.txt") 
all_genes_universe = names(geneID2GO)

all_genelist = rep(0, length(all_genes_universe))
names(all_genelist) = all_genes_universe
all_genelist[names(all_genelist) %in% mismatch_18_ribo_pure_hyb_genelist] <- 1
mismatch_18_ribo_pure_hyb_genelist <- as.factor(all_genelist)

mismatch_18_ribo_pure_hyb_GOdata_BP <- new("topGOdata",
                                           ontology = 'BP',              # Choose "BP", "MF", or "CC"
                                           allGenes = mismatch_18_ribo_pure_hyb_genelist,          # Named vector of genes
                                           geneSelectionFun = topDiffGenes,
                                           nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                           annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                           gene2GO = geneID2GO)

mismatch_18_ribo_pure_hyb_GOdata_MF <- new("topGOdata",
                                           ontology = 'MF',              # Choose "BP", "MF", or "CC"
                                           allGenes = mismatch_18_ribo_pure_hyb_genelist,          # Named vector of genes
                                           geneSelectionFun = topDiffGenes,
                                           nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                           annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                           gene2GO = geneID2GO)

mismatch_18_ribo_pure_hyb_GOdata_CC <- new("topGOdata",
                                           ontology = 'CC',              # Choose "BP", "MF", or "CC"
                                           allGenes = mismatch_18_ribo_pure_hyb_genelist,          # Named vector of genes
                                           geneSelectionFun = topDiffGenes,
                                           nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                           annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                           gene2GO = geneID2GO)

mismatch_18_ribo_pure_hyb_resultFisher_BP <- runTest(
  mismatch_18_ribo_pure_hyb_GOdata_BP,
  algorithm = "weight01",
  statistic = "fisher")

mismatch_18_ribo_pure_hyb_resultFisher_MF <- runTest(
  mismatch_18_ribo_pure_hyb_GOdata_MF,
  algorithm = "weight01",
  statistic = "fisher")

mismatch_18_ribo_pure_hyb_resultFisher_CC <- runTest(
  mismatch_18_ribo_pure_hyb_GOdata_CC,
  algorithm = "weight01",
  statistic = "fisher")

mismatch_18_ribo_pure_hyb_GO_BP <- GenTable(
  mismatch_18_ribo_pure_hyb_GOdata_BP,
  weight01Fisher = mismatch_18_ribo_pure_hyb_resultFisher_BP,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(mismatch_18_ribo_pure_hyb_resultFisher_BP)))

# Molecular Function
mismatch_18_ribo_pure_hyb_GO_MF <- GenTable(
  mismatch_18_ribo_pure_hyb_GOdata_MF,
  weight01Fisher = mismatch_18_ribo_pure_hyb_resultFisher_MF,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(mismatch_18_ribo_pure_hyb_resultFisher_MF)))

# Cellular Component
mismatch_18_ribo_pure_hyb_GO_CC <- GenTable(
  mismatch_18_ribo_pure_hyb_GOdata_CC,
  weight01Fisher = mismatch_18_ribo_pure_hyb_resultFisher_CC,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(mismatch_18_ribo_pure_hyb_resultFisher_CC)))


mismatch_18_ribo_pure_hyb_GO_BP = mismatch_18_ribo_pure_hyb_GO_BP %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(GO_process = 'BP')

mismatch_18_ribo_pure_hyb_GO_MF = mismatch_18_ribo_pure_hyb_GO_MF %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(GO_process = 'MF')

mismatch_18_ribo_pure_hyb_GO_CC = mismatch_18_ribo_pure_hyb_GO_CC %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(GO_process = 'CC')

bind_rows(mismatch_18_ribo_pure_hyb_GO_BP, 
          mismatch_18_ribo_pure_hyb_GO_MF, 
          mismatch_18_ribo_pure_hyb_GO_CC) %>% 
  write_csv('mismatch_18_ribo_DEG_AS_TopGO.csv')


mismatch_18_ribo_pure_hyb_BP_GO_genes = genesInTerm(
  mismatch_18_ribo_pure_hyb_GOdata_BP,
  mismatch_18_ribo_pure_hyb_GO_BP$GO.ID
)

mismatch_18_ribo_pure_hyb_BP_GO_genes_sig <- lapply(
  mismatch_18_ribo_pure_hyb_BP_GO_genes,
  function(genes) dplyr::intersect(genes, mismatch_18_ribo_pure_hyb_genes$Gene))


mismatch_18_ribo_pure_hyb_MF_GO_genes = genesInTerm(
  mismatch_18_ribo_pure_hyb_GOdata_MF,
  mismatch_18_ribo_pure_hyb_GO_MF$GO.ID
)

mismatch_18_ribo_pure_hyb_MF_GO_genes_sig <- lapply(
  mismatch_18_ribo_pure_hyb_MF_GO_genes,
  function(genes) dplyr::intersect(genes, mismatch_18_ribo_pure_hyb_genes$Gene))


mismatch_18_ribo_pure_hyb_CC_GO_genes = genesInTerm(
  mismatch_18_ribo_pure_hyb_GOdata_CC,
  mismatch_18_ribo_pure_hyb_GO_CC$GO.ID
)

mismatch_18_ribo_pure_hyb_CC_GO_genes_sig <- lapply(
  mismatch_18_ribo_pure_hyb_CC_GO_genes,
  function(genes) dplyr::intersect(genes, mismatch_18_ribo_pure_hyb_genes$Gene))



# AS amb plast ------------------------------------------------------------
as_amb_plast_genes = read_tsv("AS_amb_plast_genes.txt") %>%
  dplyr::rename(Gene = gene_name)

as_amb_plast_genelist = as_amb_plast_genes$Gene

geneID2GO = readMappings(file = "Stickleback_Gene_GO_Map.txt") 
all_genes_universe = names(geneID2GO)

all_genelist = rep(0, length(all_genes_universe))
names(all_genelist) = all_genes_universe
all_genelist[names(all_genelist) %in% as_amb_plast_genelist] <- 1
as_amb_plast_genelist <- as.factor(all_genelist)

as_amb_plast_GOdata_BP <- new("topGOdata",
                                           ontology = 'BP',              # Choose "BP", "MF", or "CC"
                                           allGenes = as_amb_plast_genelist,          # Named vector of genes
                                           geneSelectionFun = topDiffGenes,
                                           nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                           annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                           gene2GO = geneID2GO)

as_amb_plast_GOdata_MF <- new("topGOdata",
                                           ontology = 'MF',              # Choose "BP", "MF", or "CC"
                                           allGenes = as_amb_plast_genelist,          # Named vector of genes
                                           geneSelectionFun = topDiffGenes,
                                           nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                           annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                           gene2GO = geneID2GO)

as_amb_plast_GOdata_CC <- new("topGOdata",
                                           ontology = 'CC',              # Choose "BP", "MF", or "CC"
                                           allGenes = as_amb_plast_genelist,          # Named vector of genes
                                           geneSelectionFun = topDiffGenes,
                                           nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                           annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                           gene2GO = geneID2GO)

as_amb_plast_resultFisher_BP <- runTest(
  as_amb_plast_GOdata_BP,
  algorithm = "weight01",
  statistic = "fisher")

as_amb_plast_resultFisher_MF <- runTest(
  as_amb_plast_GOdata_MF,
  algorithm = "weight01",
  statistic = "fisher")

as_amb_plast_resultFisher_CC <- runTest(
  as_amb_plast_GOdata_CC,
  algorithm = "weight01",
  statistic = "fisher")

as_amb_plast_GO_BP <- GenTable(
  as_amb_plast_GOdata_BP,
  weight01Fisher = as_amb_plast_resultFisher_BP,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(as_amb_plast_resultFisher_BP)))

# Molecular Function
as_amb_plast_GO_MF <- GenTable(
  as_amb_plast_GOdata_MF,
  weight01Fisher = as_amb_plast_resultFisher_MF,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(as_amb_plast_resultFisher_MF)))

# Cellular Component
as_amb_plast_GO_CC <- GenTable(
  as_amb_plast_GOdata_CC,
  weight01Fisher = as_amb_plast_resultFisher_CC,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(as_amb_plast_resultFisher_CC)))


as_amb_plast_GO_BP = as_amb_plast_GO_BP %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(GO_process = 'BP')

as_amb_plast_GO_MF = as_amb_plast_GO_MF %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(GO_process = 'MF')

as_amb_plast_GO_CC = as_amb_plast_GO_CC %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(GO_process = 'CC')

bind_rows(as_amb_plast_GO_BP, 
          as_amb_plast_GO_MF, 
          as_amb_plast_GO_CC) %>% 
  write_csv('AS_amb_plast_TopGO.csv')


as_amb_plast_BP_GO_genes = genesInTerm(
  as_amb_plast_GOdata_BP,
  as_amb_plast_GO_BP$GO.ID
)

as_amb_plast_BP_GO_genes_sig <- lapply(
  as_amb_plast_BP_GO_genes,
  function(genes) dplyr::intersect(genes, as_amb_plast_genes$Gene))


as_amb_plast_MF_GO_genes = genesInTerm(
  as_amb_plast_GOdata_MF,
  as_amb_plast_GO_MF$GO.ID
)

as_amb_plast_MF_GO_genes_sig <- lapply(
  as_amb_plast_MF_GO_genes,
  function(genes) dplyr::intersect(genes, as_amb_plast_genes$Gene))


as_amb_plast_CC_GO_genes = genesInTerm(
  as_amb_plast_GOdata_CC,
  as_amb_plast_GO_CC$GO.ID
)

as_amb_plast_CC_GO_genes_sig <- lapply(
  as_amb_plast_CC_GO_genes,
  function(genes) dplyr::intersect(genes, as_amb_plast_genes$Gene))



# AS geo plast ------------------------------------------------------------

as_geo_plast_genes = read_tsv("AS_geo_plast_genes.txt") %>%
  dplyr::rename(Gene = gene_name)

as_geo_plast_genelist = as_geo_plast_genes$Gene

geneID2GO = readMappings(file = "Stickleback_Gene_GO_Map.txt") 
all_genes_universe = names(geneID2GO)

all_genelist = rep(0, length(all_genes_universe))
names(all_genelist) = all_genes_universe
all_genelist[names(all_genelist) %in% as_geo_plast_genelist] <- 1
as_geo_plast_genelist <- as.factor(all_genelist)

as_geo_plast_GOdata_BP <- new("topGOdata",
                              ontology = 'BP',              # Choose "BP", "MF", or "CC"
                              allGenes = as_geo_plast_genelist,          # Named vector of genes
                              geneSelectionFun = topDiffGenes,
                              nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                              annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                              gene2GO = geneID2GO)

as_geo_plast_GOdata_MF <- new("topGOdata",
                              ontology = 'MF',              # Choose "BP", "MF", or "CC"
                              allGenes = as_geo_plast_genelist,          # Named vector of genes
                              geneSelectionFun = topDiffGenes,
                              nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                              annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                              gene2GO = geneID2GO)

as_geo_plast_GOdata_CC <- new("topGOdata",
                              ontology = 'CC',              # Choose "BP", "MF", or "CC"
                              allGenes = as_geo_plast_genelist,          # Named vector of genes
                              geneSelectionFun = topDiffGenes,
                              nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                              annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                              gene2GO = geneID2GO)

as_geo_plast_resultFisher_BP <- runTest(
  as_geo_plast_GOdata_BP,
  algorithm = "weight01",
  statistic = "fisher")

as_geo_plast_resultFisher_MF <- runTest(
  as_geo_plast_GOdata_MF,
  algorithm = "weight01",
  statistic = "fisher")

as_geo_plast_resultFisher_CC <- runTest(
  as_geo_plast_GOdata_CC,
  algorithm = "weight01",
  statistic = "fisher")

as_geo_plast_GO_BP <- GenTable(
  as_geo_plast_GOdata_BP,
  weight01Fisher = as_geo_plast_resultFisher_BP,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(as_geo_plast_resultFisher_BP)))

# Molecular Function
as_geo_plast_GO_MF <- GenTable(
  as_geo_plast_GOdata_MF,
  weight01Fisher = as_geo_plast_resultFisher_MF,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(as_geo_plast_resultFisher_MF)))

# Cellular Component
as_geo_plast_GO_CC <- GenTable(
  as_geo_plast_GOdata_CC,
  weight01Fisher = as_geo_plast_resultFisher_CC,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(as_geo_plast_resultFisher_CC)))


as_geo_plast_GO_BP = as_geo_plast_GO_BP %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(GO_process = 'BP')

as_geo_plast_GO_MF = as_geo_plast_GO_MF %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(GO_process = 'MF')

as_geo_plast_GO_CC = as_geo_plast_GO_CC %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(GO_process = 'CC')

bind_rows(as_geo_plast_GO_BP, 
          as_geo_plast_GO_MF, 
          as_geo_plast_GO_CC) %>% 
  write_csv('AS_geo_plast_TopGO.csv')


as_geo_plast_BP_GO_genes = genesInTerm(
  as_geo_plast_GOdata_BP,
  as_geo_plast_GO_BP$GO.ID
)

as_geo_plast_BP_GO_genes_sig <- lapply(
  as_geo_plast_BP_GO_genes,
  function(genes) dplyr::intersect(genes, as_geo_plast_genes$Gene))


as_geo_plast_MF_GO_genes = genesInTerm(
  as_geo_plast_GOdata_MF,
  as_geo_plast_GO_MF$GO.ID
)

as_geo_plast_MF_GO_genes_sig <- lapply(
  as_geo_plast_MF_GO_genes,
  function(genes) dplyr::intersect(genes, as_geo_plast_genes$Gene))


as_geo_plast_CC_GO_genes = genesInTerm(
  as_geo_plast_GOdata_CC,
  as_geo_plast_GO_CC$GO.ID
)

as_geo_plast_CC_GO_genes_sig <- lapply(
  as_geo_plast_CC_GO_genes,
  function(genes) dplyr::intersect(genes, as_geo_plast_genes$Gene))

# AS hyb plast ------------------------------------------------------------

as_hyb_plast_genes = read_tsv("AS_hyb_plast_genes.txt") %>%
  dplyr::rename(Gene = gene_name)

as_hyb_plast_genelist = as_hyb_plast_genes$Gene

geneID2GO = readMappings(file = "Stickleback_Gene_GO_Map.txt") 
all_genes_universe = names(geneID2GO)

all_genelist = rep(0, length(all_genes_universe))
names(all_genelist) = all_genes_universe
all_genelist[names(all_genelist) %in% as_hyb_plast_genelist] <- 1
as_hyb_plast_genelist <- as.factor(all_genelist)

as_hyb_plast_GOdata_BP <- new("topGOdata",
                              ontology = 'BP',              # Choose "BP", "MF", or "CC"
                              allGenes = as_hyb_plast_genelist,          # Named vector of genes
                              geneSelectionFun = topDiffGenes,
                              nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                              annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                              gene2GO = geneID2GO)

as_hyb_plast_GOdata_MF <- new("topGOdata",
                              ontology = 'MF',              # Choose "BP", "MF", or "CC"
                              allGenes = as_hyb_plast_genelist,          # Named vector of genes
                              geneSelectionFun = topDiffGenes,
                              nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                              annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                              gene2GO = geneID2GO)

as_hyb_plast_GOdata_CC <- new("topGOdata",
                              ontology = 'CC',              # Choose "BP", "MF", or "CC"
                              allGenes = as_hyb_plast_genelist,          # Named vector of genes
                              geneSelectionFun = topDiffGenes,
                              nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                              annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                              gene2GO = geneID2GO)

as_hyb_plast_resultFisher_BP <- runTest(
  as_hyb_plast_GOdata_BP,
  algorithm = "weight01",
  statistic = "fisher")

as_hyb_plast_resultFisher_MF <- runTest(
  as_hyb_plast_GOdata_MF,
  algorithm = "weight01",
  statistic = "fisher")

as_hyb_plast_resultFisher_CC <- runTest(
  as_hyb_plast_GOdata_CC,
  algorithm = "weight01",
  statistic = "fisher")

as_hyb_plast_GO_BP <- GenTable(
  as_hyb_plast_GOdata_BP,
  weight01Fisher = as_hyb_plast_resultFisher_BP,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(as_hyb_plast_resultFisher_BP)))

# Molecular Function
as_hyb_plast_GO_MF <- GenTable(
  as_hyb_plast_GOdata_MF,
  weight01Fisher = as_hyb_plast_resultFisher_MF,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(as_hyb_plast_resultFisher_MF)))

# Cellular Component
as_hyb_plast_GO_CC <- GenTable(
  as_hyb_plast_GOdata_CC,
  weight01Fisher = as_hyb_plast_resultFisher_CC,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(as_hyb_plast_resultFisher_CC)))


as_hyb_plast_GO_BP = as_hyb_plast_GO_BP %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(GO_process = 'BP')

as_hyb_plast_GO_MF = as_hyb_plast_GO_MF %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(GO_process = 'MF')

as_hyb_plast_GO_CC = as_hyb_plast_GO_CC %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(GO_process = 'CC')

bind_rows(as_hyb_plast_GO_BP, 
          as_hyb_plast_GO_MF, 
          as_hyb_plast_GO_CC) %>% 
  write_csv('AS_hyb_plast_TopGO.csv')


as_hyb_plast_BP_GO_genes = genesInTerm(
  as_hyb_plast_GOdata_BP,
  as_hyb_plast_GO_BP$GO.ID
)

as_hyb_plast_BP_GO_genes_sig <- lapply(
  as_hyb_plast_BP_GO_genes,
  function(genes) dplyr::intersect(genes, as_hyb_plast_genes$Gene))


as_hyb_plast_MF_GO_genes = genesInTerm(
  as_hyb_plast_GOdata_MF,
  as_hyb_plast_GO_MF$GO.ID
)

as_hyb_plast_MF_GO_genes_sig <- lapply(
  as_hyb_plast_MF_GO_genes,
  function(genes) dplyr::intersect(genes, as_hyb_plast_genes$Gene))


as_hyb_plast_CC_GO_genes = genesInTerm(
  as_hyb_plast_GOdata_CC,
  as_hyb_plast_GO_CC$GO.ID
)

as_hyb_plast_CC_GO_genes_sig <- lapply(
  as_hyb_plast_CC_GO_genes,
  function(genes) dplyr::intersect(genes, as_hyb_plast_genes$Gene))


# DEG AS overlap upreg 12 -------------------------------------------------
overlap_upreg_genes_12 = read_tsv("DEG_AS_overlap_Upreg_12.txt", 
                              col_names = 'Gene') %>% 
  unique()

overlap_upreg_genes_12_genelist = overlap_upreg_genes_12$Gene

geneID2GO = readMappings(file = "Stickleback_Gene_GO_Map.txt") 
all_genes_universe = names(geneID2GO)

all_genelist = rep(0, length(all_genes_universe))
names(all_genelist) = all_genes_universe
all_genelist[names(all_genelist) %in% overlap_upreg_genes_12_genelist] <- 1
overlap_upreg_genes_12_genelist <- as.factor(all_genelist)

overlap_upreg_genes_12_GOdata_BP <- new("topGOdata",
                              ontology = 'BP',              # Choose "BP", "MF", or "CC"
                              allGenes = overlap_upreg_genes_12_genelist,          # Named vector of genes
                              geneSelectionFun = topDiffGenes,
                              nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                              annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                              gene2GO = geneID2GO)

overlap_upreg_genes_12_GOdata_MF <- new("topGOdata",
                              ontology = 'MF',              # Choose "BP", "MF", or "CC"
                              allGenes = overlap_upreg_genes_12_genelist,          # Named vector of genes
                              geneSelectionFun = topDiffGenes,
                              nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                              annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                              gene2GO = geneID2GO)

overlap_upreg_genes_12_GOdata_CC <- new("topGOdata",
                              ontology = 'CC',              # Choose "BP", "MF", or "CC"
                              allGenes = overlap_upreg_genes_12_genelist,          # Named vector of genes
                              geneSelectionFun = topDiffGenes,
                              nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                              annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                              gene2GO = geneID2GO)

overlap_upreg_genes_12_resultFisher_BP <- runTest(
  overlap_upreg_genes_12_GOdata_BP,
  algorithm = "weight01",
  statistic = "fisher")

overlap_upreg_genes_12_resultFisher_MF <- runTest(
  overlap_upreg_genes_12_GOdata_MF,
  algorithm = "weight01",
  statistic = "fisher")

overlap_upreg_genes_12_resultFisher_CC <- runTest(
  overlap_upreg_genes_12_GOdata_CC,
  algorithm = "weight01",
  statistic = "fisher")

overlap_upreg_genes_12_GO_BP <- GenTable(
  overlap_upreg_genes_12_GOdata_BP,
  weight01Fisher = overlap_upreg_genes_12_resultFisher_BP,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(overlap_upreg_genes_12_resultFisher_BP)))

# Molecular Function
overlap_upreg_genes_12_GO_MF <- GenTable(
  overlap_upreg_genes_12_GOdata_MF,
  weight01Fisher = overlap_upreg_genes_12_resultFisher_MF,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(overlap_upreg_genes_12_resultFisher_MF)))

# Cellular Component
overlap_upreg_genes_12_GO_CC <- GenTable(
  overlap_upreg_genes_12_GOdata_CC,
  weight01Fisher = overlap_upreg_genes_12_resultFisher_CC,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(overlap_upreg_genes_12_resultFisher_CC)))


overlap_upreg_genes_12_GO_BP = overlap_upreg_genes_12_GO_BP %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(GO_process = 'BP')

overlap_upreg_genes_12_GO_MF = overlap_upreg_genes_12_GO_MF %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(GO_process = 'MF')

overlap_upreg_genes_12_GO_CC = overlap_upreg_genes_12_GO_CC %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(GO_process = 'CC')

bind_rows(overlap_upreg_genes_12_GO_BP, 
          overlap_upreg_genes_12_GO_MF, 
          overlap_upreg_genes_12_GO_CC) %>% 
  write_csv('overlap_upreg_genes_12_TopGO.csv')


overlap_upreg_genes_12_BP_GO_genes = genesInTerm(
  overlap_upreg_genes_12_GOdata_BP,
  overlap_upreg_genes_12_GO_BP$GO.ID
)

overlap_upreg_genes_12_BP_GO_genes_sig <- lapply(
  overlap_upreg_genes_12_BP_GO_genes,
  function(genes) dplyr::intersect(genes, overlap_upreg_genes_12_genes$Gene))


overlap_upreg_genes_12_MF_GO_genes = genesInTerm(
  overlap_upreg_genes_12_GOdata_MF,
  overlap_upreg_genes_12_GO_MF$GO.ID
)

overlap_upreg_genes_12_MF_GO_genes_sig <- lapply(
  overlap_upreg_genes_12_MF_GO_genes,
  function(genes) dplyr::intersect(genes, overlap_upreg_genes_12_genes$Gene))


overlap_upreg_genes_12_CC_GO_genes = genesInTerm(
  overlap_upreg_genes_12_GOdata_CC,
  overlap_upreg_genes_12_GO_CC$GO.ID
)

overlap_upreg_genes_12_CC_GO_genes_sig <- lapply(
  overlap_upreg_genes_12_CC_GO_genes,
  function(genes) dplyr::intersect(genes, overlap_upreg_genes_12_genes$Gene))


# DEG AS overlap upreg 18 -------------------------------------------------

overlap_upreg_genes_18 = read_tsv("DEG_AS_overlap_Upreg_18.txt", 
                                  col_names = 'Gene') %>% 
  unique()

overlap_upreg_genes_18_genelist = overlap_upreg_genes_18$Gene

geneID2GO = readMappings(file = "Stickleback_Gene_GO_Map.txt") 
all_genes_universe = names(geneID2GO)

all_genelist = rep(0, length(all_genes_universe))
names(all_genelist) = all_genes_universe
all_genelist[names(all_genelist) %in% overlap_upreg_genes_18_genelist] <- 1
overlap_upreg_genes_18_genelist <- as.factor(all_genelist)

overlap_upreg_genes_18_GOdata_BP <- new("topGOdata",
                                        ontology = 'BP',              # Choose "BP", "MF", or "CC"
                                        allGenes = overlap_upreg_genes_18_genelist,          # Named vector of genes
                                        geneSelectionFun = topDiffGenes,
                                        nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                        annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                        gene2GO = geneID2GO)

overlap_upreg_genes_18_GOdata_MF <- new("topGOdata",
                                        ontology = 'MF',              # Choose "BP", "MF", or "CC"
                                        allGenes = overlap_upreg_genes_18_genelist,          # Named vector of genes
                                        geneSelectionFun = topDiffGenes,
                                        nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                        annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                        gene2GO = geneID2GO)

overlap_upreg_genes_18_GOdata_CC <- new("topGOdata",
                                        ontology = 'CC',              # Choose "BP", "MF", or "CC"
                                        allGenes = overlap_upreg_genes_18_genelist,          # Named vector of genes
                                        geneSelectionFun = topDiffGenes,
                                        nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                        annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                        gene2GO = geneID2GO)

overlap_upreg_genes_18_resultFisher_BP <- runTest(
  overlap_upreg_genes_18_GOdata_BP,
  algorithm = "weight01",
  statistic = "fisher")

overlap_upreg_genes_18_resultFisher_MF <- runTest(
  overlap_upreg_genes_18_GOdata_MF,
  algorithm = "weight01",
  statistic = "fisher")

overlap_upreg_genes_18_resultFisher_CC <- runTest(
  overlap_upreg_genes_18_GOdata_CC,
  algorithm = "weight01",
  statistic = "fisher")

overlap_upreg_genes_18_GO_BP <- GenTable(
  overlap_upreg_genes_18_GOdata_BP,
  weight01Fisher = overlap_upreg_genes_18_resultFisher_BP,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(overlap_upreg_genes_18_resultFisher_BP)))

# Molecular Function
overlap_upreg_genes_18_GO_MF <- GenTable(
  overlap_upreg_genes_18_GOdata_MF,
  weight01Fisher = overlap_upreg_genes_18_resultFisher_MF,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(overlap_upreg_genes_18_resultFisher_MF)))

# Cellular Component
overlap_upreg_genes_18_GO_CC <- GenTable(
  overlap_upreg_genes_18_GOdata_CC,
  weight01Fisher = overlap_upreg_genes_18_resultFisher_CC,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(overlap_upreg_genes_18_resultFisher_CC)))


overlap_upreg_genes_18_GO_BP = overlap_upreg_genes_18_GO_BP %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(GO_process = 'BP')

overlap_upreg_genes_18_GO_MF = overlap_upreg_genes_18_GO_MF %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(GO_process = 'MF')

overlap_upreg_genes_18_GO_CC = overlap_upreg_genes_18_GO_CC %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(GO_process = 'CC')

bind_rows(overlap_upreg_genes_18_GO_BP, 
          overlap_upreg_genes_18_GO_MF, 
          overlap_upreg_genes_18_GO_CC) %>% 
  write_csv('overlap_upreg_genes_18_TopGO.csv')


overlap_upreg_genes_18_BP_GO_genes = genesInTerm(
  overlap_upreg_genes_18_GOdata_BP,
  overlap_upreg_genes_18_GO_BP$GO.ID
)

overlap_upreg_genes_18_BP_GO_genes_sig <- lapply(
  overlap_upreg_genes_18_BP_GO_genes,
  function(genes) dplyr::intersect(genes, overlap_upreg_genes_18_genes$Gene))


overlap_upreg_genes_18_MF_GO_genes = genesInTerm(
  overlap_upreg_genes_18_GOdata_MF,
  overlap_upreg_genes_18_GO_MF$GO.ID
)

overlap_upreg_genes_18_MF_GO_genes_sig <- lapply(
  overlap_upreg_genes_18_MF_GO_genes,
  function(genes) dplyr::intersect(genes, overlap_upreg_genes_18_genes$Gene))


overlap_upreg_genes_18_CC_GO_genes = genesInTerm(
  overlap_upreg_genes_18_GOdata_CC,
  overlap_upreg_genes_18_GO_CC$GO.ID
)

overlap_upreg_genes_18_CC_GO_genes_sig <- lapply(
  overlap_upreg_genes_18_CC_GO_genes,
  function(genes) dplyr::intersect(genes, overlap_upreg_genes_18_genes$Gene))





# AS trans 12 -------------------------------------------------------------

as_brain_trans_genes_12 = read_tsv("AS_Brain_Pure_Hyb_Trans_12.txt", 
                                 col_names = 'Gene') %>% 
  unique()

as_brain_trans_genes_12_genelist = as_brain_trans_genes_12$Gene

geneID2GO = readMappings(file = "Stickleback_Gene_GO_Map.txt") 
all_genes_universe = names(geneID2GO)

all_genelist = rep(0, length(all_genes_universe))
names(all_genelist) = all_genes_universe
all_genelist[names(all_genelist) %in% as_brain_trans_genes_12_genelist] <- 1
as_brain_trans_genes_12_genelist <- as.factor(all_genelist)

as_brain_trans_genes_12_GOdata_BP <- new("topGOdata",
                                        ontology = 'BP',              # Choose "BP", "MF", or "CC"
                                        allGenes = as_brain_trans_genes_12_genelist,          # Named vector of genes
                                        geneSelectionFun = topDiffGenes,
                                        nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                        annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                        gene2GO = geneID2GO)

as_brain_trans_genes_12_GOdata_MF <- new("topGOdata",
                                        ontology = 'MF',              # Choose "BP", "MF", or "CC"
                                        allGenes = as_brain_trans_genes_12_genelist,          # Named vector of genes
                                        geneSelectionFun = topDiffGenes,
                                        nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                        annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                        gene2GO = geneID2GO)

as_brain_trans_genes_12_GOdata_CC <- new("topGOdata",
                                        ontology = 'CC',              # Choose "BP", "MF", or "CC"
                                        allGenes = as_brain_trans_genes_12_genelist,          # Named vector of genes
                                        geneSelectionFun = topDiffGenes,
                                        nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                        annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                        gene2GO = geneID2GO)

as_brain_trans_genes_12_resultFisher_BP <- runTest(
  as_brain_trans_genes_12_GOdata_BP,
  algorithm = "weight01",
  statistic = "fisher")

as_brain_trans_genes_12_resultFisher_MF <- runTest(
  as_brain_trans_genes_12_GOdata_MF,
  algorithm = "weight01",
  statistic = "fisher")

as_brain_trans_genes_12_resultFisher_CC <- runTest(
  as_brain_trans_genes_12_GOdata_CC,
  algorithm = "weight01",
  statistic = "fisher")

as_brain_trans_genes_12_GO_BP <- GenTable(
  as_brain_trans_genes_12_GOdata_BP,
  weight01Fisher = as_brain_trans_genes_12_resultFisher_BP,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(as_brain_trans_genes_12_resultFisher_BP)))

# Molecular Function
as_brain_trans_genes_12_GO_MF <- GenTable(
  as_brain_trans_genes_12_GOdata_MF,
  weight01Fisher = as_brain_trans_genes_12_resultFisher_MF,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(as_brain_trans_genes_12_resultFisher_MF)))

# Cellular Component
as_brain_trans_genes_12_GO_CC <- GenTable(
  as_brain_trans_genes_12_GOdata_CC,
  weight01Fisher = as_brain_trans_genes_12_resultFisher_CC,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(as_brain_trans_genes_12_resultFisher_CC)))


as_brain_trans_genes_12_GO_BP = as_brain_trans_genes_12_GO_BP %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(GO_process = 'BP')

as_brain_trans_genes_12_GO_MF = as_brain_trans_genes_12_GO_MF %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(GO_process = 'MF')

as_brain_trans_genes_12_GO_CC = as_brain_trans_genes_12_GO_CC %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(GO_process = 'CC')

bind_rows(as_brain_trans_genes_12_GO_BP, 
          as_brain_trans_genes_12_GO_MF, 
          as_brain_trans_genes_12_GO_CC) %>% 
  write_csv('as_brain_trans_genes_12_TopGO.csv')


as_brain_trans_genes_12_BP_GO_genes = genesInTerm(
  as_brain_trans_genes_12_GOdata_BP,
  as_brain_trans_genes_12_GO_BP$GO.ID
)

as_brain_trans_genes_12_BP_GO_genes_sig <- lapply(
  as_brain_trans_genes_12_BP_GO_genes,
  function(genes) dplyr::intersect(genes, as_brain_trans_genes_12$Gene))


as_brain_trans_genes_12_MF_GO_genes = genesInTerm(
  as_brain_trans_genes_12_GOdata_MF,
  as_brain_trans_genes_12_GO_MF$GO.ID
)

as_brain_trans_genes_12_MF_GO_genes_sig <- lapply(
  as_brain_trans_genes_12_MF_GO_genes,
  function(genes) dplyr::intersect(genes, as_brain_trans_genes_12$Gene))


as_brain_trans_genes_12_CC_GO_genes = genesInTerm(
  as_brain_trans_genes_12_GOdata_CC,
  as_brain_trans_genes_12_GO_CC$GO.ID
)

as_brain_trans_genes_12_CC_GO_genes_sig <- lapply(
  as_brain_trans_genes_12_CC_GO_genes,
  function(genes) dplyr::intersect(genes, as_brain_trans_genes_12$Gene))


# AS trans 18  -------------------------------------------------------------

as_brain_trans_genes_18 = read_tsv("AS_Brain_Pure_Hyb_Trans_18.txt", 
                                   col_names = 'Gene') %>% 
  unique()

as_brain_trans_genes_18_genelist = as_brain_trans_genes_18$Gene

geneID2GO = readMappings(file = "Stickleback_Gene_GO_Map.txt") 
all_genes_universe = names(geneID2GO)

all_genelist = rep(0, length(all_genes_universe))
names(all_genelist) = all_genes_universe
all_genelist[names(all_genelist) %in% as_brain_trans_genes_18_genelist] <- 1
as_brain_trans_genes_18_genelist <- as.factor(all_genelist)

as_brain_trans_genes_18_GOdata_BP <- new("topGOdata",
                                         ontology = 'BP',              # Choose "BP", "MF", or "CC"
                                         allGenes = as_brain_trans_genes_18_genelist,          # Named vector of genes
                                         geneSelectionFun = topDiffGenes,
                                         nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                         annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                         gene2GO = geneID2GO)

as_brain_trans_genes_18_GOdata_MF <- new("topGOdata",
                                         ontology = 'MF',              # Choose "BP", "MF", or "CC"
                                         allGenes = as_brain_trans_genes_18_genelist,          # Named vector of genes
                                         geneSelectionFun = topDiffGenes,
                                         nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                         annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                         gene2GO = geneID2GO)

as_brain_trans_genes_18_GOdata_CC <- new("topGOdata",
                                         ontology = 'CC',              # Choose "BP", "MF", or "CC"
                                         allGenes = as_brain_trans_genes_18_genelist,          # Named vector of genes
                                         geneSelectionFun = topDiffGenes,
                                         nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                         annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                         gene2GO = geneID2GO)

as_brain_trans_genes_18_resultFisher_BP <- runTest(
  as_brain_trans_genes_18_GOdata_BP,
  algorithm = "weight01",
  statistic = "fisher")

as_brain_trans_genes_18_resultFisher_MF <- runTest(
  as_brain_trans_genes_18_GOdata_MF,
  algorithm = "weight01",
  statistic = "fisher")

as_brain_trans_genes_18_resultFisher_CC <- runTest(
  as_brain_trans_genes_18_GOdata_CC,
  algorithm = "weight01",
  statistic = "fisher")

as_brain_trans_genes_18_GO_BP <- GenTable(
  as_brain_trans_genes_18_GOdata_BP,
  weight01Fisher = as_brain_trans_genes_18_resultFisher_BP,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(as_brain_trans_genes_18_resultFisher_BP)))

# Molecular Function
as_brain_trans_genes_18_GO_MF <- GenTable(
  as_brain_trans_genes_18_GOdata_MF,
  weight01Fisher = as_brain_trans_genes_18_resultFisher_MF,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(as_brain_trans_genes_18_resultFisher_MF)))

# Cellular Component
as_brain_trans_genes_18_GO_CC <- GenTable(
  as_brain_trans_genes_18_GOdata_CC,
  weight01Fisher = as_brain_trans_genes_18_resultFisher_CC,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(as_brain_trans_genes_18_resultFisher_CC)))


as_brain_trans_genes_18_GO_BP = as_brain_trans_genes_18_GO_BP %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(GO_process = 'BP')

as_brain_trans_genes_18_GO_MF = as_brain_trans_genes_18_GO_MF %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(GO_process = 'MF')

as_brain_trans_genes_18_GO_CC = as_brain_trans_genes_18_GO_CC %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(GO_process = 'CC')

bind_rows(as_brain_trans_genes_18_GO_BP, 
          as_brain_trans_genes_18_GO_MF, 
          as_brain_trans_genes_18_GO_CC) %>% 
  write_csv('as_brain_trans_genes_18_TopGO.csv')


as_brain_trans_genes_18_BP_GO_genes = genesInTerm(
  as_brain_trans_genes_18_GOdata_BP,
  as_brain_trans_genes_18_GO_BP$GO.ID
)

as_brain_trans_genes_18_BP_GO_genes_sig <- lapply(
  as_brain_trans_genes_18_BP_GO_genes,
  function(genes) dplyr::intersect(genes, as_brain_trans_genes_18$Gene))


as_brain_trans_genes_18_MF_GO_genes = genesInTerm(
  as_brain_trans_genes_18_GOdata_MF,
  as_brain_trans_genes_18_GO_MF$GO.ID
)

as_brain_trans_genes_18_MF_GO_genes_sig <- lapply(
  as_brain_trans_genes_18_MF_GO_genes,
  function(genes) dplyr::intersect(genes, as_brain_trans_genes_18$Gene))


as_brain_trans_genes_18_CC_GO_genes = genesInTerm(
  as_brain_trans_genes_18_GOdata_CC,
  as_brain_trans_genes_18_GO_CC$GO.ID
)

as_brain_trans_genes_18_CC_GO_genes_sig <- lapply(
  as_brain_trans_genes_18_CC_GO_genes,
  function(genes) dplyr::intersect(genes, as_brain_trans_genes_18$Gene))


# AS Transgressive 12 NMD -------------------------------------------------

as_Trans_IR_NMD_12 = read_tsv("AS_Transgressive_12_IR_NMD_Genes.txt", 
                                   col_names = 'Gene') %>% 
  unique()

as_Trans_IR_NMD_12_genelist = as_Trans_IR_NMD_12$Gene

geneID2GO = readMappings(file = "Stickleback_Gene_GO_Map.txt") 
all_genes_universe = names(geneID2GO)

all_genelist = rep(0, length(all_genes_universe))
names(all_genelist) = all_genes_universe
all_genelist[names(all_genelist) %in% as_Trans_IR_NMD_12_genelist] <- 1
as_Trans_IR_NMD_12_genelist <- as.factor(all_genelist)

as_Trans_IR_NMD_12_GOdata_BP <- new("topGOdata",
                                         ontology = 'BP',              # Choose "BP", "MF", or "CC"
                                         allGenes = as_Trans_IR_NMD_12_genelist,          # Named vector of genes
                                         geneSelectionFun = topDiffGenes,
                                         nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                         annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                         gene2GO = geneID2GO)

as_Trans_IR_NMD_12_GOdata_MF <- new("topGOdata",
                                         ontology = 'MF',              # Choose "BP", "MF", or "CC"
                                         allGenes = as_Trans_IR_NMD_12_genelist,          # Named vector of genes
                                         geneSelectionFun = topDiffGenes,
                                         nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                         annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                         gene2GO = geneID2GO)

as_Trans_IR_NMD_12_GOdata_CC <- new("topGOdata",
                                         ontology = 'CC',              # Choose "BP", "MF", or "CC"
                                         allGenes = as_Trans_IR_NMD_12_genelist,          # Named vector of genes
                                         geneSelectionFun = topDiffGenes,
                                         nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                         annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                         gene2GO = geneID2GO)

as_Trans_IR_NMD_12_resultFisher_BP <- runTest(
  as_Trans_IR_NMD_12_GOdata_BP,
  algorithm = "weight01",
  statistic = "fisher")

as_Trans_IR_NMD_12_resultFisher_MF <- runTest(
  as_Trans_IR_NMD_12_GOdata_MF,
  algorithm = "weight01",
  statistic = "fisher")

as_Trans_IR_NMD_12_resultFisher_CC <- runTest(
  as_Trans_IR_NMD_12_GOdata_CC,
  algorithm = "weight01",
  statistic = "fisher")

as_Trans_IR_NMD_12_GO_BP <- GenTable(
  as_Trans_IR_NMD_12_GOdata_BP,
  weight01Fisher = as_Trans_IR_NMD_12_resultFisher_BP,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(as_Trans_IR_NMD_12_resultFisher_BP)))

# Molecular Function
as_Trans_IR_NMD_12_GO_MF <- GenTable(
  as_Trans_IR_NMD_12_GOdata_MF,
  weight01Fisher = as_Trans_IR_NMD_12_resultFisher_MF,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(as_Trans_IR_NMD_12_resultFisher_MF)))

# Cellular Component
as_Trans_IR_NMD_12_GO_CC <- GenTable(
  as_Trans_IR_NMD_12_GOdata_CC,
  weight01Fisher = as_Trans_IR_NMD_12_resultFisher_CC,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(as_Trans_IR_NMD_12_resultFisher_CC)))


as_Trans_IR_NMD_12_GO_BP = as_Trans_IR_NMD_12_GO_BP %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(GO_process = 'BP')

as_Trans_IR_NMD_12_GO_MF = as_Trans_IR_NMD_12_GO_MF %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(GO_process = 'MF')

as_Trans_IR_NMD_12_GO_CC = as_Trans_IR_NMD_12_GO_CC %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(GO_process = 'CC')

bind_rows(as_Trans_IR_NMD_12_GO_BP, 
          as_Trans_IR_NMD_12_GO_MF, 
          as_Trans_IR_NMD_12_GO_CC) %>% 
  write_csv('as_Trans_IR_NMD_12_TopGO.csv')


as_Trans_IR_NMD_12_BP_GO_genes = genesInTerm(
  as_Trans_IR_NMD_12_GOdata_BP,
  as_Trans_IR_NMD_12_GO_BP$GO.ID
)

as_Trans_IR_NMD_12_BP_GO_genes_sig <- lapply(
  as_Trans_IR_NMD_12_BP_GO_genes,
  function(genes) dplyr::intersect(genes, as_Trans_IR_NMD_12$Gene))


as_Trans_IR_NMD_12_MF_GO_genes = genesInTerm(
  as_Trans_IR_NMD_12_GOdata_MF,
  as_Trans_IR_NMD_12_GO_MF$GO.ID
)

as_Trans_IR_NMD_12_MF_GO_genes_sig <- lapply(
  as_Trans_IR_NMD_12_MF_GO_genes,
  function(genes) dplyr::intersect(genes, as_Trans_IR_NMD_12$Gene))


as_Trans_IR_NMD_12_CC_GO_genes = genesInTerm(
  as_Trans_IR_NMD_12_GOdata_CC,
  as_Trans_IR_NMD_12_GO_CC$GO.ID
)

as_Trans_IR_NMD_12_CC_GO_genes_sig <- lapply(
  as_Trans_IR_NMD_12_CC_GO_genes,
  function(genes) dplyr::intersect(genes, as_Trans_IR_NMD_12$Gene))



# AS Trans 12 non-NMD -----------------------------------------------------

as_Trans_IR_nonNMD_12 = read_tsv("AS_Transgressive_12_IR_Novel_Protein_Genes.txt") %>% 
  unique()

as_Trans_IR_nonNMD_12_genelist = as_Trans_IR_nonNMD_12$Gene

geneID2GO = readMappings(file = "Stickleback_Gene_GO_Map.txt") 
all_genes_universe = names(geneID2GO)

all_genelist = rep(0, length(all_genes_universe))
names(all_genelist) = all_genes_universe
all_genelist[names(all_genelist) %in% as_Trans_IR_nonNMD_12_genelist] <- 1
as_Trans_IR_nonNMD_12_genelist <- as.factor(all_genelist)

as_Trans_IR_nonNMD_12_GOdata_BP <- new("topGOdata",
                                    ontology = 'BP',              # Choose "BP", "MF", or "CC"
                                    allGenes = as_Trans_IR_nonNMD_12_genelist,          # Named vector of genes
                                    geneSelectionFun = topDiffGenes,
                                    nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                    annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                    gene2GO = geneID2GO)

as_Trans_IR_nonNMD_12_GOdata_MF <- new("topGOdata",
                                    ontology = 'MF',              # Choose "BP", "MF", or "CC"
                                    allGenes = as_Trans_IR_nonNMD_12_genelist,          # Named vector of genes
                                    geneSelectionFun = topDiffGenes,
                                    nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                    annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                    gene2GO = geneID2GO)

as_Trans_IR_nonNMD_12_GOdata_CC <- new("topGOdata",
                                    ontology = 'CC',              # Choose "BP", "MF", or "CC"
                                    allGenes = as_Trans_IR_nonNMD_12_genelist,          # Named vector of genes
                                    geneSelectionFun = topDiffGenes,
                                    nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                    annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                    gene2GO = geneID2GO)

as_Trans_IR_nonNMD_12_resultFisher_BP <- runTest(
  as_Trans_IR_nonNMD_12_GOdata_BP,
  algorithm = "weight01",
  statistic = "fisher")

as_Trans_IR_nonNMD_12_resultFisher_MF <- runTest(
  as_Trans_IR_nonNMD_12_GOdata_MF,
  algorithm = "weight01",
  statistic = "fisher")

as_Trans_IR_nonNMD_12_resultFisher_CC <- runTest(
  as_Trans_IR_nonNMD_12_GOdata_CC,
  algorithm = "weight01",
  statistic = "fisher")

as_Trans_IR_nonNMD_12_GO_BP <- GenTable(
  as_Trans_IR_nonNMD_12_GOdata_BP,
  weight01Fisher = as_Trans_IR_nonNMD_12_resultFisher_BP,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(as_Trans_IR_nonNMD_12_resultFisher_BP)))

# Molecular Function
as_Trans_IR_nonNMD_12_GO_MF <- GenTable(
  as_Trans_IR_nonNMD_12_GOdata_MF,
  weight01Fisher = as_Trans_IR_nonNMD_12_resultFisher_MF,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(as_Trans_IR_nonNMD_12_resultFisher_MF)))

# Cellular Component
as_Trans_IR_nonNMD_12_GO_CC <- GenTable(
  as_Trans_IR_nonNMD_12_GOdata_CC,
  weight01Fisher = as_Trans_IR_nonNMD_12_resultFisher_CC,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(as_Trans_IR_nonNMD_12_resultFisher_CC)))


as_Trans_IR_nonNMD_12_GO_BP = as_Trans_IR_nonNMD_12_GO_BP %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(GO_process = 'BP')

as_Trans_IR_nonNMD_12_GO_MF = as_Trans_IR_nonNMD_12_GO_MF %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(GO_process = 'MF')

as_Trans_IR_nonNMD_12_GO_CC = as_Trans_IR_nonNMD_12_GO_CC %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(GO_process = 'CC')

bind_rows(as_Trans_IR_nonNMD_12_GO_BP, 
          as_Trans_IR_nonNMD_12_GO_MF, 
          as_Trans_IR_nonNMD_12_GO_CC) %>% 
  write_csv('as_Trans_IR_nonNMD_12_TopGO.csv')


as_Trans_IR_nonNMD_12_BP_GO_genes = genesInTerm(
  as_Trans_IR_nonNMD_12_GOdata_BP,
  as_Trans_IR_nonNMD_12_GO_BP$GO.ID
)

as_Trans_IR_nonNMD_12_BP_GO_genes_sig <- lapply(
  as_Trans_IR_nonNMD_12_BP_GO_genes,
  function(genes) dplyr::intersect(genes, as_Trans_IR_nonNMD_12$Gene))


as_Trans_IR_nonNMD_12_MF_GO_genes = genesInTerm(
  as_Trans_IR_nonNMD_12_GOdata_MF,
  as_Trans_IR_nonNMD_12_GO_MF$GO.ID
)

as_Trans_IR_nonNMD_12_MF_GO_genes_sig <- lapply(
  as_Trans_IR_nonNMD_12_MF_GO_genes,
  function(genes) dplyr::intersect(genes, as_Trans_IR_nonNMD_12$Gene))


as_Trans_IR_nonNMD_12_CC_GO_genes = genesInTerm(
  as_Trans_IR_nonNMD_12_GOdata_CC,
  as_Trans_IR_nonNMD_12_GO_CC$GO.ID
)

as_Trans_IR_nonNMD_12_CC_GO_genes_sig <- lapply(
  as_Trans_IR_nonNMD_12_CC_GO_genes,
  function(genes) dplyr::intersect(genes, as_Trans_IR_nonNMD_12$Gene))



# AS Trans 18 NMD ---------------------------------------------------------



as_Trans_IR_NMD_18 = read_tsv("AS_Transgressive_18_IR_NMD_Genes.txt", 
                              col_names = 'Gene') %>% 
  unique()

as_Trans_IR_NMD_18_genelist = as_Trans_IR_NMD_18$Gene

geneID2GO = readMappings(file = "Stickleback_Gene_GO_Map.txt") 
all_genes_universe = names(geneID2GO)

all_genelist = rep(0, length(all_genes_universe))
names(all_genelist) = all_genes_universe
all_genelist[names(all_genelist) %in% as_Trans_IR_NMD_18_genelist] <- 1
as_Trans_IR_NMD_18_genelist <- as.factor(all_genelist)

as_Trans_IR_NMD_18_GOdata_BP <- new("topGOdata",
                                    ontology = 'BP',              # Choose "BP", "MF", or "CC"
                                    allGenes = as_Trans_IR_NMD_18_genelist,          # Named vector of genes
                                    geneSelectionFun = topDiffGenes,
                                    nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                    annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                    gene2GO = geneID2GO)

as_Trans_IR_NMD_18_GOdata_MF <- new("topGOdata",
                                    ontology = 'MF',              # Choose "BP", "MF", or "CC"
                                    allGenes = as_Trans_IR_NMD_18_genelist,          # Named vector of genes
                                    geneSelectionFun = topDiffGenes,
                                    nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                    annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                    gene2GO = geneID2GO)

as_Trans_IR_NMD_18_GOdata_CC <- new("topGOdata",
                                    ontology = 'CC',              # Choose "BP", "MF", or "CC"
                                    allGenes = as_Trans_IR_NMD_18_genelist,          # Named vector of genes
                                    geneSelectionFun = topDiffGenes,
                                    nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                    annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                    gene2GO = geneID2GO)

as_Trans_IR_NMD_18_resultFisher_BP <- runTest(
  as_Trans_IR_NMD_18_GOdata_BP,
  algorithm = "weight01",
  statistic = "fisher")

as_Trans_IR_NMD_18_resultFisher_MF <- runTest(
  as_Trans_IR_NMD_18_GOdata_MF,
  algorithm = "weight01",
  statistic = "fisher")

as_Trans_IR_NMD_18_resultFisher_CC <- runTest(
  as_Trans_IR_NMD_18_GOdata_CC,
  algorithm = "weight01",
  statistic = "fisher")

as_Trans_IR_NMD_18_GO_BP <- GenTable(
  as_Trans_IR_NMD_18_GOdata_BP,
  weight01Fisher = as_Trans_IR_NMD_18_resultFisher_BP,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(as_Trans_IR_NMD_18_resultFisher_BP)))

# Molecular Function
as_Trans_IR_NMD_18_GO_MF <- GenTable(
  as_Trans_IR_NMD_18_GOdata_MF,
  weight01Fisher = as_Trans_IR_NMD_18_resultFisher_MF,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(as_Trans_IR_NMD_18_resultFisher_MF)))

# Cellular Component
as_Trans_IR_NMD_18_GO_CC <- GenTable(
  as_Trans_IR_NMD_18_GOdata_CC,
  weight01Fisher = as_Trans_IR_NMD_18_resultFisher_CC,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(as_Trans_IR_NMD_18_resultFisher_CC)))


as_Trans_IR_NMD_18_GO_BP = as_Trans_IR_NMD_18_GO_BP %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(GO_process = 'BP')

as_Trans_IR_NMD_18_GO_MF = as_Trans_IR_NMD_18_GO_MF %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(GO_process = 'MF')

as_Trans_IR_NMD_18_GO_CC = as_Trans_IR_NMD_18_GO_CC %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(GO_process = 'CC')

# bind_rows(as_Trans_IR_NMD_18_GO_BP, 
#           as_Trans_IR_NMD_18_GO_MF, 
#           as_Trans_IR_NMD_18_GO_CC) %>% 
#   write_csv('as_Trans_IR_NMD_18_TopGO.csv')


as_Trans_IR_NMD_18_BP_GO_genes = genesInTerm(
  as_Trans_IR_NMD_18_GOdata_BP,
  as_Trans_IR_NMD_18_GO_BP$GO.ID
)

as_Trans_IR_NMD_18_BP_GO_genes_sig <- lapply(
  as_Trans_IR_NMD_18_BP_GO_genes,
  function(genes) dplyr::intersect(genes, as_Trans_IR_NMD_18$Gene))


as_Trans_IR_NMD_18_MF_GO_genes = genesInTerm(
  as_Trans_IR_NMD_18_GOdata_MF,
  as_Trans_IR_NMD_18_GO_MF$GO.ID
)

as_Trans_IR_NMD_18_MF_GO_genes_sig <- lapply(
  as_Trans_IR_NMD_18_MF_GO_genes,
  function(genes) dplyr::intersect(genes, as_Trans_IR_NMD_18$Gene))


as_Trans_IR_NMD_18_CC_GO_genes = genesInTerm(
  as_Trans_IR_NMD_18_GOdata_CC,
  as_Trans_IR_NMD_18_GO_CC$GO.ID
)

as_Trans_IR_NMD_18_CC_GO_genes_sig <- lapply(
  as_Trans_IR_NMD_18_CC_GO_genes,
  function(genes) dplyr::intersect(genes, as_Trans_IR_NMD_18$Gene))



# AS Trans 18 non NMD -----------------------------------------------------


as_Trans_IR_nonNMD_18 = read_tsv("AS_Transgressive_18_IR_Novel_Protein_Genes.txt", 
                              col_names = 'Gene') %>% 
  unique()

as_Trans_IR_nonNMD_18_genelist = as_Trans_IR_nonNMD_18$Gene

geneID2GO = readMappings(file = "Stickleback_Gene_GO_Map.txt") 
all_genes_universe = names(geneID2GO)

all_genelist = rep(0, length(all_genes_universe))
names(all_genelist) = all_genes_universe
all_genelist[names(all_genelist) %in% as_Trans_IR_nonNMD_18_genelist] <- 1
as_Trans_IR_nonNMD_18_genelist <- as.factor(all_genelist)

as_Trans_IR_nonNMD_18_GOdata_BP <- new("topGOdata",
                                    ontology = 'BP',              # Choose "BP", "MF", or "CC"
                                    allGenes = as_Trans_IR_nonNMD_18_genelist,          # Named vector of genes
                                    geneSelectionFun = topDiffGenes,
                                    nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                    annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                    gene2GO = geneID2GO)

as_Trans_IR_nonNMD_18_GOdata_MF <- new("topGOdata",
                                    ontology = 'MF',              # Choose "BP", "MF", or "CC"
                                    allGenes = as_Trans_IR_nonNMD_18_genelist,          # Named vector of genes
                                    geneSelectionFun = topDiffGenes,
                                    nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                    annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                    gene2GO = geneID2GO)

as_Trans_IR_nonNMD_18_GOdata_CC <- new("topGOdata",
                                    ontology = 'CC',              # Choose "BP", "MF", or "CC"
                                    allGenes = as_Trans_IR_nonNMD_18_genelist,          # Named vector of genes
                                    geneSelectionFun = topDiffGenes,
                                    nodeSize = 5,                # Minimum number of annotated genes per GO term (e.g., >= 10)
                                    annot = annFUN.gene2GO,       # Use custom gene-to-GO mapping
                                    gene2GO = geneID2GO)

as_Trans_IR_nonNMD_18_resultFisher_BP <- runTest(
  as_Trans_IR_nonNMD_18_GOdata_BP,
  algorithm = "weight01",
  statistic = "fisher")

as_Trans_IR_nonNMD_18_resultFisher_MF <- runTest(
  as_Trans_IR_nonNMD_18_GOdata_MF,
  algorithm = "weight01",
  statistic = "fisher")

as_Trans_IR_nonNMD_18_resultFisher_CC <- runTest(
  as_Trans_IR_nonNMD_18_GOdata_CC,
  algorithm = "weight01",
  statistic = "fisher")

as_Trans_IR_nonNMD_18_GO_BP <- GenTable(
  as_Trans_IR_nonNMD_18_GOdata_BP,
  weight01Fisher = as_Trans_IR_nonNMD_18_resultFisher_BP,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(as_Trans_IR_nonNMD_18_resultFisher_BP)))

# Molecular Function
as_Trans_IR_nonNMD_18_GO_MF <- GenTable(
  as_Trans_IR_nonNMD_18_GOdata_MF,
  weight01Fisher = as_Trans_IR_nonNMD_18_resultFisher_MF,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(as_Trans_IR_nonNMD_18_resultFisher_MF)))

# Cellular Component
as_Trans_IR_nonNMD_18_GO_CC <- GenTable(
  as_Trans_IR_nonNMD_18_GOdata_CC,
  weight01Fisher = as_Trans_IR_nonNMD_18_resultFisher_CC,
  orderBy = "weight01Fisher",
  ranksOf = "weight01Fisher",
  topNodes = length(score(as_Trans_IR_nonNMD_18_resultFisher_CC)))


as_Trans_IR_nonNMD_18_GO_BP = as_Trans_IR_nonNMD_18_GO_BP %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(GO_process = 'BP')

as_Trans_IR_nonNMD_18_GO_MF = as_Trans_IR_nonNMD_18_GO_MF %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(GO_process = 'MF')

as_Trans_IR_nonNMD_18_GO_CC = as_Trans_IR_nonNMD_18_GO_CC %>% 
  as_tibble() %>% 
  # mutate( pvalue = as.numeric(sub("^<\\s*", "", classicFisher)),
  #         FDR = p.adjust(pvalue, method = "BH")) %>% 
  filter(weight01Fisher <= 0.05) %>% 
  mutate(GO_process = 'CC')

bind_rows(as_Trans_IR_nonNMD_18_GO_BP, 
          as_Trans_IR_nonNMD_18_GO_MF, 
          as_Trans_IR_nonNMD_18_GO_CC) %>% 
  write_csv('as_Trans_IR_nonNMD_18_TopGO.csv')


as_Trans_IR_nonNMD_18_BP_GO_genes = genesInTerm(
  as_Trans_IR_nonNMD_18_GOdata_BP,
  as_Trans_IR_nonNMD_18_GO_BP$GO.ID
)

as_Trans_IR_nonNMD_18_BP_GO_genes_sig <- lapply(
  as_Trans_IR_nonNMD_18_BP_GO_genes,
  function(genes) dplyr::intersect(genes, as_Trans_IR_nonNMD_12$Gene))


as_Trans_IR_nonNMD_18_MF_GO_genes = genesInTerm(
  as_Trans_IR_nonNMD_18_GOdata_MF,
  as_Trans_IR_nonNMD_18_GO_MF$GO.ID
)

as_Trans_IR_nonNMD_18_MF_GO_genes_sig <- lapply(
  as_Trans_IR_nonNMD_18_MF_GO_genes,
  function(genes) dplyr::intersect(genes, as_Trans_IR_nonNMD_12$Gene))


as_Trans_IR_nonNMD_18_CC_GO_genes = genesInTerm(
  as_Trans_IR_nonNMD_18_GOdata_CC,
  as_Trans_IR_nonNMD_18_GO_CC$GO.ID
)

as_Trans_IR_nonNMD_18_CC_GO_genes_sig <- lapply(
  as_Trans_IR_nonNMD_18_CC_GO_genes,
  function(genes) dplyr::intersect(genes, as_Trans_IR_nonNMD_12$Gene))

