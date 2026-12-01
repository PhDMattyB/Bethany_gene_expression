library(tidyverse)
library(data.table)
library(qvalue)

setwd('~/Parsons_Postdoc/SKR_Hybrid_Gene_expression/')

## extract all of the stickle genome annotation data
gene_annotation = read_tsv('~/Parsons_Postdoc/Stickleback_Genomic/Stickleback_Annotation_features/stickleback_v5_ensembl_genes.gff3.gz', 
                           col_names = F, 
                           skip = 1) %>% 
  # filter(X3 %in% c('gene', 
  #                  'exon', 
  #                  'CDS')) %>% 
  group_by(X1) %>% 
  arrange(X4, 
          X5) %>% 
  ## arrange each gene by its start and end points on each chromosome
  mutate(mid = X4 + (X5-X4)/2) %>% 
  dplyr::select(X1, 
                X3:X5, 
                X9:mid) %>% 
  dplyr::rename(chromosome = X1, 
         feature = X3, 
         start = X4, 
         end = X5, 
         gene_id = X9, 
         position = mid) %>% 
  na.omit()


gene_metadata = gene_annotation %>% 
  # filter(feature == 'gene') %>% 
  dplyr::select(position,
                start, 
                end,
         chromosome,
         feature)

ensemlbe_annotation_data = gene_annotation %>% 
  # filter(feature == 'gene') %>% 
  pull(gene_id) %>% 
  as_tibble() %>% 
  separate(value, 
           into = c('ensemble_id', 
                    'gene_name',
                    'relationship'), 
           sep = ';')

ensemble_annotation_genes = ensemlbe_annotation_data %>% 
  separate(ensemble_id, 
           into = c('trash', 
                    'ensemble_id'), 
           sep = '=') %>%
  separate(gene_name, 
           into = c('trash', 
                    'gene_name'), 
           sep = '=') %>% 
  dplyr::select(-trash) %>% 
  separate(ensemble_id, 
           into = c('ensemble_name', 
                    'trash'), 
           sep = '.CDS') %>% 
  dplyr::select(-trash) 

annotation_data = bind_cols(gene_metadata, 
                            ensemble_annotation_genes)


# Eco div 12 anno ---------------------------------------------------------
read_csv('Brain_eco_div_12.csv')%>% 
  filter(adj.P.Val <= 0.05) %>% 
  dplyr::rename(ensemble_name  = GeneID) %>% 
  inner_join(., 
           annotation_data, 
           by = 'ensemble_name') %>% 
  dplyr::select(gene_name, 
                logFC) %>% 
  write_tsv('Brain_eco_div_12_genes.txt')



# Eco div 18 anno ---------------------------------------------------------



read_csv('Brain_eco_div_18.csv')%>% 
  filter(adj.P.Val <= 0.05) %>% 
  dplyr::rename(ensemble_name  = GeneID) %>% 
  inner_join(., 
             annotation_data, 
             by = 'ensemble_name') %>% 
  dplyr::select(gene_name, 
                logFC) %>% 
  write_tsv('Brain_eco_div_18_genes.txt')



# Div amb hyb 12 ----------------------------------------------------------
read_csv('Brain_amb_hyb_12_div.csv')%>% 
  filter(adj.P.Val <= 0.05) %>% 
  dplyr::rename(ensemble_name  = GeneID) %>% 
  inner_join(., 
             annotation_data, 
             by = 'ensemble_name') %>% 
  dplyr::select(gene_name, 
                logFC) %>% 
  write_tsv('Brain_amb_hyb_12_div_genes.txt')

# Div amb hyb 18 ----------------------------------------------------------
read_csv('Brain_amb_hyb_18_div.csv')%>% 
  filter(adj.P.Val <= 0.05) %>% 
  dplyr::rename(ensemble_name  = GeneID) %>% 
  inner_join(., 
             annotation_data, 
             by = 'ensemble_name') %>% 
  dplyr::select(gene_name, 
                logFC) %>% 
  write_tsv('Brain_amb_hyb_18_div_genes.txt')


# Div geo hyb 12 ----------------------------------------------------------

read_csv('Brain_geo_hyb_12_div.csv')%>% 
  filter(adj.P.Val <= 0.05) %>% 
  dplyr::rename(ensemble_name  = GeneID) %>% 
  inner_join(., 
             annotation_data, 
             by = 'ensemble_name') %>% 
  dplyr::select(gene_name, 
                logFC) %>% 
  write_tsv('Brain_geo_hyb_12_div_genes.txt')


# Div geo hyb 18 ----------------------------------------------------------

read_csv('Brain_geo_hyb_18_div.csv')%>% 
  filter(adj.P.Val <= 0.05) %>% 
  dplyr::rename(ensemble_name  = GeneID) %>% 
  inner_join(., 
             annotation_data, 
             by = 'ensemble_name') %>% 
  dplyr::select(gene_name, 
                logFC) %>% 
  write_tsv('Brain_geo_hyb_18_div_genes.txt')



# trans 12 pure vs amb ----------------------------------------------------
trans_12_up = read_csv('Trans_12_UP_Pure_vs_hyb.csv')
trans_12_down = read_csv('Trans_12_DOWN_pure_vs_hyb.csv') %>% 
  dplyr::rename(direction = direciton)

trans_12 = bind_rows(trans_12_up, 
                     trans_12_down) %>% 
  dplyr::rename(ensemble_name  = GeneID) %>% 
  inner_join(., 
             annotation_data, 
             by = 'ensemble_name') %>% 
  dplyr::select(gene_name) %>% 
  write_tsv('Trans_12_Pure_vs_hyb_genelist.txt')


# trans 18 pure vs hyb  ----------------------------------------------------
trans_18_up = read_csv('Trans_UP_18_Pure_vs_hyb.csv')
trans_18_down = read_csv('Trans_DOWN_18_pure_vs_hyb.csv') 

trans_18 = bind_rows(trans_18_up, 
                     trans_18_down) %>% 
  dplyr::rename(ensemble_name  = GeneID) %>% 
  inner_join(., 
             annotation_data, 
             by = 'ensemble_name') %>% 
  dplyr::select(gene_name) %>% 
  write_tsv('Trans_18_Pure_vs_hyb_genelist.txt')


# trans up 12 pure vs hyb----------------------------------------------------
trans_12_up = read_csv('Trans_12_UP_Pure_vs_hyb.csv')%>% 
  dplyr::rename(ensemble_name  = GeneID) %>% 
  inner_join(., 
             annotation_data, 
             by = 'ensemble_name') %>% 
  dplyr::select(gene_name) %>% 
  write_tsv('Trans_12_UP_Pure_vs_hyb_genelist.txt')
# trans down 12 pure vs hyb ----------------------------------------------------
trans_12_down = read_csv('Trans_12_DOWN_Pure_vs_hyb.csv')%>% 
  dplyr::rename(ensemble_name  = GeneID) %>% 
  inner_join(., 
             annotation_data, 
             by = 'ensemble_name') %>% 
  dplyr::select(gene_name) %>% 
  write_tsv('Trans_12_DOWN_Pure_vs_hyb_genelist.txt')

# trans up 18 pure vs hyb -------------------------------------------------
trans_18_up = read_csv('Trans_UP_18_Pure_vs_hyb.csv')%>% 
  dplyr::rename(ensemble_name  = GeneID) %>% 
  inner_join(., 
             annotation_data, 
             by = 'ensemble_name') %>% 
  dplyr::select(gene_name) %>% 
  write_tsv('Trans_18_UP_Pure_vs_hyb_genelist.txt')


# trans down 18 pure vs hyb -----------------------------------------------
trans_18_DOWN = read_csv('Trans_DOWN_18_Pure_vs_hyb.csv')%>% 
  dplyr::rename(ensemble_name  = GeneID) %>% 
  inner_join(., 
             annotation_data, 
             by = 'ensemble_name') %>% 
  dplyr::select(gene_name) %>% 
  write_tsv('Trans_18_DOWN_Pure_vs_hyb_genelist.txt')



# trans 12 amb vs hyb -----------------------------------------------------

read_csv('Brain_Transgressive_expression_12degrees_FIXED.csv') %>% 
  dplyr::rename(ensemble_name  = GeneID) %>% 
  inner_join(., 
             annotation_data, 
             by = 'ensemble_name') %>% 
  write_csv('Trans_expression_12.csv')


read_csv('Brain_Transgressive_expression_18degrees.csv') %>% 
  dplyr::rename(ensemble_name  = GeneID) %>% 
  inner_join(., 
             annotation_data, 
             by = 'ensemble_name') %>% 
  write_csv('Trans_expression_18.csv')




# AS trans go genes -------------------------------------------------------

brain_as_trans_12 = read_csv('Brain_AS_Transgressive_expression_12degrees.csv') %>% 
  # filter(FDR < 0.05)%>% 
  # mutate(Regulated = case_when(
  #   logFC < 0 ~ 'Down-Regulated',
  #   logFC > 0 ~ 'Up-Regulated', 
  #   logFC == 0 ~ 'Neutral')) %>% 
  separate(col = EventRegion, 
           c('chromosome', 
             'Region'), 
           sep = ':') %>% 
  separate(col = Region, 
           c('start', 
             'end'), 
           sep = '-') %>% 
  separate(col = end, 
           c('end', 
             'direction'), 
           sep = '/') %>% 
  dplyr::select(-direction) %>% 
  mutate(header = 'chr') %>% 
  unite(col = chromosome, 
        c('header', 
          'chromosome'), 
        sep = '')%>% 
  mutate(start = as.numeric(start), 
         end = as.numeric(end)) %>% 
  mutate(mid = start + (end-start)/2) %>% 
  dplyr::select(EventName, 
                EventType, 
                chromosome, 
                start, 
                end, 
                mid)

inner_join(brain_as_trans_12,
           annotation_data,
           by = join_by(chromosome,
                        mid <= end,
                        mid >= start),
           suffix = c("_AS", "_Annotation"),
           relationship = "many-to-many") %>% 
  filter(feature == 'gene') %>% 
  dplyr::select(gene_name) %>% 
  write_tsv('AS_Brain_Pure_Hyb_Trans_12.txt')


brain_as_trans_18 = read_csv('Brain_AS_Transgressive_expression_18degrees.csv') %>% 
  # filter(FDR < 0.05)%>% 
  # mutate(Regulated = case_when(
  #   logFC < 0 ~ 'Down-Regulated',
  #   logFC > 0 ~ 'Up-Regulated', 
  #   logFC == 0 ~ 'Neutral')) %>% 
  separate(col = EventRegion, 
           c('chromosome', 
             'Region'), 
           sep = ':') %>% 
  separate(col = Region, 
           c('start', 
             'end'), 
           sep = '-') %>% 
  separate(col = end, 
           c('end', 
             'direction'), 
           sep = '/') %>% 
  dplyr::select(-direction) %>% 
  mutate(header = 'chr') %>% 
  unite(col = chromosome, 
        c('header', 
          'chromosome'), 
        sep = '')%>% 
  mutate(start = as.numeric(start), 
         end = as.numeric(end)) %>% 
  mutate(mid = start + (end-start)/2) %>% 
  dplyr::select(EventName, 
                EventType, 
                chromosome, 
                start, 
                end, 
                mid)

inner_join(brain_as_trans_18,
           annotation_data,
           by = join_by(chromosome,
                        mid <= end,
                        mid >= start),
           suffix = c("_AS", "_Annotation"),
           relationship = "many-to-many") %>% 
  filter(feature == 'gene') %>% 
  dplyr::select(gene_name) %>% 
  write_tsv('AS_Brain_Pure_Hyb_Trans_18.txt')


# AS plasticity annotation ------------------------------------------------

as_amb_plast_info = read_csv('Brain_plast_amb_AS.csv') %>% 
  filter(FDR < 0.05)%>% 
  mutate(Regulated = case_when(
    logFC < 0 ~ 'Down-Regulated',
    logFC > 0 ~ 'Up-Regulated', 
    logFC == 0 ~ 'Neutral')) %>% 
  separate(col = EventRegion, 
           c('chromosome', 
             'Region'), 
           sep = ':') %>% 
  separate(col = Region, 
           c('start', 
             'end'), 
           sep = '-') %>% 
  separate(col = end, 
           c('end', 
             'direction'), 
           sep = '/') %>% 
  dplyr::select(-direction) %>% 
  mutate(header = 'chr') %>% 
  unite(col = chromosome, 
        c('header', 
          'chromosome'), 
        sep = '')%>% 
  mutate(start = as.numeric(start), 
         end = as.numeric(end)) %>% 
  mutate(mid = start + (end-start)/2) %>% 
  dplyr::select(EventName, 
                EventType, 
                chromosome, 
                start, 
                end, 
                mid)

inner_join(as_amb_plast_info,
           annotation_data,
           by = join_by(chromosome,
                        mid <= end,
                        mid >= start),
           suffix = c("_AS", "_Annotation"),
           relationship = "many-to-many") %>% 
  filter(feature == 'gene') %>% 
  dplyr::select(gene_name) %>% 
  write_tsv('AS_amb_plast_genes.txt')
  

read_csv('Brain_plast_hyb_AS.csv') %>% 
  filter(FDR < 0.05)%>% 
  mutate(Regulated = case_when(
    logFC < 0 ~ 'Down-Regulated',
    logFC > 0 ~ 'Up-Regulated', 
    logFC == 0 ~ 'Neutral')) %>% 
  separate(col = EventRegion, 
           c('chromosome', 
             'Region'), 
           sep = ':') %>% 
  separate(col = Region, 
           c('start', 
             'end'), 
           sep = '-') %>% 
  separate(col = end, 
           c('end', 
             'direction'), 
           sep = '/') %>% 
  dplyr::select(-direction) %>% 
  mutate(header = 'chr') %>% 
  unite(col = chromosome, 
        c('header', 
          'chromosome'), 
        sep = '')%>% 
  mutate(start = as.numeric(start), 
         end = as.numeric(end)) %>% 
  mutate(mid = start + (end-start)/2) %>% 
  dplyr::select(EventName, 
                EventType, 
                chromosome, 
                start, 
                end, 
                mid) %>% inner_join(.,
           annotation_data,
           by = join_by(chromosome,
                        mid <= end,
                        mid >= start),
           suffix = c("_AS", "_Annotation"),
           relationship = "many-to-many") %>% 
  filter(feature == 'gene') %>% 
  dplyr::select(gene_name) %>% 
  write_tsv('AS_hyb_plast_genes.txt')
