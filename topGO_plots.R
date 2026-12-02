### topGO SKR gene expression graphs

setwd('C:/Users/phdma/OneDrive/OneDrive - University of Glasgow/Documents/Parsons_Postdoc/SKR_Hybrid_Gene_expression')

library(tidyverse)

go_pal = c('#84a59d', 
           '#f28482', 
           '#f6bd60')

go_pal2 = c('#184e77', 
            '#52b69a', 
            '#b5e48c')

go_pal3 = c('#5f0f40',
            '#184e77', 
            '#52b69a')

go_pal4 = c('#d1495b',
            '#00798c', 
            '#edae49')

# amb geo div 12 ----------------------------------------------------------
div_12_GO_BP = read_csv('Div_amb_geo_12_topGO_BP.csv') %>% 
  mutate(Type = 'Biological Process')
  # write_csv('Div_amb_geo_12_topGO_BP.csv')
div_12_GO_MF = read_csv("Div_amb_geo_12_topGO_MF.csv") %>% 
  mutate(Type = 'Molecular Function')
  # write_csv("Div_amb_geo_12_topGO_MF.csv")
div_12_GO_CC = read_csv("Div_amb_geo_12_topGO_CC.csv") %>% 
  mutate(Type = 'Cellular Component')
# %>% 
#   write_csv("Div_amb_geo_12_topGO_CC.csv")

div_12_topGO = bind_rows(div_12_GO_BP, 
                         div_12_GO_MF, 
                         div_12_GO_CC) %>% 
  unite(col = 'GO_Term', 
        c('GO.ID', 
          'Term'), 
        sep = ': ') %>% 
  mutate(neg_log_pval = -log10(weight01Fisher), 
         Type = factor(Type,
                       levels = c("Biological Process", 
                                  "Molecular Function", 
                                  "Cellular Component")))%>% 
  arrange(desc(Type), neg_log_pval) %>% 
  mutate(GO_Term = factor(GO_Term,
                          levels = unique(GO_Term)))

div_12_topGO_plot = ggplot(data = div_12_topGO, 
       aes(y = GO_Term, 
           x = neg_log_pval))+
  geom_col(aes(fill = Type), 
           col = 'black')+
  labs(x = '-Log(p-value)')+
  scale_fill_manual(values = go_pal4)+
  theme(axis.title.y = element_blank(), 
        panel.grid.major.y = element_blank(),
        legend.position = 'none')

ggsave('Div_12_amb_geo_topGO_plot.svg', 
       plot = div_12_topGO_plot, 
       dpi = 'retina', 
       units = 'cm', 
       width = 20, 
       height = 10)


# amb geo div 18 ----------------------------------------------------------

div_18_GO_BP %>% write_csv('Div_amb_geo_18_topGO_BP.csv')
div_18_GO_MF %>% write_csv("Div_amb_geo_18_topGO_MF.csv")
div_18_GO_CC %>% write_csv("Div_amb_geo_18_topGO_CC.csv")

div_18_GO_BP = read_csv('Div_amb_geo_18_topGO_BP.csv') %>% 
  mutate(Type = 'Biological Process')
div_18_GO_MF = read_csv("Div_amb_geo_18_topGO_MF.csv") %>% 
  mutate(Type = 'Molecular Function')
# div_18_GO_CC = read_csv("Div_amb_geo_18_topGO_CC.csv") %>% 
#   mutate(Type = 'Cellular Component')

div_18_topGO = bind_rows(div_18_GO_BP, 
                         div_18_GO_MF) %>% 
  unite(col = 'GO_Term', 
        c('GO.ID', 
          'Term'), 
        sep = ': ') %>% 
  mutate(neg_log_pval = -log10(weight01Fisher), 
         Type = factor(Type,
                       levels = c("Biological Process", 
                                  "Molecular Function", 
                                  "Cellular Component")))%>% 
  arrange(desc(Type), neg_log_pval) %>% 
  mutate(GO_Term = factor(GO_Term,
                          levels = unique(GO_Term)))

div_18_pal = c('#d1495b',
            '#edae49')

div_18_topGO_plot = ggplot(data = div_18_topGO, 
                           aes(y = GO_Term, 
                               x = neg_log_pval))+
  geom_col(aes(fill = Type), 
           col = 'black')+
  labs(x = '-Log(p-value)')+
  scale_fill_manual(values = div_18_pal)+
  theme(axis.title.y = element_blank(), 
        panel.grid.major.y = element_blank(),
        legend.position = 'none')


ggsave('Div_18_amb_geo_topGO_plot.svg', 
       plot = div_18_topGO_plot, 
       dpi = 'retina', 
       units = 'cm', 
       width = 20, 
       height = 10)



# Ambient plasticity ------------------------------------------------------
amb_plast_GO_BP %>% write_csv('Amb_plast_topGO_BP.csv')
amb_plast_GO_MF %>% write_csv('Amb_plast_topGO_MF.csv')
amb_plast_GO_CC %>% write_csv('Amb_plast_topGO_CC.csv')


amb_plast_GO_BP = read_csv('Amb_plast_topGO_BP.csv') %>% 
  mutate(Type = 'Biological Process')
amb_plast_GO_MF = read_csv("Amb_plast_topGO_MF.csv") %>% 
  mutate(Type = 'Molecular Function')
amb_plast_GO_CC = read_csv("Amb_plast_topGO_CC.csv") %>%
  mutate(Type = 'Cellular Component')

amb_plast_topGO = bind_rows(amb_plast_GO_BP, 
                         amb_plast_GO_MF, 
                         amb_plast_GO_CC) %>% 
  unite(col = 'GO_Term', 
        c('GO.ID', 
          'Term'), 
        sep = ': ') %>% 
  mutate(neg_log_pval = -log10(weight01Fisher), 
         Type = factor(Type,
           levels = c("Biological Process", 
                      "Molecular Function", 
                      "Cellular Component")))%>% 
  arrange(desc(Type), neg_log_pval) %>% 
  mutate(GO_Term = factor(GO_Term,
                          levels = unique(GO_Term))) 


amb_plast_topGO = read_csv('amb_plast_topGO.csv') %>% 
  mutate(neg_log_pval = -log10(weight01Fisher), 
         Type = factor(Type,
                       levels = c("Biological Process", 
                                  "Molecular Function", 
                                  "Cellular Component")))%>% 
  arrange(desc(Type), neg_log_pval) %>% 
  mutate(GO_Term = factor(GO_Term,
                          levels = unique(GO_Term))) 


amb_plast_topGO_plot = ggplot(data = amb_plast_topGO, 
                           aes(y = GO_Term, 
                               x = neg_log_pval, 
                               group = Type))+
  geom_col(aes(fill = Type),
           col = 'black')+
  labs(x = '-Log(p-value)')+
  scale_fill_manual(values = go_pal4)+
  theme(axis.title.y = element_blank(), 
        panel.grid.major.y = element_blank(), 
        legend.position = 'none', 
        axis.text.y = element_text(size = 8))


ggsave('Amb_plast_topGO_plot.tiff', 
       plot = amb_plast_topGO_plot, 
       dpi = 'retina', 
       units = 'cm', 
       width = 20, 
       height = 10)



# geothermal plasticity ---------------------------------------------------
geo_plast_GO_BP %>% write_csv('geo_plast_topGO_BP.csv')
geo_plast_GO_MF %>% write_csv('geo_plast_topGO_MF.csv')
geo_plast_GO_CC %>% write_csv('geo_plast_topGO_CC.csv')


geo_plast_GO_BP = read_csv('geo_plast_topGO_BP.csv') %>% 
  mutate(Type = 'Biological Process')
geo_plast_GO_MF = read_csv("geo_plast_topGO_MF.csv") %>% 
  mutate(Type = 'Molecular Function')
geo_plast_GO_CC = read_csv("geo_plast_topGO_CC.csv") %>%
  mutate(Type = 'Cellular Component')

geo_plast_topGO = bind_rows(geo_plast_GO_BP, 
                            geo_plast_GO_MF, 
                            geo_plast_GO_CC) %>% 
  unite(col = 'GO_Term', 
        c('GO.ID', 
          'Term'), 
        sep = ': ') %>% 
  mutate(neg_log_pval = -log10(weight01Fisher), 
         Type = factor(Type,
                       levels = c("Biological Process", 
                                  "Molecular Function", 
                                  "Cellular Component")))%>% 
  arrange(desc(Type), neg_log_pval) %>% 
  mutate(GO_Term = factor(GO_Term,
                          levels = unique(GO_Term))) 



geo_plast_topGO_plot = ggplot(data = geo_plast_topGO, 
                              aes(y = GO_Term, 
                                  x = neg_log_pval, 
                                  group = Type))+
  geom_col(aes(fill = Type),
           col = 'black')+
  labs(x = '-Log(p-value)')+
  scale_fill_manual(values = go_pal4)+
  theme(axis.title.y = element_blank(), 
        panel.grid.major.y = element_blank(), 
        legend.position = 'none', 
        axis.text.y = element_text(size = 8))


ggsave('geo_plast_topGO_plot.tiff', 
       plot = geo_plast_topGO_plot, 
       dpi = 'retina', 
       units = 'cm', 
       width = 30, 
       height = 15)


# hyrbid plasticity -------------------------------------------------------
hyb_plast_GO_BP %>% write_csv('hyb_plast_topGO_BP.csv')
hyb_plast_GO_MF %>% write_csv('hyb_plast_topGO_MF.csv')
hyb_plast_GO_CC %>% write_csv('hyb_plast_topGO_CC.csv')


hyb_plast_GO_BP = read_csv('hyb_plast_topGO_BP.csv') %>% 
  mutate(Type = 'Biological Process')
hyb_plast_GO_MF = read_csv("hyb_plast_topGO_MF.csv") %>% 
  mutate(Type = 'Molecular Function')
hyb_plast_GO_CC = read_csv("hyb_plast_topGO_CC.csv") %>%
  mutate(Type = 'Cellular Component')

hyb_plast_topGO = bind_rows(hyb_plast_GO_BP, 
                            hyb_plast_GO_MF, 
                            hyb_plast_GO_CC) %>% 
  unite(col = 'GO_Term', 
        c('GO.ID', 
          'Term'), 
        sep = ': ') %>% 
  mutate(neg_log_pval = -log10(weight01Fisher), 
         Type = factor(Type,
                       levels = c("Biological Process", 
                                  "Molecular Function", 
                                  "Cellular Component")))%>% 
  arrange(desc(Type), neg_log_pval) %>% 
  mutate(GO_Term = factor(GO_Term,
                          levels = unique(GO_Term))) 



hyb_plast_topGO_plot = ggplot(data = hyb_plast_topGO, 
                              aes(y = GO_Term, 
                                  x = neg_log_pval, 
                                  group = Type))+
  geom_col(aes(fill = Type),
           col = 'black')+
  labs(x = '-Log(p-value)')+
  scale_fill_manual(values = go_pal4)+
  theme(axis.title.y = element_blank(), 
        panel.grid.major.y = element_blank(), 
        legend.position = 'none', 
        axis.text.y = element_text(size = 8))


ggsave('hyb_plast_topGO_plot.tiff', 
       plot = hyb_plast_topGO_plot, 
       dpi = 'retina', 
       units = 'cm', 
       width = 35, 
       height = 20)


# overlap plasticity ------------------------------------------------------

# overlap_plast_GO_BP %>% write_csv('overlap_plast_topGO_BP.csv')
# overlap_plast_GO_MF %>% write_csv('overlap_plast_topGO_MF.csv')
# overlap_plast_GO_CC %>% write_csv('overlap_plast_topGO_CC.csv')


overlap_plast_GO_BP = read_csv('overlap_plast_topGO_BP.csv') %>% 
  mutate(Type = 'Biological Process')
overlap_plast_GO_MF = read_csv("overlap_plast_topGO_MF.csv") %>% 
  mutate(Type = 'Molecular Function')
overlap_plast_GO_CC = read_csv("overlap_plast_topGO_CC.csv") %>%
  mutate(Type = 'Cellular Component')

overlap_plast_topGO = bind_rows(overlap_plast_GO_BP, 
                            overlap_plast_GO_MF, 
                            overlap_plast_GO_CC) %>% 
  unite(col = 'GO_Term', 
        c('GO.ID', 
          'Term'), 
        sep = ': ') %>% 
  mutate(neg_log_pval = -log10(weight01Fisher), 
         Type = factor(Type,
                       levels = c("Biological Process", 
                                  "Molecular Function", 
                                  "Cellular Component")))%>% 
  arrange(desc(Type), neg_log_pval) %>% 
  mutate(GO_Term = factor(GO_Term,
                          levels = unique(GO_Term))) 



overlap_plast_topGO_plot = ggplot(data = overlap_plast_topGO, 
                              aes(y = GO_Term, 
                                  x = neg_log_pval, 
                                  group = Type))+
  geom_col(aes(fill = Type),
           col = 'black')+
  labs(x = '-Log(p-value)')+
  scale_fill_manual(values = go_pal4)+
  theme(axis.title.y = element_blank(), 
        panel.grid.major.y = element_blank(), 
        legend.position = 'none')


ggsave('overlap_plast_topGO_plot.svg', 
       plot = overlap_plast_topGO_plot, 
       dpi = 'retina', 
       units = 'cm', 
       width = 20, 
       height = 15)


# alternative splicing plasticity -----------------------------------------

as_amb_plast_topgo = read_csv('AS_amb_plast_TopGO.csv')%>% 
  unite(col = 'GO_Term', 
        c('GO.ID', 
          'Term'), 
        sep = ': ') %>%
  mutate(Type = case_when(
    GO_process == 'BP' ~ 'Biological Process', 
    GO_process == 'MF' ~ 'Molecular Function', 
    GO_process == 'CC' ~ 'Cellular Component')) %>% 
  mutate(neg_log_pval = -log10(weight01Fisher), 
         Type = factor(Type,
                       levels = c("Biological Process", 
                                  "Molecular Function", 
                                  "Cellular Component")))%>% 
  arrange(desc(Type), neg_log_pval) %>% 
  mutate(GO_Term = factor(GO_Term,
                          levels = unique(GO_Term))) 


as_amb_plast_topGO_plot = ggplot(data = as_amb_plast_topgo, 
                              aes(y = GO_Term, 
                                  x = neg_log_pval, 
                                  group = Type))+
  geom_col(aes(fill = Type),
           col = 'black')+
  labs(x = '-Log(p-value)')+
  scale_fill_manual(values = go_pal4)+
  theme(axis.title.y = element_blank(), 
        panel.grid.major.y = element_blank(), 
        legend.position = 'none', 
        axis.text.y = element_text(size = 8))


ggsave('AS_Amb_plast_topGO_plot.tiff', 
       plot = as_amb_plast_topGO_plot, 
       dpi = 'retina', 
       units = 'cm', 
       width = 20, 
       height = 10)


as_geo_plast_topgo = read_csv('AS_geo_plast_TopGO.csv')%>% 
  unite(col = 'GO_Term', 
        c('GO.ID', 
          'Term'), 
        sep = ': ') %>%
  mutate(Type = case_when(
    GO_process == 'BP' ~ 'Biological Process', 
    GO_process == 'MF' ~ 'Molecular Function', 
    GO_process == 'CC' ~ 'Cellular Component')) %>% 
  mutate(neg_log_pval = -log10(weight01Fisher), 
         Type = factor(Type,
                       levels = c("Biological Process", 
                                  "Molecular Function", 
                                  "Cellular Component")))%>% 
  arrange(desc(Type), neg_log_pval) %>% 
  mutate(GO_Term = factor(GO_Term,
                          levels = unique(GO_Term))) 


as_geo_plast_topGO_plot = ggplot(data = as_geo_plast_topgo, 
                                 aes(y = GO_Term, 
                                     x = neg_log_pval, 
                                     group = Type))+
  geom_col(aes(fill = Type),
           col = 'black')+
  labs(x = '-Log(p-value)')+
  scale_fill_manual(values = go_pal4)+
  theme(axis.title.y = element_blank(), 
        panel.grid.major.y = element_blank(), 
        legend.position = 'none', 
        axis.text.y = element_text(size = 8))


ggsave('AS_geo_plast_topGO_plot.tiff', 
       plot = as_geo_plast_topGO_plot, 
       dpi = 'retina', 
       units = 'cm', 
       width = 20, 
       height = 10)


as_hyb_plast_topgo = read_csv('AS_hyb_plast_TopGO.csv')%>% 
  unite(col = 'GO_Term', 
        c('GO.ID', 
          'Term'), 
        sep = ': ') %>%
  mutate(Type = case_when(
    GO_process == 'BP' ~ 'Biological Process', 
    GO_process == 'MF' ~ 'Molecular Function', 
    GO_process == 'CC' ~ 'Cellular Component')) %>% 
  mutate(neg_log_pval = -log10(weight01Fisher), 
         Type = factor(Type,
                       levels = c("Biological Process", 
                                  "Molecular Function", 
                                  "Cellular Component")))%>% 
  arrange(desc(Type), neg_log_pval) %>% 
  mutate(GO_Term = factor(GO_Term,
                          levels = unique(GO_Term))) 


as_hyb_plast_topGO_plot = ggplot(data = as_hyb_plast_topgo, 
                                 aes(y = GO_Term, 
                                     x = neg_log_pval, 
                                     group = Type))+
  geom_col(aes(fill = Type),
           col = 'black')+
  labs(x = '-Log(p-value)')+
  scale_fill_manual(values = go_pal4)+
  theme(axis.title.y = element_blank(), 
        panel.grid.major.y = element_blank(), 
        legend.position = 'none', 
        axis.text.y = element_text(size = 8))


ggsave('AS_hyb_plast_topGO_plot.tiff', 
       plot = as_hyb_plast_topGO_plot, 
       dpi = 'retina', 
       units = 'cm', 
       width = 20, 
       height = 10)


# trans 12 pure vs hyb ----------------------------------------------------

trans_12_pure_hyb_GO_BP %>% write_csv('trans_12_pure_hyb_topGO_BP.csv')
trans_12_pure_hyb_GO_MF %>% write_csv('trans_12_pure_hyb_topGO_MF.csv')
trans_12_pure_hyb_GO_CC %>% write_csv('trans_12_pure_hyb_topGO_CC.csv')

trans_12_pure_hyb_GO = read_csv('TopGO_DEG_trans_12_pure_hyb_results.csv')%>% 
  mutate(weight01Fisher = as.character(weight01Fisher)) %>% 
  mutate(Type = case_when(
    process == 'BP' ~ 'Biological Process', 
    process == 'MF' ~ 'Molecular Function', 
    process == 'CC' ~ 'Cellular Component'))%>% 
  unite(col = 'GO_Term', 
        c('GO.ID', 
          'Term'), 
        sep = ': ') %>%
  mutate(weight01Fisher = as.numeric(weight01Fisher)) %>%
  mutate(weight01Fisher = replace_na(weight01Fisher, 1e-6)) %>%
  mutate(neg_log_pval = -log10(weight01Fisher), 
         Type = factor(Type,
                       levels = c("Biological Process", 
                                  "Molecular Function", 
                                  "Cellular Component")))%>% 
  arrange(desc(Type), neg_log_pval) %>% 
  mutate(GO_Term = factor(GO_Term,
                          levels = unique(GO_Term)))

# trans_12_pure_hyb_GO_BP = read_csv('trans_12_pure_hyb_topGO_BP.csv') %>% 
#     mutate(Type = 'Biological Process') %>% 
#     mutate(weight01Fisher = as.character(weight01Fisher))
# trans_12_pure_hyb_GO_MF = read_csv("trans_12_pure_hyb_topGO_MF.csv") %>% 
#   mutate(Type = 'Molecular Function')
# trans_12_pure_hyb_GO_CC = read_csv("trans_12_pure_hyb_topGO_CC.csv") %>%
#   mutate(Type = 'Cellular Component') %>% 
#   mutate(weight01Fisher = as.character(weight01Fisher))
# 
# trans_12_pure_hyb_topGO = bind_rows(trans_12_pure_hyb_GO_BP, 
#                                 trans_12_pure_hyb_GO_MF, 
#                                 trans_12_pure_hyb_GO_CC) %>% 
#   unite(col = 'GO_Term', 
#         c('GO.ID', 
#           'Term'), 
#         sep = ': ') %>%
#   mutate(weight01Fisher = as.numeric(weight01Fisher)) %>%
#   mutate(weight01Fisher = replace_na(weight01Fisher, 1e-6)) %>%
#   mutate(neg_log_pval = -log10(weight01Fisher), 
#          Type = factor(Type,
#                        levels = c("Biological Process", 
#                                   "Molecular Function", 
#                                   "Cellular Component")))%>% 
#   arrange(desc(Type), neg_log_pval) %>% 
#   mutate(GO_Term = factor(GO_Term,
#                           levels = unique(GO_Term))) 
# 


trans_12_pure_hyb_topGO_plot = ggplot(data = trans_12_pure_hyb_GO, 
                                  aes(y = GO_Term, 
                                      x = neg_log_pval, 
                                      group = Type))+
  geom_col(aes(fill = Type),
           col = 'black')+
  labs(x = '-Log(p-value)')+
  scale_fill_manual(values = go_pal4)+
  theme(axis.title.y = element_blank(), 
        panel.grid.major.y = element_blank(), 
        legend.position = 'none', 
        axis.text.y = element_text(size = 6))


ggsave('trans_12_pure_hyb_topGO_plot.svg', 
       plot = trans_12_pure_hyb_topGO_plot, 
       dpi = 'retina', 
       units = 'cm', 
       width = 50, 
       height = 40)


# trans 18 pure vs hyb ----------------------------------------------------

trans_18_pure_hyb_GO_BP %>% write_csv('trans_18_pure_hyb_topGO_BP.csv')
trans_18_pure_hyb_GO_MF %>% write_csv('trans_18_pure_hyb_topGO_MF.csv')
trans_18_pure_hyb_GO_CC %>% write_csv('trans_18_pure_hyb_topGO_CC.csv')


trans_18_pure_hyb_GO_BP = read_csv('trans_18_pure_hyb_topGO_BP.csv') %>% 
  mutate(Type = 'Biological Process') %>% 
  mutate(weight01Fisher = as.character(weight01Fisher))
trans_18_pure_hyb_GO_MF = read_csv("trans_18_pure_hyb_topGO_MF.csv") %>% 
  mutate(Type = 'Molecular Function')
trans_18_pure_hyb_GO_CC = read_csv("trans_18_pure_hyb_topGO_CC.csv") %>%
  mutate(Type = 'Cellular Component') %>% 
  mutate(weight01Fisher = as.character(weight01Fisher))

trans_18_pure_hyb_topGO = bind_rows(trans_18_pure_hyb_GO_BP, 
                                    trans_18_pure_hyb_GO_MF, 
                                    trans_18_pure_hyb_GO_CC) %>% 
  unite(col = 'GO_Term', 
        c('GO.ID', 
          'Term'), 
        sep = ': ') %>%
  mutate(weight01Fisher = as.numeric(weight01Fisher)) %>%
  mutate(weight01Fisher = replace_na(weight01Fisher, 1e-6)) %>%
  mutate(neg_log_pval = -log10(weight01Fisher), 
         Type = factor(Type,
                       levels = c("Biological Process", 
                                  "Molecular Function", 
                                  "Cellular Component")))%>% 
  arrange(desc(Type), neg_log_pval) %>% 
  mutate(GO_Term = factor(GO_Term,
                          levels = unique(GO_Term))) 



trans_18_pure_hyb_topGO_plot = ggplot(data = trans_18_pure_hyb_topGO, 
                                      aes(y = GO_Term, 
                                          x = neg_log_pval, 
                                          group = Type))+
  geom_col(aes(fill = Type),
           col = 'black')+
  labs(x = '-Log(p-value)')+
  scale_fill_manual(values = go_pal4)+
  theme(axis.title.y = element_blank(), 
        panel.grid.major.y = element_blank(), 
        legend.position = 'none', 
        axis.text.y = element_text(size = 6))


ggsave('trans_18_pure_hyb_topGO_plot.svg', 
       plot = trans_18_pure_hyb_topGO_plot, 
       dpi = 'retina', 
       units = 'cm', 
       width = 50, 
       height = 40)



# DEG AS overlap plots ----------------------------------------------------



# upreg 12 ----------------------------------------------------------------

overlap_upreg_12_topgo = read_csv('overlap_upreg_genes_12_TopGO.csv')%>% 
  unite(col = 'GO_Term', 
        c('GO.ID', 
          'Term'), 
        sep = ': ') %>%
  mutate(Type = case_when(
    GO_process == 'BP' ~ 'Biological Process', 
    GO_process == 'MF' ~ 'Molecular Function', 
    GO_process == 'CC' ~ 'Cellular Component')) %>% 
  mutate(neg_log_pval = -log10(weight01Fisher), 
         Type = factor(Type,
                       levels = c("Biological Process", 
                                  "Molecular Function", 
                                  "Cellular Component")))%>% 
  arrange(desc(Type), neg_log_pval) %>% 
  mutate(GO_Term = factor(GO_Term,
                          levels = unique(GO_Term))) 


overlap_upreg_12_topGO_plot = ggplot(data = overlap_upreg_12_topgo, 
                                 aes(y = GO_Term, 
                                     x = neg_log_pval, 
                                     group = Type))+
  geom_col(aes(fill = Type),
           col = 'black')+
  labs(x = '-Log(p-value)')+
  scale_fill_manual(values = go_pal4)+
  theme(axis.title.y = element_blank(), 
        panel.grid.major.y = element_blank(), 
        legend.position = 'none', 
        axis.text.y = element_text(size = 8))


ggsave('overlap_upreg_12_topGO_plot.tiff', 
       plot = overlap_upreg_12_topGO_plot, 
       dpi = 'retina', 
       units = 'cm', 
       width = 20, 
       height = 10)
# upreg 18 ----------------------------------------------------------------

overlap_upreg_18_topgo = read_csv('overlap_upreg_genes_18_TopGO.csv')%>% 
  unite(col = 'GO_Term', 
        c('GO.ID', 
          'Term'), 
        sep = ': ') %>%
  mutate(Type = case_when(
    GO_process == 'BP' ~ 'Biological Process', 
    GO_process == 'MF' ~ 'Molecular Function', 
    GO_process == 'CC' ~ 'Cellular Component')) %>% 
  mutate(neg_log_pval = -log10(weight01Fisher), 
         Type = factor(Type,
                       levels = c("Biological Process", 
                                  "Molecular Function", 
                                  "Cellular Component")))%>% 
  arrange(desc(Type), neg_log_pval) %>% 
  mutate(GO_Term = factor(GO_Term,
                          levels = unique(GO_Term))) 


overlap_upreg_18_topGO_plot = ggplot(data = overlap_upreg_18_topgo, 
                                     aes(y = GO_Term, 
                                         x = neg_log_pval, 
                                         group = Type))+
  geom_col(aes(fill = Type),
           col = 'black')+
  labs(x = '-Log(p-value)')+
  scale_fill_manual(values = go_pal4)+
  theme(axis.title.y = element_blank(), 
        panel.grid.major.y = element_blank(), 
        legend.position = 'none', 
        axis.text.y = element_text(size = 8))


ggsave('overlap_upreg_18_topGO_plot.tiff', 
       plot = overlap_upreg_18_topGO_plot, 
       dpi = 'retina', 
       units = 'cm', 
       width = 20, 
       height = 10)

# mismatch 12 -------------------------------------------------------------
mismatch_12_topgo = read_csv('Mismatch_12_DEG_AS_TopGO.csv')%>% 
  unite(col = 'GO_Term', 
        c('GO.ID', 
          'Term'), 
        sep = ': ') %>%
  mutate(Type = case_when(
    GO_process == 'BP' ~ 'Biological Process', 
    GO_process == 'MF' ~ 'Molecular Function', 
    GO_process == 'CC' ~ 'Cellular Component')) %>% 
  mutate(neg_log_pval = -log10(weight01Fisher), 
         Type = factor(Type,
                       levels = c("Biological Process", 
                                  "Molecular Function", 
                                  "Cellular Component")))%>% 
  arrange(desc(Type), neg_log_pval) %>% 
  mutate(GO_Term = factor(GO_Term,
                          levels = unique(GO_Term))) 


mismatch_12_topGO_plot = ggplot(data = mismatch_12_topgo, 
                                     aes(y = GO_Term, 
                                         x = neg_log_pval, 
                                         group = Type))+
  geom_col(aes(fill = Type),
           col = 'black')+
  labs(x = '-Log(p-value)')+
  scale_fill_manual(values = go_pal4)+
  theme(axis.title.y = element_blank(), 
        panel.grid.major.y = element_blank(), 
        legend.position = 'none', 
        axis.text.y = element_text(size = 8))


ggsave('mismatch_12_topGO_plot.tiff', 
       plot = mismatch_12_topGO_plot, 
       dpi = 'retina', 
       units = 'cm', 
       width = 20, 
       height = 10)

# mismatch 18 -------------------------------------------------------------
mismatch_18_topgo = read_csv('Mismatch_18_DEG_AS_TopGO.csv')%>% 
  unite(col = 'GO_Term', 
        c('GO.ID', 
          'Term'), 
        sep = ': ') %>%
  mutate(Type = case_when(
    GO_process == 'BP' ~ 'Biological Process', 
    GO_process == 'MF' ~ 'Molecular Function', 
    GO_process == 'CC' ~ 'Cellular Component')) %>% 
  mutate(neg_log_pval = -log10(weight01Fisher), 
         Type = factor(Type,
                       levels = c("Biological Process", 
                                  "Molecular Function", 
                                  "Cellular Component")))%>% 
  arrange(desc(Type), neg_log_pval) %>% 
  mutate(GO_Term = factor(GO_Term,
                          levels = unique(GO_Term))) 


mismatch_18_topGO_plot = ggplot(data = mismatch_18_topgo, 
                                aes(y = GO_Term, 
                                    x = neg_log_pval, 
                                    group = Type))+
  geom_col(aes(fill = Type),
           col = 'black')+
  labs(x = '-Log(p-value)')+
  scale_fill_manual(values = go_pal4)+
  theme(axis.title.y = element_blank(), 
        panel.grid.major.y = element_blank(), 
        legend.position = 'none', 
        axis.text.y = element_text(size = 8))


ggsave('mismatch_18_topGO_plot.tiff', 
       plot = mismatch_18_topGO_plot, 
       dpi = 'retina', 
       units = 'cm', 
       width = 20, 
       height = 10)



# AS trans 12 topgo -------------------------------------------------------

as_trans_12_topgo = read_csv('as_brain_trans_genes_12_TopGO.csv')%>% 
  unite(col = 'GO_Term', 
        c('GO.ID', 
          'Term'), 
        sep = ': ') %>%
  mutate(Type = case_when(
    GO_process == 'BP' ~ 'Biological Process', 
    GO_process == 'MF' ~ 'Molecular Function', 
    GO_process == 'CC' ~ 'Cellular Component')) %>% 
  mutate(neg_log_pval = -log10(weight01Fisher), 
         Type = factor(Type,
                       levels = c("Biological Process", 
                                  "Molecular Function", 
                                  "Cellular Component")))%>% 
  arrange(desc(Type), neg_log_pval) %>% 
  mutate(GO_Term = factor(GO_Term,
                          levels = unique(GO_Term))) 


as_trans_12_topGO_plot = ggplot(data = as_trans_12_topgo, 
                                aes(y = GO_Term, 
                                    x = neg_log_pval, 
                                    group = Type))+
  geom_col(aes(fill = Type),
           col = 'black')+
  labs(x = '-Log(p-value)')+
  scale_fill_manual(values = go_pal4)+
  theme(axis.title.y = element_blank(), 
        panel.grid.major.y = element_blank(), 
        legend.position = 'none', 
        axis.text.y = element_text(size = 8))


ggsave('as_trans_12_topGO_plot.svg', 
       plot = as_trans_12_topGO_plot, 
       dpi = 'retina', 
       units = 'cm', 
       width = 20, 
       height = 15)


# AS trans 18 topgo -------------------------------------------------------

as_trans_18_topgo = read_csv('as_brain_trans_genes_18_TopGO.csv')%>% 
  unite(col = 'GO_Term', 
        c('GO.ID', 
          'Term'), 
        sep = ': ') %>%
  mutate(Type = case_when(
    GO_process == 'BP' ~ 'Biological Process', 
    GO_process == 'MF' ~ 'Molecular Function', 
    GO_process == 'CC' ~ 'Cellular Component')) %>% 
  mutate(neg_log_pval = -log10(weight01Fisher), 
         Type = factor(Type,
                       levels = c("Biological Process", 
                                  "Molecular Function", 
                                  "Cellular Component")))%>% 
  arrange(desc(Type), neg_log_pval) %>% 
  mutate(GO_Term = factor(GO_Term,
                          levels = unique(GO_Term))) 


as_trans_18_topGO_plot = ggplot(data = as_trans_18_topgo, 
                                aes(y = GO_Term, 
                                    x = neg_log_pval, 
                                    group = Type))+
  geom_col(aes(fill = Type),
           col = 'black')+
  labs(x = '-Log(p-value)')+
  scale_fill_manual(values = go_pal4)+
  theme(axis.title.y = element_blank(), 
        panel.grid.major.y = element_blank(), 
        legend.position = 'none', 
        axis.text.y = element_text(size = 8))


ggsave('as_trans_18_topGO_plot.svg', 
       plot = as_trans_18_topGO_plot, 
       dpi = 'retina', 
       units = 'cm', 
       width = 20, 
       height = 15)


# Nonsense mediated decay -------------------------------------------------

as_trans_NMD_12_topgo = read_csv('as_Trans_IR_NMD_12_TopGO.csv')%>% 
  unite(col = 'GO_Term', 
        c('GO.ID', 
          'Term'), 
        sep = ': ') %>%
  mutate(Type = case_when(
    GO_process == 'BP' ~ 'Biological Process', 
    GO_process == 'MF' ~ 'Molecular Function', 
    GO_process == 'CC' ~ 'Cellular Component')) %>% 
  mutate(neg_log_pval = -log10(weight01Fisher), 
         Type = factor(Type,
                       levels = c("Biological Process", 
                                  "Molecular Function", 
                                  "Cellular Component")))%>% 
  arrange(desc(Type), neg_log_pval) %>% 
  mutate(GO_Term = factor(GO_Term,
                          levels = unique(GO_Term))) 


as_trans_NMD_12_topGO_plot = ggplot(data = as_trans_NMD_12_topgo, 
                                aes(y = GO_Term, 
                                    x = neg_log_pval, 
                                    group = Type))+
  geom_col(aes(fill = Type),
           col = 'black')+
  labs(x = '-Log(p-value)', 
       title = 'G) 12°C Nonsense mediated decay')+
  scale_fill_manual(values = go_pal4)+
  theme(axis.title.y = element_blank(), 
        panel.grid.major.y = element_blank(), 
        legend.position = 'none', 
        axis.text.y = element_text(size = 8))


# ggsave('as_trans_12_topGO_plot.svg', 
#        plot = as_trans_NMD_12_topGO_plot, 
#        dpi = 'retina', 
#        units = 'cm', 
#        width = 20, 
#        height = 15)


as_trans_NMD_18_topgo = read_csv('as_Trans_IR_NMD_18_TopGO.csv')%>% 
  unite(col = 'GO_Term', 
        c('GO.ID', 
          'Term'), 
        sep = ': ') %>%
  mutate(Type = case_when(
    GO_process == 'BP' ~ 'Biological Process', 
    GO_process == 'MF' ~ 'Molecular Function', 
    GO_process == 'CC' ~ 'Cellular Component')) %>% 
  mutate(neg_log_pval = -log10(weight01Fisher), 
         Type = factor(Type,
                       levels = c("Biological Process", 
                                  "Molecular Function", 
                                  "Cellular Component")))%>% 
  arrange(desc(Type), neg_log_pval) %>% 
  mutate(GO_Term = factor(GO_Term,
                          levels = unique(GO_Term))) 


as_trans_NMD_18_topGO_plot = ggplot(data = as_trans_NMD_18_topgo, 
                                    aes(y = GO_Term, 
                                        x = neg_log_pval, 
                                        group = Type))+
  geom_col(aes(fill = Type),
           col = 'black')+
  labs(x = '-Log(p-value)', 
       title = 'H) 18°C Nonsense mediated decay')+
  scale_fill_manual(values = go_pal4)+
  theme(axis.title.y = element_blank(), 
        panel.grid.major.y = element_blank(), 
        legend.position = 'none', 
        axis.text.y = element_text(size = 8))


as_trans_nonNMD_12_topgo = read_csv('as_Trans_IR_nonNMD_12_TopGO.csv')%>% 
  unite(col = 'GO_Term', 
        c('GO.ID', 
          'Term'), 
        sep = ': ') %>%
  mutate(Type = case_when(
    GO_process == 'BP' ~ 'Biological Process', 
    GO_process == 'MF' ~ 'Molecular Function', 
    GO_process == 'CC' ~ 'Cellular Component')) %>% 
  mutate(neg_log_pval = -log10(weight01Fisher), 
         Type = factor(Type,
                       levels = c("Biological Process", 
                                  "Molecular Function", 
                                  "Cellular Component")))%>% 
  arrange(desc(Type), neg_log_pval) %>% 
  mutate(GO_Term = factor(GO_Term,
                          levels = unique(GO_Term))) 


as_trans_nonNMD_12_topGO_plot = ggplot(data = as_trans_nonNMD_12_topgo, 
                                    aes(y = GO_Term, 
                                        x = neg_log_pval, 
                                        group = Type))+
  geom_col(aes(fill = Type),
           col = 'black')+
  labs(x = '-Log(p-value)', 
       title = 'I) 12°C Putative novel protein structure')+
  scale_fill_manual(values = go_pal4)+
  theme(axis.title.y = element_blank(), 
        panel.grid.major.y = element_blank(), 
        legend.position = 'none', 
        axis.text.y = element_text(size = 8))


as_trans_nonNMD_18_topgo = read_csv('as_Trans_IR_nonNMD_18_TopGO.csv')%>% 
  unite(col = 'GO_Term', 
        c('GO.ID', 
          'Term'), 
        sep = ': ') %>%
  mutate(Type = case_when(
    GO_process == 'BP' ~ 'Biological Process', 
    GO_process == 'MF' ~ 'Molecular Function', 
    GO_process == 'CC' ~ 'Cellular Component')) %>% 
  mutate(neg_log_pval = -log10(weight01Fisher), 
         Type = factor(Type,
                       levels = c("Biological Process", 
                                  "Molecular Function", 
                                  "Cellular Component")))%>% 
  arrange(desc(Type), neg_log_pval) %>% 
  mutate(GO_Term = factor(GO_Term,
                          levels = unique(GO_Term))) 


as_trans_nonNMD_18_topGO_plot = ggplot(data = as_trans_nonNMD_18_topgo, 
                                       aes(y = GO_Term, 
                                           x = neg_log_pval, 
                                           group = Type))+
  geom_col(aes(fill = Type),
           col = 'black')+
  labs(x = '-Log(p-value)', 
       title = 'J) 18°C Putative novel protein structure')+
  scale_fill_manual(values = go_pal4)+
  theme(axis.title.y = element_blank(), 
        panel.grid.major.y = element_blank(), 
        legend.position = 'none', 
        axis.text.y = element_text(size = 8))



trans_NMD_combo = (as_trans_NMD_12_topGO_plot+as_trans_NMD_18_topGO_plot)/(as_trans_nonNMD_12_topGO_plot+as_trans_nonNMD_18_topGO_plot)


ggsave('AS_Transgressive_NMD_topGO_plot_Newlabs.svg',
       plot = trans_NMD_combo,
       dpi = 'retina',
       units = 'cm',
       width = 40,
       height = 30)
