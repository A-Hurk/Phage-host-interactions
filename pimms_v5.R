# README #######################################################################
# Hi, sorry, this script is terribly annotated, so if anything is unclear, feel
# free to reach out to a.w.m.vandenhurk@amsterdamumc.nl, anytime!

# INIT #########################################################################
suppressMessages(library(tidyverse))
suppressMessages(library(data.table))
suppressMessages(library(vegan))
suppressMessages(library(patchwork))
suppressMessages(library(ggpubr))
suppressMessages(library(ggtext))
suppressMessages(library(ggrepel))
suppressMessages(library(colorspace))
suppressMessages(library(readxl))
suppressMessages(library(bipartite))
suppressMessages(library(gridExtra))
suppressMessages(library(grid))
suppressMessages(library(paco))
suppressMessages(library(ape))
suppressMessages(library(ggtree))
suppressMessages(library(glmmTMB))
suppressMessages(library(DHARMa))
suppressMessages(library(magick))
suppressMessages(library(ggh4x))
suppressMessages(library(pdftools))
suppressMessages(library(scales))

directory <- "C:/Phd_projects/pimms_v5/"
samples <- c("M069_-7", "M069_0", "M069_2", "M069_4", "M069_7", "M069_14", "M069_28",
             "M082_-7", "M082_0", "M082_2", "M082_4", "M082_7", "M082_14", "M082_28")
samples_vlp <- c("M069_0", "M069_2", "M069_28",
                 "M082_0", "M082_2", "M082_28")
subjects <- unique(str_remove(samples, "_.*"))

theme_set(theme_bw() + theme(legend.position = "bottom",
                             panel.grid.minor = element_blank(),
                             panel.grid.major = element_blank(),
                             legend.key.size = unit(0.3, "cm")))

`%nin%` <- Negate(`%in%`)

# VIRAL  #######################################################################
# VIRUSES >90% COMPLETE >50% BREADTH IN VLP
# VIRAL CONTIGS WGS
file_list <- paste0(directory, "FFT_HiC_placebo_2/output/WGS/instrain_viral/instrain/", samples, "/output/", samples, "_genome_info.tsv") %>% 
  map( ~ read_delim(., delim = "\t", escape_double = F, trim_ws = T, show_col_types = F, col_names = T))
viral <- map2(file_list, samples, ~.x %>% mutate(sample = .y)) %>%
  bind_rows() %>%
  mutate(virus = genome,
         type = "Bulk") %>%
  select(type, sample, virus, length, breadth, coverage, nucl_diversity)

# VIRAL CONTIGS VLP
file_list <- paste0(directory, "FFT_HiC_placebo_2/output/VLP/instrain_viral/instrain/", samples_vlp, "/output/", samples_vlp, "_genome_info.tsv") %>% 
  map( ~ read_delim(., delim = "\t", escape_double = F, trim_ws = T, show_col_types = F, col_names = T))
viral <- map2(file_list, samples_vlp, ~.x %>% mutate(sample = .y)) %>%
  bind_rows() %>%
  mutate(virus = genome,
         type = "VLP") %>%
  select(type, sample, virus, length, breadth, coverage, nucl_diversity) %>%
  rbind(viral)

# GC CONTENT
viral <- read_delim(paste0(directory, "FFT_HiC_placebo_2/output/unified/pharokka/", subjects, "/pharokka_length_gc_cds_density.tsv"), delim = "\t", col_names = T, show_col_types = F) %>%
  select(virus = contig, gc = gc_perc) %>%
  merge(viral)

# TAXONOMY
viral <- read_csv(paste0(directory, "Linux_output/output/vcontact3/exports/final_assignments.csv"), show_col_types = F) %>%
  select(virus_short = Genome, realm = realm_prediction, kingdom = kingdom_prediction, phylum = phylum_prediction, class = class_prediction, order = order_prediction, family = family_prediction, genus = genus_prediction) %>%
  merge(viral %>%
          mutate(virus_short = str_remove(virus, "\\|\\|.*")), all.y = T) %>%
  distinct(sample, virus, v_realm = realm, v_kingdom = kingdom, v_phylum = phylum, v_class = class, v_order = order, v_family = family, v_genus = genus) %>%
  mutate(v_id = paste0(v_realm, v_kingdom, v_phylum, v_class, v_order, v_family, v_genus, virus)) %>%
  merge(viral)

# COMPLETENESS
file_list <- paste0(directory, "FFT_HiC_placebo_2/output/unified/checkv_full/", subjects, "/quality_summary.tsv") %>% 
  map( ~ read_tsv(., col_names = T, show_col_types = F)) 
file_list <- map2(file_list, subjects, ~.x) %>%
  bind_rows() %>%
  mutate(virus = contig_id,
         provirus = case_when(provirus == "Yes" ~ T,
                              provirus == "No" ~ F)) %>%
  select(virus, completeness, contamination)
viral <- merge(viral, file_list, all.x = T) %>%
  filter(!is.na(completeness))

# DGR
file_list <- paste0(directory, "Linux_output/output/dgr/", subjects, "/all/All_RT_1k_DGR_target_detection_filtered.tsv") %>% 
  map( ~ read_tsv(., col_names = T, show_col_types = F)) 
file_list <- map2(file_list, subjects, ~.x) %>%
  bind_rows() %>%
  mutate(virus = str_remove(Target, "_[:digit:]*$")) %>%
  select(virus) 
viral <- viral %>%
  mutate(dgr = case_when(virus %in% file_list$virus ~ T,
                         TRUE ~ F))

# QC
viral %>%
  distinct(virus, completeness) %>%
  mutate(in_vlp = virus %in% viral$virus[viral$type == "VLP"]) %>%
  ggplot(aes(x = completeness)) +
  geom_density() +
  geom_vline(xintercept = 90) +
  labs(x = "Completeness viral genome",
       y = "Density") +
  xlim(0, 100) +
  facet_wrap(~ in_vlp)
viral %>%
  distinct(virus, type, contamination) %>%
  mutate(in_vlp = virus %in% viral$virus[viral$type == "VLP"]) %>%
  ggplot(aes(x = contamination)) +
  geom_density() +
  geom_vline(xintercept = 5) +
  labs(x = "Contamination viral genome",
       y = "Density") +
  xlim(0, 100) +
  facet_wrap(~ in_vlp)
viral %>%
  mutate(in_vlp = virus %in% viral$virus[viral$type == "VLP"]) %>%
  ggplot(aes(x = breadth)) +
  geom_density() +
  geom_vline(xintercept = 0.5) +
  labs(x = "Breadth",
       y = "Density") +
  xlim(0, 1) +
  facet_wrap(~ in_vlp)

viral <- viral %>%
  mutate(timepoint = factor(str_remove(sample, ".*_"), 
                            levels = c("-7", "0", "2", "4", "7", "14", "28")),
         subject = str_remove(sample, "_.*")) %>%
  filter(completeness >= 90,
         contamination < 5,
         breadth >= 0.5,
         !is.na(v_phylum)) %>% 
  select(-completeness, -contamination, -breadth)
viral <- viral %>%
  filter(virus %in% viral$virus[viral$type == "VLP"]) %>%
  group_by(sample) %>%
  mutate(rel_coverage = coverage / sum(coverage)) %>%
  ungroup() 

write.table(viral, "C:/Phd_projects/pimms_v5/viral.csv", row.names = F, quote = F, sep = "\t")
  
# GENES ########################################################################
# ANNOTATION
file_list <- paste0(directory, "FFT_HiC_placebo_2/output/unified/pharokka/", subjects, "/pharokka_cds_final_merged_output.tsv") %>% 
  map( ~ read_tsv(., col_names = T, show_col_types = F)) 
genes <- map2(file_list, subjects, ~.x) %>%
  bind_rows() %>%
  mutate(virus = contig,
         cds = str_remove(gene, ".*CDS_0*"),
         id = paste0(virus, "_", cds),
         source = "pharokka") %>%
  select(virus, cds, id, start, stop, category, annot, source) %>%
  filter(virus %in% viral$virus)

file_list <- read_tsv(paste0(directory, "Linux_output/output/phold/phold_out/phold_per_cds_predictions.tsv"), col_names = T, show_col_types = F) %>%
  mutate(virus = paste0(str_remove(cds_id, "l_.*"), "l"),
         cds = str_remove(cds_id, ".*l_"),
         p_annot = product,
         p_category = `function`) %>%
  select(virus, cds, p_category, p_annot)
genes <- merge(genes, file_list, all.x = T) %>%
  rowwise() %>%
  mutate(annot = case_when(annot == "hypothetical protein" & !is.na(p_annot) ~ p_annot,
                           TRUE ~ annot),
         category = case_when(category == "unknown function" & !is.na(p_category) ~ p_category,
                              TRUE ~ category),
         source = case_when(annot == "hypothetical protein" & !is.na(p_annot) ~ "phold",
                            TRUE ~ source)) %>%
  ungroup() %>%
  select(-p_category, -p_annot)

# DGRS
file_list <- paste0(directory, "Linux_output/output/dgr/", subjects, "/all/All_RT_1k_DGR_target_detection_filtered.tsv") %>% 
  map( ~ read_tsv(., col_names = T, show_col_types = F)) 
genes <- map2(file_list, subjects, ~.x) %>%
  bind_rows() %>%
  mutate(virus = str_remove(Target, "_[:digit:]*$"),
         cds = str_extract(Target, "[:digit:]*$"), 4, pad = "0",
         id = paste0(virus, "_", cds),
         target = `Target type`,
         vr = str_remove(`## Candidate DGR code`, "all:"),
         vr_start = `VR start`,
         vr_stop = `VR end`,
         vr_position = `VR position within Target`) %>%
  select(virus, cds, id, target, vr, vr_start, vr_stop, vr_position) %>%
  mutate(dgr_target = T) %>%
  merge(genes, all.y = T) %>%
  replace_na(list(dgr_target = F))

file_list <- paste0(directory, "Linux_output/output/dgr/", subjects, "/all/List_RT.tsv") %>% 
  map( ~ read_tsv(., col_names = T, show_col_types = F)) 
genes <- map2(file_list, subjects, ~.x) %>%
  bind_rows() %>%
  mutate(vr = `Gene ID`,
         rt_clade = `DGR Hit`) %>%
  select(vr, rt_clade) %>%
  merge(genes, all.y = T)

genes <- genes %>%
  tidyr::crossing(sample = samples) %>%
  mutate(subject = str_remove(sample, "_.*"),
         timepoint = str_remove(sample, "M0.._")) %>%
  filter(str_extract(virus, "M0..") == subject) %>%
  mutate(cds = as.integer(cds))

# DGR TARGET RE-ANNOTATION PHOLD
# tmp <- genes %>%
#   filter(dgr_target == T,
#          virus %in% hic$virus) %>%
#   mutate(id = paste0(virus, "_", cds)) %>%
#   distinct(id)
# con <- file("//wsl.localhost/Ubuntu/home/anne/pimms_v5/output/pfam/dgr_target_ids.txt", open = "wb")
# writeLines(tmp$id, con, sep = "\n")
# close(con)

# genes <- read_delim(paste0(directory, "Linux_output/output/phold/phold_out/phold_per_cds_predictions.tsv"), delim = "\t", escape_double = F, trim_ws = T, show_col_types = F) %>%
#   mutate(virus = paste0(str_remove(cds_id, "l_.*"), "l"),
#          cds = str_remove(cds_id, ".*l_")) %>%
#   select(virus, cds, category_phold = `function`, annot_phold = product) %>%
#   merge(genes, all.y = T) %>%
#   rowwise() %>%
#   mutate(annot = case_when(annot == "hypothetical protein" & !is.na(annot_phold) & annot_phold != "hypothetical protein" ~ annot_phold,
#                            TRUE ~ annot),
#          category = case_when(category == "unknown function" & !is.na(category_phold) & category_phold != "unknown function" ~ category_phold,
#                               TRUE ~ category)) %>%
#   ungroup() %>%
#   select(-annot_phold, category_phold)

# DIVERSITY WGS
file_list <- paste0(directory, "FFT_HiC_placebo_2/output/WGS/instrain_viral/instrain/", samples, "/output/", samples, "_gene_info.tsv") %>%
  map( ~ read_tsv(., col_names = T, show_col_types = F))
tmp <- map2(file_list, samples, ~.x %>% mutate(sample = .y)) %>%
  bind_rows() %>%
  select(sample, virus = scaffold, cds = gene, coverage, nucl_diversity, pnps = pNpS_variants, S = SNV_S_count, N = SNV_N_count) %>%
  mutate(cds = str_remove(cds, ".*l_"),
         type = "Bulk")

# DIVERSITY VLP
file_list <- paste0(directory, "FFT_HiC_placebo_2/output/VLP/instrain_viral/instrain/", samples_vlp, "/output/", samples_vlp, "_gene_info.tsv") %>%
  map( ~ read_tsv(., col_names = T, show_col_types = F))
genes <- map2(file_list, samples_vlp, ~.x %>% mutate(sample = .y)) %>%
  bind_rows() %>%
  select(sample, virus = scaffold, cds = gene, coverage, nucl_diversity, pnps = pNpS_variants, S = SNV_S_count, N = SNV_N_count) %>%
  mutate(cds = str_remove(cds, ".*l_"),
         type = "VLP") %>%
  rbind(tmp) %>%
  merge(genes) %>%
  filter(paste0(type, sample, virus) %in% paste0(type, sample, virus))

write.table(genes, "C:/Phd_projects/pimms_v5/genes.csv", row.names = F, quote = F, sep = "\t")

# BACTERIAL ####################################################################
# BINS >75% COMPLETE >50% BREADTH
# BACTERIAL CONTIGS
file_list <- paste0(directory, "FFT_HiC_placebo_2/output/WGS/instrain_bacteria/", samples, "/output/", samples, "_genome_info.tsv") %>% 
  map( ~ read_delim(., delim = "\t", escape_double = F, trim_ws = T, show_col_types = F, col_names = T))
bacterial <- map2(file_list, samples, ~.x %>% mutate(sample = .y)) %>%
  bind_rows() %>%
  mutate(bin = str_remove(genome, ".fa")) %>%
  select(sample, bin, length, breadth, coverage, nucl_diversity)

# COMPLETENESS & GC
file_list <- paste0(directory, "FFT_HiC_placebo_2/output/unified/checkm/", subjects, "/quality_report.tsv") %>% 
  map( ~ read_tsv(., col_names = T, show_col_types = F))
file_list <- map2(file_list, subjects, ~.x) %>%
  bind_rows() %>%
  select(bin = Name, completeness = Completeness, contamination = Contamination, gc = GC_Content)
bacterial <- merge(bacterial, file_list, all.x = T) %>%
  filter(!is.na(completeness))

# ANNOTATION
file_list <- paste0(directory, "FFT_HiC_placebo_2/output/unified/gtdbtk/", subjects, "/classify/gtdbtk.bac120.summary.tsv") %>%
  map( ~ read_tsv(., col_names = T, show_col_types = F, col_select = c("user_genome", "classification")))
file_list <- map2(file_list, subjects, ~.x) %>%
  bind_rows() %>%
  mutate(bin = user_genome,
         b_phylum = str_extract(classification, "(?<=p__)[^;]+"),
         b_class = str_extract(classification, "(?<=c__)[^;]+"),
         b_order = str_extract(classification, "(?<=o__)[^;]+"),
         b_family = str_extract(classification, "(?<=f__)[^;]+"),
         b_genus = str_extract(classification, "(?<=g__)[^;]+"),
         species = str_extract(classification, "(?<=s__)[^;]+"),
         b_id = classification) %>%
  select(bin, species, b_genus, b_family, b_order, b_class, b_phylum, b_id)
bacterial <- merge(bacterial, file_list)

# QC
bacterial %>%
  ggplot(aes(x = completeness)) +
  geom_density() +
  geom_vline(xintercept = 75) +
  labs(x = "Completeness bacterial bin",
       y = "Density") +
  xlim(0, 100)
bacterial %>%
  ggplot(aes(x = contamination)) +
  geom_density() +
  geom_vline(xintercept = 5) +
  labs(x = "Contamination bacterial bin",
       y = "Density") +
  xlim(0, 100)
bacterial %>%
  ggplot(aes(x = breadth)) +
  geom_density() +
  geom_vline(xintercept = 0.5) +
  labs(x = "Breadth bacterial bin",
       y = "Density") +
  xlim(0, 1)

bacterial <- bacterial %>%
  mutate(timepoint = factor(str_remove(sample, ".*_"), levels = c("-7", "0", "2", "4", "7", "14", "28")),
         subject = str_remove(sample, "_.*")) %>%
  filter(completeness >= 75,
         contamination < 5,
         breadth >= 0.5) %>%
  select(-completeness, -breadth, -completeness, -contamination) %>%
  group_by(sample) %>%
  mutate(rel_coverage = coverage / sum(coverage)) %>%
  ungroup()

write.table(bacterial, "C:/Phd_projects/pimms_v5/bacterial.csv", row.names = F, quote = F, sep = "\t")

# SUPP 1: MICROBIOME COMPOSITION ###############################################
bacterial %>%
  distinct(subject, species) %>%
  nrow()
viral %>%
  distinct(virus) %>%
  nrow()

p1 <- bacterial %>%
  count(subject, timepoint) %>%
  mutate(timepoint = as.integer(case_when(timepoint == "0" ~ "-1",
                                          TRUE ~ as.character(timepoint)))) %>%
  ggplot(aes(x = timepoint, y = n, shape = subject)) +
  geom_vline(xintercept = 0, color = "grey") +
  geom_point() +
  geom_line() +
  ylim(0, 300) +
  scale_x_continuous(limits = c(-7, 28), breaks = c(-7, -1, 2, 4, 7, 14, 28)) +
  labs(x = "Timepoint",
       y = "Bacterial species",
       shape = "Subject") +
  theme(legend.position = "none") 

bray_b <- bacterial %>%
  select(sample, b_id, rel_coverage) %>%
  pivot_wider(names_from = b_id, values_from = rel_coverage, values_fill = list(rel_coverage = 0)) %>%
  as.data.frame()
rownames(bray_b) <- bray_b$sample
bray_b <- bray_b %>%
  select(-sample) %>%
  as.matrix() 
meta <- row.names(bray_b) %>%
  as.data.frame() %>%
  mutate(label = case_when(str_detect(`.`, "_-7|_0|_14|_28") ~ "pre and post",
                           TRUE ~ "immediatly post"),
         subject = factor(str_remove(`.`, "_.*")))
bray_b <- vegdist(bray_b, method = "bray")
set.seed(666)
permutest(betadisper(bray_b, meta$label), permutations = 999)
set.seed(666)
adonis <- adonis2(bray_b ~ label + subject, dat = meta, permutations = how(blocks = meta$subject, nperm = 999), by = "margin")
adonis
r2 <- adonis$R2[1]
p <- adonis$`Pr(>F)`[1]
bray_b <- cmdscale(bray_b, eig = T, k = 2)
var_b <- 100 * bray_b$eig[1:2] / sum(bray_b$eig[bray_b$eig > 0])
coords_b <- bray_b$points
bray_b <- as.data.frame(bray_b$points)
bray_b <- bray_b %>%
  mutate(sample = row.names(bray_b),
         subject = str_remove(sample, "_.*"),
         timepoint = str_remove(sample, "M0.._"),
         timepoint = as.integer(case_when(timepoint == "0" ~ "-1",
                                          TRUE ~ timepoint)))
p2 <- bray_b %>%
  ggplot(aes(x = V1, y = V2, shape = subject, label = timepoint)) +
  geom_point() +
  geom_text_repel(seed = 666, color = "black", min.segment.length = unit(0, "lines"), size = 2, max.overlaps = 14, segment.size = 0.2) +
  labs(x = paste0("Axis 1 (", round(var_b[1], 1), "%)"),
       y = paste0("Axis 2 (", round(var_b[2], 1), "%)"),
       shape = "Subject") +
  xlim(-0.6, 0.6) +
  ylim(-0.6, 0.6) +
  coord_fixed(ratio = 1) +
  theme(legend.position = "none") +
  annotate("text", x = -0.6, y = 0.5, hjust = 0, label = paste0("R² = ", round(r2, 2), "\np = ", format.pval(p, eps = 0.001, digits = 2)))

p3 <- viral %>%
  count(type, subject, timepoint) %>%
  mutate(timepoint = as.integer(case_when(timepoint == "0" ~ "-1",
                                          TRUE ~ as.character(timepoint))),
         type = factor(type,
                       levels = c("Bulk", "VLP"))) %>%
  ggplot(aes(x = timepoint, y = n, group = interaction(subject, type))) +
  geom_vline(xintercept = 0, color = "grey") +
  geom_line() +
  geom_point(aes(fill = type, shape = subject)) +
  scale_shape_manual(values = c(21, 24)) +
  scale_fill_manual(values = c("VLP" = "white", "Bulk" = "black")) +
  ylim(0, 300) +
  scale_x_continuous(limits = c(-7, 28), breaks = c(-7, -1, 2, 4, 7, 14, 28)) +
  labs(x = "Timepoint",
       y = "Viral species",
       shape = "Participant",
       fill = "Sequencing fraction") +
  guides(shape = guide_legend(override.aes = list(fill = "black")), fill = guide_legend(override.aes = list(shape = 21)))

tmp <- bacterial %>%
  count(subject, timepoint) %>%
  mutate(timepoint = as.integer(case_when(timepoint == "0" ~ "-1",
                                          TRUE ~ as.character(timepoint))),
         type = "bacterial") %>%
  rbind(viral %>%
          count(type, subject, timepoint) %>%
          mutate(timepoint = as.integer(case_when(timepoint == "0" ~ "-1",
                                                  TRUE ~ as.character(timepoint))))) %>% 
  pivot_wider(names_from = type, values_from = n) 
cor.test(tmp$bacterial, tmp$Bulk, method = "spearman")
cor.test(tmp$bacterial, tmp$VLP, method = "spearman")
cor.test(tmp$Bulk, tmp$VLP, method = "spearman")

viral_cluster <- read_table(paste0(directory, "Linux_output/output/vclust/all_species.tsv")) %>%
  select(virus = object, cluster)
bray_v <- viral %>%
  mutate(id = paste0(type, "::", sample)) %>%
  merge(viral_cluster, all.x = T) %>%
  group_by(id, cluster) %>%
  mutate(rel_coverage = sum(rel_coverage)) %>%
  ungroup() %>%
  distinct(id, cluster, rel_coverage) %>%
  pivot_wider(names_from = cluster, values_from = rel_coverage, values_fill = list(rel_coverage = 0)) %>%
  as.data.frame()
rownames(bray_v) <- bray_v$id
bray_v <- bray_v %>%
  select(-id) %>%
  as.matrix() 
meta <- row.names(bray_v) %>%
  as.data.frame() %>%
  setNames("id") %>%
  mutate(type = str_remove(id, "::.*"),
         sample = str_remove(id, ".*:"),
         label = case_when(str_detect(sample, "_-7|_0|_14|_28") ~ "pre and post",
                           TRUE ~ "immediatly post"),
         subject = factor(str_remove(sample, "_.*")))
bray_v <- vegdist(bray_v, method = "bray")
keep <- meta$type == "Bulk"
bray_bulk <- as.dist(as.matrix(bray_v)[keep, keep])
set.seed(666)
permutest(betadisper(bray_bulk, meta$label[keep]), permutations = 999)
set.seed(666)
adonis <- adonis2(bray_bulk ~ label + subject, data = meta[keep, ], permutations = how(blocks = meta$subject[keep], nperm = 999), by = "margin")
adonis
r2 <- adonis$R2[1]
p <- adonis$`Pr(>F)`[1]
bray_v <- cmdscale(bray_v, eig = T, k = 2)
var_v <- 100 * bray_v$eig[1:2] / sum(bray_v$eig[bray_v$eig > 0])
coords_wgs <- bray_v$points
bray_v <- as.data.frame(bray_v$points) 
bray_v$id <- rownames(bray_v)
bray_v <- bray_v %>%
  mutate(type = str_remove(id, "::.*"),
         sample = str_remove(id, ".*:"),
         subject = str_remove(sample, "_.*"),
         timepoint = str_remove(sample, "M0.._"),
         timepoint = as.integer(case_when(timepoint == "0" ~ "-1",
                                          TRUE ~ timepoint)))
p4 <- bray_v %>%
  ggplot(aes(x = V1, y = V2, shape = subject, label = timepoint, fill = type)) +
  geom_text_repel(seed = 666, color = "black", min.segment.length = unit(0, "lines"), size = 2, max.overlaps = 14, segment.size = 0.2) +
  geom_point() +
  labs(x = paste0("Axis 1 (", round(var_v[1], 1), "%)"),
       y = paste0("Axis 2 (", round(var_v[2], 1), "%)"),
       shape = "Participant",
       fill = "Sequencing fraction") +
  xlim(-0.6, 0.6) +
  ylim(-0.6, 0.6) +
  coord_fixed(ratio = 1) +
  scale_shape_manual(values = c(21, 24)) +
  scale_fill_manual(values = c("VLP" = "white", "Bulk" = "black")) +
  guides(shape = guide_legend(override.aes = list(fill = "black")), fill = guide_legend(override.aes = list(shape = 21))) +
  annotate("text", x = -0.6, y = 0.5, hjust = 0, label = paste0("R² = ", round(r2, 2), "\np = ", format.pval(p, eps = 0.001, digits = 2)))

p1 + p2 + p3 + p4 +
  plot_layout(design = c("AB\nCD"), guides = "collect") +
  plot_annotation(tag_levels = "a") 
ggsave("C:/Phd_projects/pimms_v5/supp_fig1.jpeg", width = 180, height = 180, units = "mm")
ggsave("C:/Phd_projects/pimms_v5/supp_fig1.pdf", width = 180, height = 180, units = "mm")

rm(adonis, bray_b, bray_v, coords_b, coords_wgs, meta, tmp, viral_cluster, bray_bulk, keep, p, r2, var_b, var_v)

# HOST INTERACTIONS ############################################################
# GET DATA
eval <- data.frame(sample = samples, cutoff = NA, precision = NA, recall = NA)
dat <- vector("list", length(samples))
names(dat) <- samples

for (sample in samples) {
  # GET STB
  bins <- read_delim(paste0(directory, "FFT_HiC_placebo_2/output/unified/bacteria/", str_remove(sample, "_.*$"), ".stb"), delim = "\t", escape_double = F, trim_ws = T, show_col_types = F, col_names = F) %>%
    mutate(contig = X1,
           bin = str_remove(X2, ".fa"),
           same = T,
           sample = !!sample) %>%
    select(-X1, -X2) %>%
    filter(paste0(sample, bin) %in% paste0(bacterial$sample, bacterial$bin)) %>%
    as.data.table()
  
  # CONTACTS
  dat[[sample]] <- read_table(paste0(directory, "FFT_HiC_placebo_HiC/output/normalized/", str_split(sample, "_")[[1]][1], "/", str_split(sample, "_")[[1]][2], "/normalized_contacts.tsv"), show_col_types = F, col_names = T) %>%
    filter(contig_i %in% bins$contig,
           contig_j %in% bins$contig)
  
  dat[[sample]] <- dat[[sample]] %>%
    distinct(normalized_contact, .keep_all = T) %>%
    select(contig1 = contig_i, contig2 = contig_j, normalized_contact) %>%
    as.data.table()
  
  dat[[sample]][bins, bin1 := i.bin, on = .(contig1 = contig)][bins, bin2 := i.bin, on = .(contig2 = contig)]
  dat[[sample]] <- rbind(dat[[sample]][!is.na(bin2), .(contig = contig1, partner_contig = contig2, bin = bin2, normalized_contact)],
                         dat[[sample]][!is.na(bin1), .(contig = contig2, partner_contig = contig1, bin = bin1, normalized_contact)])
  agg <- dat[[sample]][, .(contact   = sum(normalized_contact), n_contig  = uniqueN(partner_contig)), by = .(contig, bin)]
  grid <- CJ(contig = unique(bins$contig), bin = unique(bins$bin))
  grid[bins, same := i.same, on = .(contig, bin)]
  grid[, same := !is.na(same)]
  dat[[sample]] <- merge(grid, agg, by = c("contig", "bin"), all.x = T) %>%
    replace_na(list(contact = 0, n_contig = 0)) %>%
    mutate(sample = !!sample) 
  
  # CUTOFF BASED ON CONTACTS WITH 95% PRECISION & AT LEAST CONTACTS WITH THREE CONTIGS
  eval$cutoff[eval$sample == sample] <- dat[[sample]] %>%
    filter(n_contig >= 3) %>%
    arrange(desc(contact)) %>%
    mutate(precision = cumsum(same == T) /  (cumsum(same == T) + cumsum(same == F))) %>% 
    filter(precision >= 0.95) %>% 
    slice_tail(n = 1) %>%
    pull(contact)
  
  dat[[sample]] <- dat[[sample]] %>%
    rowwise() %>%
    mutate(pred = contact >= eval$cutoff[eval$sample == sample] & n_contig >= 3) %>%
    ungroup()
  
  eval$precision[eval$sample == sample] <- dat[[sample]] %>%
    summarize(precision = sum(pred == T & same == T) / (sum(pred == T & same == T) + sum(pred == T & same == F))) %>%
    pull(precision)
  eval$recall[eval$sample == sample] <- dat[[sample]] %>%
    summarize(recall = sum(pred == T & same == T) / (sum(pred == T & same == T) + sum(pred == F & same == T))) %>%
    pull(recall)
}

dat <- do.call("rbind", dat) 
caret::confusionMatrix(data = factor(dat$pred, levels = c("TRUE", "FALSE")), reference = factor(dat$same, levels = c("TRUE", "FALSE")), positive = "TRUE", mode = "everything")
eval$sample <- str_replace(eval$sample, " ", "_")

# USE CUTOFFS
hic <- vector("list", length(samples))
names(hic) <- samples

for (sample in samples) {
  # GET STB
  bins <- read_delim(paste0(directory, "FFT_HiC_placebo_2/output/unified/bacteria/", str_remove(sample, "_.*$"), ".stb"), delim = "\t", escape_double = F, trim_ws = T, show_col_types = F, col_names = F) %>%
    mutate(contig = X1,
           bin = str_remove(X2, ".fa"),
           sample = !!sample) %>%
    select(-X1, -X2) %>%
    filter(paste0(sample, bin) %in% paste0(bacterial$sample, bacterial$bin)) %>%
    as.data.table()
  
  # CONTACTS
  hic[[sample]] <- read_table(paste0(directory, "FFT_HiC_placebo_HiC/output/normalized/", str_split(sample, "_")[[1]][1], "/", str_split(sample, "_")[[1]][2], "/normalized_contacts.tsv"), show_col_types = F, col_names = T) %>%
    mutate(virus = case_when(paste0(sample, contig_i) %in% paste0(viral$sample, viral$virus) ~ contig_i,
                             paste0(sample, contig_j) %in% paste0(viral$sample, viral$virus) ~ contig_j),
           contig = case_when(contig_i %in% bins$contig ~ contig_i,
                              contig_j %in% bins$contig ~ contig_j)) %>%
    filter(!is.na(virus),
           !is.na(contig)) %>%
    merge(bins) %>%
    group_by(virus, bin) %>%
    summarise(contact = sum(normalized_contact),
              n_contigs = n_distinct(contig)) %>%
    ungroup() %>%
    mutate(sample = !!sample) 
  
  # USE CUTOFF
  hic[[sample]] <- hic[[sample]] %>%
    rowwise() %>%
    mutate(pred = contact > eval$cutoff[eval$sample == sample] & n_contigs >= 3) %>%
    ungroup()
}

hic <- do.call("rbind", hic) %>%
  filter(pred == T) %>%
  select(-pred) %>%
  mutate(subject = str_remove(sample, "_.*"),
         timepoint = factor(str_remove(sample, "M0.._"),
                            levels = c("-7", "0", "2", "4", "7", "14", "28"))) %>%
  merge(bacterial %>%
          distinct(bin, b_id, b_phylum, b_class, b_order, b_family, b_genus, species), all.x = T) %>%
  merge(viral %>%
          distinct(virus, v_id, v_phylum, v_class, v_order, v_family, v_genus), all.x = T)

rm(sample, bins, grid, agg)

# FIGURE 1: WOW LOOK AT MY HIC DATA ############################################
p1 <- image_read_pdf("C:/Phd_projects/pimms_v5/hic_fig_a.pdf", density = 1200)
p1 <- wrap_elements(full = rasterGrob(as.raster(p1)))

p2 <- image_read_pdf("C:/Phd_projects/pimms_v5/hic_fig_b.pdf", density = 1200)
p2 <- wrap_elements(full = rasterGrob(as.raster(p2)))

p3 <- dat %>%
  mutate(same = case_when(same ~ "Intra-bin",
                          TRUE ~ "Inter-bin")) %>%
  ggplot(aes(x = n_contig, group = same, linetype = same)) +
  geom_density(alpha = 0.5) +
  scale_linetype_manual(values = c("Inter-bin" = 2, "Intra-bin" = 1), labels = ~ gsub("bin", "bin\n", .x)) + 
  geom_vline(xintercept = 3) +
  labs(x = "Contact breadth (pseudo-log scale)",       
       y = "Density",       
       linetype = "Pair") +
  guides(linetype = guide_legend(nrow = 2)) +
  theme(axis.text.y = element_blank(), 
        axis.ticks.y = element_blank()) +
  scale_x_continuous(trans = pseudo_log_trans(base = 10), breaks = c(0, 10, 100, 1000), labels = c(0, 10, 100, 1000))
dat %>%
  group_by(same) %>% 
  summarize(median = median(n_contig),
            iqr = IQR(n_contig))
dat %>%
  nrow()
dat %>%
  group_by(same) %>% 
  summarise(x = 1 - mean(n_contig >= 3))

p4 <- dat %>%
  mutate(same = case_when(same ~ "Intra-bin",
                          TRUE ~ "Inter-bin")) %>%
  ggplot(aes(x = contact, group = same, linetype = same)) +
  geom_density() +
  scale_linetype_manual(values = c("Inter-bin" = 2, "Intra-bin" = 1), labels = ~ gsub("bin", "bin\n", .x)) +  
  labs(x = "Contact intensity (pseudo-log scale)",
       y = "Density", 
       linetype = "Pair") +
  guides(linetype = guide_legend(nrow = 2)) +
  theme(axis.text.y = element_blank(), 
        axis.ticks.y = element_blank()) +
  scale_x_continuous(trans = pseudo_log_trans(base = 10), breaks = c(0, 1e2, 1e4, 1e6, 1e8), labels = c(0, 1e2, 1e4, 1e6, 1e8))
dat %>%
  group_by(same) %>% 
  summarize(median = median(contact),
            iqr = IQR(contact))

# DOUBLE CHECK HOST INTERACTIONS
# tmp <- hic %>%
#   distinct(sample, virus) %>%
#   arrange(sample, virus)
# con <- file("//wsl.localhost/Ubuntu/home/anne/pimms_v5/output/hic_coordinates/hic_viruses.tsv",
#             open = "wb")
# write.table(tmp, con, sep = "\t", quote = FALSE, row.names = FALSE, eol = "\n")
# close(con)

file_list <- paste0(directory, "FFT_HiC_placebo_2/output/unified/bacteria/", subjects, ".stb") %>% 
  map( ~ read_delim(., delim = "\t", escape_double = F, trim_ws = T, show_col_types = F, col_names = F))
bins <- map2(file_list, subjects, ~.x %>% mutate(subject = .y)) %>%
  bind_rows() %>%
  mutate(contig = X1,
         bin = str_remove(X2, ".fa")) %>%
  select(-X1, -X2) %>%
  filter(bin %in% hic$bin) %>%
  as.data.table()
coords <- read_delim(paste0(directory, "Linux_output/output/hic_coordinates/all_inter_contig_contacts.tsv"), delim = "\t", show_col_types = F) %>%
  select(sample, virus, contig = partner_contig, position = target_pos) %>%
  merge(bins) %>%
  merge(bacterial %>%
          distinct(bin, species)) %>%
  filter(paste0(sample, virus, bin) %in% paste0(hic$sample, hic$virus, hic$bin)) %>%
  merge(viral %>%
          distinct(virus, length))

# make_plot <- function(v) {
#   d <- coords %>% filter(virus == v)
#   L <- d$length[1]
#   ggplot(d, aes(x = position, fill = bin)) +
#     geom_histogram(binwidth = 500, position = "identity", alpha = 0.5) +
#     facet_grid(~ sample) +
#     labs(x = "Position viral genome",
#          y = "Count",
#          fill = "Host bin",
#          title = v) +
#     xlim(0, L)
#}
# tmp <- hic %>%
#   distinct(virus)
# pwalk(tmp, function(virus) print(make_plot(virus)))

keep_status <- tibble::tribble(~ virus, ~ status,
                               "k141_19749_M082_2||full", "Removed virus",
                               "k141_52855_M082_0||full", "Removed virus",
                               "k141_36406_M069_2||full", "Kept virus",
                               "k141_194619_M069_0||full", "Kept virus")
all_species <- coords %>%
  filter(virus %in% keep_status$virus, !is.na(species)) %>%
  distinct(species) %>%
  arrange(species) %>%
  pull(species)
plot_df <- keep_status %>%
  left_join(coords, by = "virus") %>%
  mutate(species = factor(species, levels = all_species),
         virus  = factor(virus, levels = keep_status$virus))
range_df <- plot_df %>%
  distinct(virus, length) %>%
  group_by(virus) %>%
  reframe(position = c(0, unique(length)))
status_labs <- ggplot2::as_labeller(setNames(keep_status$status, keep_status$virus))
p5 <- ggplot(plot_df, aes(position, fill = species)) +
  geom_histogram(binwidth = 500, position = position_stack(reverse = T)) +
  geom_blank(data = range_df, aes(position), inherit.aes = F) +
  scale_fill_discrete_sequential(palette = "YlOrBr", drop = F, labels = ~ gsub(" ", "\n", .x)) +
  facet_wrap(~ virus, ncol = 1, scales = "free", labeller = status_labs) +
  labs(x = "Position viral genome", 
       y = "Contacts", 
       fill = "Bin annotation") +
  theme(axis.text = element_blank(),
        axis.ticks = element_blank(),
        legend.text = element_text(face = "italic")) +
  guides(fill = guide_legend(nrow = 2)) +
  geom_blank(data = range_df, aes(position), inherit.aes = F) +
  scale_fill_discrete_sequential(palette = "YlOrBr", drop = F, labels = ~ gsub(" ", "\n", .x)) +
  facet_wrap(~ virus, ncol = 1, scales = "free", labeller = status_labs) +
  labs(x = "Position viral genome", 
       y = "Contacts", 
       fill = "Bin annotation") +
  theme(axis.text = element_blank(),
        axis.ticks = element_blank(),
        legend.text = element_text(face = "italic")) +
  guides(fill = guide_legend(nrow = 2)) 

p1 + p2 + p3 + p4 + p5 +
  plot_layout(design = "AAABB\nCCEEE\nDDEEE", guides = "collect") +
  plot_annotation(tag_levels = "a")
ggsave("C:/Phd_projects/pimms_v5/fig1.jpeg", width = 180, height = 210, units = "mm")
ggsave("C:/Phd_projects/pimms_v5/fig1.pdf", width = 180, height = 210, units = "mm")

s1 <- dat %>%
  merge(eval %>%
          select(sample, cutoff)) %>%
  mutate(same = case_when(same ~ "Intra-bin",
                          TRUE ~ "Inter-bin"),
         sample = str_replace(sample, "_0", "_-1"),
         sample = str_replace(sample, "_", " "),
         sample = factor(sample,
                         levels = c("M069 -7", "M069 -1", "M069 2", "M069 4", "M069 7", "M069 14", "M069 28",
                                    "M082 -7", "M082 -1", "M082 2", "M082 4", "M082 7", "M082 14", "M082 28"))) %>%
  ggplot(aes(x = contact, group = same, linetype = same)) +
  geom_density() +
  geom_vline(aes(xintercept = cutoff)) +
  scale_linetype_manual(values = c("Inter-bin" = 2, "Intra-bin" = 1), labels = ~ gsub("bin", "bin\n", .x)) +  
  labs(x = "Contact intensity (pseudo-log scale)",
       y = "Density", 
       linetype = "Pair") +
  guides(linetype = guide_legend(nrow = 2)) +
  theme(axis.text.y = element_blank(), 
        axis.ticks.y = element_blank()) +
  facet_manual(~ sample, design = "ABCD\nEFG#\nHIJK\nLMN#") +
  scale_x_continuous(trans = pseudo_log_trans(base = 10), breaks = c(0, 1e2, 1e4, 1e6, 1e8), labels = c(0, 1e2, 1e4, 1e6, 1e8))

dat %>%
  group_by(sample) %>%
  count()

s1
ggsave("C:/Phd_projects/pimms_v5/supp_fig2.jpeg", width = 180, height = 180, units = "mm")
ggsave("C:/Phd_projects/pimms_v5/supp_fig2.pdf", width = 180, height = 180, units = "mm")

hic %>%
  nrow()
hic %>%
  distinct(virus) %>%
  nrow()
hic %>%
  distinct(bin) %>%
  nrow()
hic <- hic %>%
  filter(virus %nin% c("k141_70424_M082_7||full",
                       "k141_52855_M082_0||full",
                       "k141_485103_M069_-7||full",
                       "k141_37721_M069_2||full",
                       "k141_326571_M082_14||full",
                       "k141_24535_M069_2||full",
                       "k141_22220_M069_28||full",
                       "k141_19749_M082_2||full",
                       "k141_46425_M069_28||full"))
write.table(hic, "C:/Phd_projects/pimms_v5/hic.csv", row.names = F, quote = F, sep = "\t")

hic %>%
  nrow()
hic %>%
  distinct(virus) %>%
  nrow()
hic %>%
  distinct(bin) %>%
  nrow()

rm(status_labs, coords, dat, bins, keep_status, plot_df, range_df, all_species, agg, grid)

# FIGURE 2: PHAGE HOST RANGES ##################################################
p1 <- hic %>%
  distinct(subject, virus, bin) %>%
  count(subject, virus) %>%
  ggplot(aes(x = n)) +
  geom_bar() +
  labs(x = "Number of infected bacterial species",
       y = "Phage species") +
  ylim(0, 100) +
  scale_x_continuous(breaks = c(1, 2, 3, 4, 5)) 

p2 <- hic %>%
  filter(str_detect(v_genus, "novel_genus", negate = T) | virus == "k141_124808_M082_4||full" | virus == "k141_70012_M082_2||full",
         v_genus != "Lagaffevirus") %>%
  mutate(timepoint = factor(case_when(timepoint == 0 ~ "-1",
                                      TRUE ~ as.character(timepoint)),
                            levels = c("-7", "-1", "2", "4", "7", "14", "28")),
         species = case_when(species == "Acidaminococcus intestini" ~ "Acidaminococcus\nintestini",
                             species == "Alistipes putredinis" ~ "Alistipes\nputredinis",
                             species == "Phocaeicola vulgatus" ~ "Phocaeicola\nvulgatus",
                             species == "Mediterraneibacter torques" ~ "Mediterraneibacter\ntorques",
                             species == "Enterocloster sp000431375" ~ "Enterocloster\nsp000431375",
                             TRUE ~ species)) %>%
  add_count(virus, species) %>%
  mutate(n = factor(n, levels = 1:7)) %>%
  ggplot(aes(x = timepoint, y = species, fill = n)) +
  geom_tile(color = "black") +
  facet_wrap(~ v_genus, scales = "free_y", ncol = 1, labeller = as_labeller(function(x) {ifelse(str_detect(x, "novel_genus"), "*Caudoviricetes*", paste0("*", x, "*"))})) +
  labs(x = "Timepoint", 
       y = "",
       fill = "Timepoints infection occurs") +
  scale_fill_discrete_sequential(palette = "Blue-Yellow", guide = "none", drop = F) +
  theme(axis.text.y = element_text(face = "italic"), strip.text  = ggtext::element_markdown())

# M082
if (file.exists(paste0(directory, "oeco_nodf_M082.rds"))) {
  oeco_nodf_M082 <- readRDS(paste0(directory, "oeco_nodf_M082.rds"))
} else {
  table_M082 <- hic %>%
    filter(subject == "M082") %>%
    count(virus, species) %>%
    pivot_wider(names_from = species, values_from = n, values_fill = 0) %>%
    column_to_rownames("virus") %>%
    as.matrix()
  set.seed(666)
  oeco_nodf_M082 <- oecosimu(table_M082, nestednodf, order = T, weighted = T, method = "r2dtable", nsimul = 999)
  saveRDS(oeco_nodf_M082, paste0(directory, "oeco_nodf_M082.rds"))
  rm(table_M082)
}

if (file.exists(paste0(directory, "oeco_mod_M082.rds"))) {
  oeco_mod_M082 <- readRDS(paste0(directory, "oeco_mod_M082.rds"))
} else {
  table_M082 <- hic %>%
    filter(subject == "M082") %>%
    count(virus, species) %>%
    pivot_wider(names_from = species, values_from = n, values_fill = 0) %>%
    column_to_rownames("virus") %>%
    as.matrix()
  set.seed(666)
  oeco_mod_M082 <- oecosimu(table_M082, function(x) {metaComputeModules(x, method = "DormannStrauss")@likelihood}, method = "r2dtable", nsimul = 999)
  saveRDS(oeco_mod_M082, paste0(directory, "oeco_mod_M082.rds"))
  rm(table_M082)
}

if (file.exists(paste0(directory, "v_mod_M082.csv"))) {
  v_mod_M082 <- read.csv(paste0(directory, "v_mod_M082.csv"))
  b_mod_M082 <- read.csv(paste0(directory, "b_mod_M082.csv"))
} else {
  table_M082 <- hic %>%
    filter(subject == "M082") %>%
    count(virus, species) %>%
    pivot_wider(names_from = species, values_from = n, values_fill = 0) %>%
    column_to_rownames("virus") %>%
    as.matrix()
  set.seed(666)
  mod <- metaComputeModules(table_M082, method = "DormannStrauss")
  v_mod_M082 <- data.frame(virus = unique(hic$virus[hic$subject == "M082"]), v_mod = NA)
  b_mod_M082 <- data.frame(species = unique(hic$species[hic$subject == "M082"]), b_mod = NA)
  for (i in 1:length(listModuleInformation(mod)[[2]])) {
    v_mod_M082$v_mod[v_mod_M082$virus %in% listModuleInformation(mod)[[2]][[i]][[1]]] <- i
    b_mod_M082$b_mod[b_mod_M082$species %in% listModuleInformation(mod)[[2]][[i]][[2]]] <- i
  }
  write.csv(v_mod_M082, paste0(directory, "v_mod_M082.csv"), quote = F, row.names = F)
  write.csv(b_mod_M082, paste0(directory, "b_mod_M082.csv"), quote = F, row.names = F)
  rm(table_M082, mod)
}

p3 <- hic %>%
  filter(subject == "M082") %>%
  mutate(subject == "participant M082") %>%
  count(subject, virus, v_id, species, b_id) %>%
  merge(v_mod_M082) %>%
  merge(b_mod_M082) 
module_boxes_M082 <- p3 %>%
  filter(v_mod == b_mod) %>%
  group_by(v_mod) %>%
  summarise(width = n_distinct(v_id),
            height = n_distinct(b_id)) %>%
  mutate(x_min = if_else(v_mod == 1, 0, lag(cumsum(width)) + 0),
         x_max = cumsum(width),
         y_min = if_else(v_mod == 1, 0, lag(cumsum(height)) + 0),
         y_max = cumsum(height)) %>%
  ungroup() %>%
  select(v_mod, x_min, x_max, y_min, y_max) %>%
  mutate(b_mod = v_mod,
         x_min = x_min + 0.5,
         x_max = x_max + 0.5,
         y_min = y_min + 0.5,
         y_max = y_max + 0.5)
p3 <- p3 %>%
  ggplot(aes(x = as.numeric(factor(reorder(v_id, v_mod))), y = as.numeric(factor(reorder(b_id, b_mod))), fill = n)) +
  geom_tile(color = "black", linewidth = 0.1) +
  geom_rect(data = module_boxes_M082, aes(xmin = x_min, xmax = x_max, ymin = y_min, ymax = y_max), inherit.aes = F, fill = NA, color = "black", linewidth = 0.3) +
  scale_x_continuous(breaks = NULL, expand = c(0, 0)) +
  scale_y_continuous(breaks = NULL, expand = c(0, 0)) +
  labs(x = "Phage species\n(ordered by module)",
       y = "Bacterial species\n(ordered by module)",
       fill = "Timepoints infection occurs") +
  scale_fill_continuous_sequential(palette = "Blue-Yellow", guide = "none") + 
  facet_wrap(~ subject) +
  annotate("text", x = 1, y = 38, hjust = 0, vjust = 1, label = paste0("NODF = ",
                                                                       round(oeco_nodf_M082$oecosimu$statistic[which(names(oeco_nodf_M082$oecosimu$statistic) == "NODF")], 2),
                                                                       ", p < ",
                                                                       oeco_nodf_M082$oecosimu$pval[which(names(oeco_nodf_M082$oecosimu$statistic) == "NODF")],
                                                                       "\nQ = ",
                                                                       round(oeco_mod_M082$oecosimu$statistic[[1]], 2),
                                                                       ", p < ",
                                                                       oeco_mod_M082$oecosimu$pval[1]))

# M069
if (file.exists(paste0(directory, "oeco_nodf_M069.rds"))) {
  oeco_nodf_M069 <- readRDS(paste0(directory, "oeco_nodf_M069.rds"))
} else {
  table_M069 <- hic %>%
    filter(subject == "M069") %>%
    count(virus, species) %>%
    pivot_wider(names_from = species, values_from = n, values_fill = 0) %>%
    column_to_rownames("virus") %>%
    as.matrix()
  set.seed(666)
  oeco_nodf_M069 <- oecosimu(table_M069, nestednodf, order = T, weighted = T, method = "r2dtable", nsimul = 999)
  saveRDS(oeco_nodf_M069, paste0(directory, "oeco_nodf_M069.rds"))
  rm(table_M069)
}

if (file.exists(paste0(directory, "oeco_mod_M069.rds"))) {
  oeco_mod_M069 <- readRDS(paste0(directory, "oeco_mod_M069.rds"))
} else {
  table_M069 <- hic %>%
    filter(subject == "M069") %>%
    count(virus, species) %>%
    pivot_wider(names_from = species, values_from = n, values_fill = 0) %>%
    column_to_rownames("virus") %>%
    as.matrix()
  set.seed(666)
  oeco_mod_M069 <- oecosimu(table_M069, function(x) {metaComputeModules(x, method = "DormannStrauss")@likelihood}, method = "r2dtable", nsimul = 999)
  saveRDS(oeco_mod_M069, paste0(directory, "oeco_mod_M069.rds"))
  rm(table_M069)
}

if (file.exists(paste0(directory, "v_mod_M069.csv"))) {
  v_mod_M069 <- read.csv(paste0(directory, "v_mod_M069.csv"))
  b_mod_M069 <- read.csv(paste0(directory, "b_mod_M069.csv"))
} else {
  table_M069 <- hic %>%
    filter(subject == "M069") %>%
    count(virus, species) %>%
    pivot_wider(names_from = species, values_from = n, values_fill = 0) %>%
    column_to_rownames("virus") %>%
    as.matrix()
  set.seed(666)
  mod <- metaComputeModules(table_M069, method = "DormannStrauss")
  v_mod_M069 <- data.frame(virus = unique(hic$virus[hic$subject == "M069"]), v_mod = NA)
  b_mod_M069 <- data.frame(species = unique(hic$species[hic$subject == "M069"]), b_mod = NA)
  for (i in 1:length(listModuleInformation(mod)[[2]])) {
    v_mod_M069$v_mod[v_mod_M069$virus %in% listModuleInformation(mod)[[2]][[i]][[1]]] <- i
    b_mod_M069$b_mod[b_mod_M069$species %in% listModuleInformation(mod)[[2]][[i]][[2]]] <- i
  }
  write.csv(v_mod_M069, paste0(directory, "v_mod_M069.csv"), quote = F, row.names = F)
  write.csv(b_mod_M069, paste0(directory, "b_mod_M069.csv"), quote = F, row.names = F)
  rm(table_M069, mod)
}

p4 <- hic %>%
  filter(subject == "M069") %>%
  mutate(subject == "participant M069") %>%
  count(subject, virus, v_id, species, b_id) %>%
  merge(v_mod_M069) %>%
  merge(b_mod_M069) 
module_boxes_M069 <- p4 %>%
  filter(v_mod == b_mod) %>%
  group_by(v_mod) %>%
  summarise(width = n_distinct(v_id),
            height = n_distinct(b_id)) %>%
  mutate(x_min = if_else(v_mod == 1, 0, lag(cumsum(width)) + 0),
         x_max = cumsum(width),
         y_min = if_else(v_mod == 1, 0, lag(cumsum(height)) + 0),
         y_max = cumsum(height)) %>%
  ungroup() %>%
  select(v_mod, x_min, x_max, y_min, y_max) %>%
  mutate(b_mod = v_mod,
         x_min = x_min + 0.5,
         x_max = x_max + 0.5,
         y_min = y_min + 0.5,
         y_max = y_max + 0.5)
p4 <- p4 %>%
  ggplot(aes(x = as.numeric(factor(reorder(v_id, v_mod))), y = as.numeric(factor(reorder(b_id, b_mod))), fill = n)) +
  geom_tile(color = "black", linewidth = 0.1) +
  geom_rect(data = module_boxes_M069, aes(xmin = x_min, xmax = x_max, ymin = y_min, ymax = y_max), inherit.aes = F, fill = NA, color = "black", linewidth = 0.3) +
  scale_x_continuous(breaks = NULL, expand = c(0, 0)) +
  scale_y_continuous(breaks = NULL, expand = c(0, 0)) +
  labs(x = "Phage species\n(ordered by module)",
       y = "Bacterial species\n(ordered by module)",
       fill = "Timepoints infection occurs") +
  scale_fill_continuous_sequential(palette = "Blue-Yellow", na.value = "grey80", labels = function(x) ifelse(is.na(x), "No DGR", x)) +
  facet_wrap(~ subject) +
  annotate("text", x = 1, y = 38, hjust = 0, vjust = 1, label = paste0("NODF = ",
                                                                       round(oeco_nodf_M069$oecosimu$statistic[which(names(oeco_nodf_M069$oecosimu$statistic) == "NODF")], 2),
                                                                       ", p < ",
                                                                       oeco_nodf_M082$oecosimu$pval[which(names(oeco_nodf_M069$oecosimu$statistic) == "NODF")],
                                                                       "\nQ = ",
                                                                       round(oeco_mod_M069$oecosimu$statistic[[1]], 2),
                                                                       ", p < ",
                                                                       oeco_mod_M069$oecosimu$pval[1])) +
  theme(legend.key.width = unit(1.5, "cm"))

p1 + free(p2) + p3 + p4 +
  plot_layout(design = "AACCC\nBBCCC\nBBDDD\nBBDDD", guides = "collect") +
  plot_annotation(tag_levels = "a") 
ggsave("C:/Phd_projects/pimms_v5/fig2.jpeg", width = 180, height = 200, units = "mm")
ggsave("C:/Phd_projects/pimms_v5/fig2.pdf", width = 180, height = 200, units = "mm")

# NO FIGURE: PACO ANALYSES #####################################################
b_dist <- hic %>%
  filter(subject == "M069") %>%
  distinct(b_phylum, b_class, b_order, b_family, b_genus, species) %>%
  column_to_rownames("species")
b_dist <- as.matrix(taxa2dist(b_dist))

v_dist <- hic %>%
  filter(subject == "M069") %>%
  distinct(v_phylum, v_class, v_order, v_family, v_genus, virus) %>%
  column_to_rownames("virus")
v_dist <- as.matrix(taxa2dist(v_dist))
links <- hic %>%
  filter(subject == "M069") %>%
  distinct(virus, species) %>%
  mutate(n = 1) %>%
  pivot_wider(names_from = virus, values_from = n, values_fill = 0) %>%
  column_to_rownames("species") %>%
  as.matrix()

paco_M069 <- prepare_paco_data(b_dist, v_dist, links)
paco_M069 <- add_pcoord(paco_M069)
paco_M069 <- PACo(paco_M069, nperm = 999, seed = 666, method = "r0", symmetric = F)
paco_M069$gof

# M082
b_dist <- hic %>%
  filter(subject == "M082") %>%
  distinct(b_phylum, b_class, b_order, b_family, b_genus, species) %>%
  column_to_rownames("species")
b_dist <- as.matrix(taxa2dist(b_dist))

v_dist <- hic %>%
  filter(subject == "M082") %>%
  distinct(v_phylum, v_class, v_order, v_family, v_genus, virus) %>%
  column_to_rownames("virus")
v_dist <- as.matrix(taxa2dist(v_dist))
links <- hic %>%
  filter(subject == "M082") %>%
  distinct(virus, species) %>%
  mutate(n = 1) %>%
  pivot_wider(names_from = virus, values_from = n, values_fill = 0) %>%
  column_to_rownames("species") %>%
  as.matrix()

paco_M082 <- prepare_paco_data(b_dist, v_dist, links)
paco_M082 <- add_pcoord(paco_M082)
paco_M082 <- PACo(paco_M082, nperm = 999, seed = 666, method = "r0", symmetric = F)
paco_M082$gof

rm(paco_M069, paco_M082, v_dist, links, b_dist, links, module_boxes_M069, module_boxes_M082, oeco_mod_M069, oeco_mod_M082, oeco_nodf_M069, oeco_nodf_M082)

# SUPP. FIGURE 3: PBIN SUPPORTING FIGURES ######################################
s1 <- data.frame(x = c(5, 5, 5, 5, 5, 4, 4, 4, 4, 3, 3, 3, 2, 2, 1),
                 y = c(1, 2, 3, 4, 5, 1, 2, 3, 4, 1, 2, 3, 1, 2, 1)) %>%
  mutate(box = T) %>%
  ggplot(aes(x = x, y = y, fill = box)) +
  geom_tile(color = "black", fill = "grey35", linewidth = 0.1) +
  scale_x_continuous(breaks = NULL, expand = c(0, 0)) +
  scale_y_continuous(breaks = NULL, expand = c(0, 0)) +
  labs(x = "",
       y = "",
       tag = "a") +
  annotate("text", x = 1, y = 5, hjust = 0.1, label = "NODF = 1")

s2 <- data.frame(x = c(1, 1, 1, 2, 2, 2, 3, 3, 3, 4, 4, 5, 5), y = c(1, 2, 3, 1, 2, 3, 1, 2, 3, 4, 5, 4, 5)) %>%
  mutate(box = T) %>%
  ggplot(aes(x = x, y = y, fill = box)) +
  geom_tile(color = "black", fill = "grey35", linewidth = 0.1) +
  scale_x_continuous(breaks = NULL, expand = c(0, 0)) +
  scale_y_continuous(breaks = NULL, expand = c(0, 0)) +
  labs(x = "",
       y = "", 
       tag = "b") +
  annotate("text", x = 1, y = 5, hjust = 0.25, label = "Q = 1")

s1 + s2
ggsave("C:/Phd_projects/pimms_v5/supp_fig3.jpeg", width = 90, height = 45, units = "mm")
ggsave("C:/Phd_projects/pimms_v5/supp_fig3.pdf", width = 90, height = 45, units = "mm")

# SUPP. FIGURE 4: DGR TREE ANNOTATION #############################################
# file_list <- paste0(directory, "Linux_output/output/dgr/", subjects, "/all/List_RT.tsv") %>%
#   map( ~ read_tsv(., col_names = T, show_col_types = F))
# rts <- map2(file_list, subjects, ~.x) %>%
#   bind_rows() %>%
#   janitor::clean_names() %>%
#   mutate(virus = str_remove(gene_id, "_[0-9]+$")) %>%
#   filter(virus %in% hic$virus) %>%
#   distinct(gene_id)
# con <- file("//wsl.localhost/Ubuntu/home/anne/pimms_v5/output/dgr_tree/dgr_rt_ids.txt", open = "wb")
# writeLines(rts$gene_id, con, sep = "\n")
# close(con)

tree <- read.tree(paste0(directory, "Linux_output/output/dgr_tree/epa_out/epa_result.newick"))
roux <- read_excel(paste0(directory, "Linux_output/output/dgr_tree/41467_2021_23402_MOESM5_ESM.xlsx"),
                   sheet = "Final list DGR complete", skip = 2) %>%
  janitor::clean_names() %>%
  filter(!is.na(dgr_clade), dgr_clade != "NA") %>%
  mutate(label = str_replace_all(rt_cluster, "\\|", "_")) %>%
  distinct(label, dgr_clade)

meta <- tibble(label = tree$tip.label) %>%
  left_join(roux, by = "label") %>%
  mutate(own = str_detect(label, "k141"),
         dgr_clade = case_when(is.na(dgr_clade) & own == T ~ "own",
                               TRUE ~ dgr_clade)) %>%
  distinct(label, dgr_clade, own)
meta_relabel <- meta %>%
  mutate(dgr_clade = case_when(dgr_clade == "own" ~ "This study",
                               is.na(dgr_clade) ~ "Non-DGR",
                               TRUE ~ str_remove(dgr_clade, "DGR_clade_"))) #%>%
  #mutate(vr = str_remove(label, "_#.*"),
  #       vr = str_replace(vr, "__", "||")) %>%
  #merge(genes %>%
  #        distinct(vr, rt_clade), all.x = T) %>%
  #mutate(dgr_clade = case_when(dgr_clade == "This study" ~ str_remove(rt_clade, "DGR_clade_"),
  #                             TRUE ~ dgr_clade)) %>%
  #select(-vr, -rt_clade) # checks whether clade assignment was done correctly
ggtree(tree, layout = "circular", size = 0.1) %<+% meta_relabel +
  geom_tippoint(aes(colour = dgr_clade), size = 0.5) +
  scale_colour_manual(values = c("1" = sequential_hcl(7, palette = "Reds2")[1],
                                 "2" = sequential_hcl(7, palette = "Reds2")[2],
                                 "3" = sequential_hcl(7, palette = "Reds2")[3],
                                 "4" = sequential_hcl(7, palette = "Reds2")[4], 
                                 "5" = sequential_hcl(7, palette = "Reds2")[5], 
                                 "6" = sequential_hcl(7, palette = "Reds2")[6],
                                 "This study" = "black",
                                 "Non-DGR" = "grey")) +
  geom_tippoint(data = td_filter(dgr_clade == "This study"), colour = "black", size = 0.5) +
  labs(colour = "Reverse transcriptase clade")
ggsave("C:/Phd_projects/pimms_v5/supp_fig4.jpeg", width = 180, height = 180, units = "mm")
ggsave("C:/Phd_projects/pimms_v5/supp_fig4.pdf", width = 180, height = 180, units = "mm")

clades <- paste0("DGR_clade_", 1:6) # written by Claude Opus 4.8
clade_desc <- map(clades, function(cl) {
  refs <- intersect(meta$label[meta$dgr_clade == cl & !is.na(meta$dgr_clade)], tree$tip.label)
  if (length(refs) < 2) return(character(0))
  extract.clade(tree, getMRCA(tree, refs))$tip.label
}) %>% set_names(clades)
clade_desc <- clade_desc[order(map_int(clade_desc, length))]
clade_desc_excl <- reduce(names(clade_desc), function(acc, cl) {
  acc[[cl]] <- setdiff(clade_desc[[cl]], unlist(acc, use.names = FALSE))
  acc
}, .init = setNames(vector("list", length(clade_desc)), names(clade_desc)))
own_assign <- tibble(label = meta$label[meta$own]) %>%
  mutate(assigned_clade = map_chr(label, function(tip) {
    hits <- names(clade_desc_excl)[map_lgl(clade_desc_excl, ~ tip %in% .x)]
    if (length(hits) == 0) "not_DGR" else hits[which.min(map_int(clade_desc_excl[hits], length))]
  }))
rt_clade_by_virus <- own_assign %>%
  filter(assigned_clade != "not_DGR") %>%
  mutate(id = label %>%
           str_remove("_#_.*$") %>%
           str_replace("__full_", "||full_") %>%
           str_replace("__(\\d+)_partial_", "||\\1_partial_"),
         virus = str_remove(id, "_[0-9]+$")) %>%
  distinct(virus, assigned_clade)

genes <- genes %>%
  select(-any_of("rt_clade")) %>%                           
  left_join(rt_clade_by_virus, by = "virus") %>%
  mutate(rt_clade = if_else(dgr_target, assigned_clade, NA_character_)) %>%
  select(-assigned_clade) # till here

rm(clades, clade_desc, clade_desc_excl, meta, meta_relabel, tree, roux, own_assign, rt_clade_by_virus)
write.table(genes, "C:/Phd_projects/pimms_v5/genes.csv", row.names = F, quote = F, sep = "\t")

# HOC REANNOTATION #############################################################
tmp <- genes %>%
  filter(dgr_target == T,
         virus %in% hic$virus) %>%
  distinct(virus, cds, category, annot, start, stop, vr_start, vr_stop, vr_position) %>%
  mutate(X4 = paste0(virus, "_", cds))
tmp %>%
  ggplot(aes(x = vr_position, y = annot)) +
  geom_violin() +
  labs(x = "Position VR in genome",
       y = "Gene targeted by DGR") +
  xlim(0, 1)
ggsave("C:/Phd_projects/pimms_v5/supp_fig5.jpeg", width = 180, height = 45, units = "mm")
ggsave("C:/Phd_projects/pimms_v5/supp_fig5.pdf", width = 180, height = 45, units = "mm")

tmp <- read_table(paste0(directory, "Linux_output/output/pfam/dgr_targets_pfam.domtbl"), comment = "#", col_names = F, show_col_types = F) %>%
  mutate(pfam_name = X1,
         pfam_acc  = X2,
         evalue  = X13,
         dom_start = X20,
         dom_stop  = X21) %>%
  select(X4, dom_start, dom_stop, pfam_name, pfam_acc, evalue) %>%
  filter(evalue < 0.05) %>%
  merge(tmp, all.x = T) %>%
  select(-X4)
genes %>%
  filter(annot == "Hoc-like head decoration",
         virus %in% hic$virus) %>%
  distinct(virus, cds) %>%
  nrow()
tmp %>%
  filter(annot == "Hoc-like head decoration",
         pfam_name == "DUF6273") %>%
  distinct(virus, cds) %>%
  nrow()

tmp %>%
  filter(annot == "Hoc-like head decoration") %>%
  distinct(virus, cds) %>%
  nrow()
tmp %>%
  filter(annot == "Hoc-like head decoration") %>%
  filter(grepl("^DUF", pfam_name, ignore.case = T)) %>%
  distinct(virus, cds) %>%
  nrow()
tmp %>%
  filter(annot == "Hoc-like head decoration") %>%
  filter(grepl("^Big", pfam_name, ignore.case = T)) %>%
  distinct(virus, cds) %>%
  nrow()

genes <- genes %>%
  mutate(annot = case_when(dgr_target == T & annot == "Hoc-like head decoration" ~ "Putative\ntentaclin",
                           TRUE ~ annot))

# FIGURE 3: DGRS ###############################################################
p1 <- hic %>%
  distinct(virus) %>%
  merge(genes %>%
          filter(dgr_target == T) %>%
          distinct(virus, rt_clade), all.x = T) %>%
  mutate(rt_clade = str_remove(rt_clade, "DGR_clade_")) %>%
  ggplot(aes(y = factor(""), fill = rt_clade)) +
  geom_bar(position = "fill", color = "black") +
  scale_fill_manual(values = c("1" = sequential_hcl(7, palette = "Reds2")[1],
                               "2" = sequential_hcl(7, palette = "Reds2")[2],
                               "3" = sequential_hcl(7, palette = "Reds2")[3],
                               "4" = sequential_hcl(7, palette = "Reds2")[4], 
                               "5" = sequential_hcl(7, palette = "Reds2")[5], 
                               "6" = sequential_hcl(7, palette = "Reds2")[6]),
                    na.value = "grey", labels = function(x) ifelse(is.na(x), "No DGR", x)) +
  scale_x_reverse(labels = function(x) sprintf("%.2f", 1 - x)) +
  labs(y = "",
       x = "Proportion phages encoding DGR",
       fill = "DGR clade") +
  theme(axis.ticks.y = element_blank())

viral %>%
  filter(virus %in% hic$virus) %>%
  distinct(virus) %>%
  nrow()
viral %>%
  filter(virus %in% hic$virus,
         dgr == T) %>%
  distinct(virus) %>%
  nrow()

p2 <- genes %>%
  filter(dgr_target == T,
         virus %in% hic$virus) %>%
  distinct(virus, cds, target, rt_clade, annot) %>%
  mutate(rt_clade = case_when(is.na(rt_clade) ~ "No DGR",
                              TRUE ~ str_remove(rt_clade, "DGR_clade_")),
         annot = factor(case_when(annot == "tail protein" ~ "Tail protein",
                                  annot == "tail fiber protein" ~ "Tail fiber protein",
                                  annot == "Putative\ntentaclin" ~ "Putative\ntentaclin",
                                  annot == "hypothetical protein" ~ "Hypothetical\nprotein",
                                  TRUE ~ "Other"),
                        levels = c("Other", "Hypothetical\nprotein", "Putative\ntentaclin", "Tail fiber protein", "Tail protein")),
         target = case_when(target == "primary" ~ "Primary target",
                            target == "secondary" ~ "Secondary target")) %>%
  ggplot(aes(y = annot, fill = rt_clade)) +
  geom_bar(color = "black") +
  scale_fill_manual(values = c("1" = sequential_hcl(7, palette = "Reds2")[1],
                               "2" = sequential_hcl(7, palette = "Reds2")[2],
                               "3" = sequential_hcl(7, palette = "Reds2")[3],
                               "4" = sequential_hcl(7, palette = "Reds2")[4], 
                               "5" = sequential_hcl(7, palette = "Reds2")[5], 
                               "6" = sequential_hcl(7, palette = "Reds2")[6]),
                    na.value = "grey", guide = "none") +
  labs(y = "Gene targeted by DGR",
       x = "Count genes") +
  xlim(c(0, 15)) +
  facet_wrap(~ target)
table <- genes %>%
  filter(dgr_target == T,
         virus %in% hic$virus) %>%
  distinct(virus, cds, rt_clade, annot) %>%
  mutate(annot = case_when(annot == "tail protein" ~ "Tail protein",
                           annot == "tail fiber protein" ~ "Tail fiber protein",
                           annot == "Putative\ntentaclin" ~ "Putative\ntentaclin",
                           annot == "hypothetical protein" ~ "Hypothetical protein",
                           TRUE ~ "Other")) %>%
  filter(annot != "Hypothetical protein",
         annot != "Other")
table <- table(table$rt_clade, table$annot)
table
fisher.test(table)
effectsize::cramers_v(table)

tree <- viral %>%
  filter(virus %in% hic$virus) %>%
  distinct(v_realm, v_kingdom, v_phylum, v_class, v_order, v_family, v_genus, virus) %>%
  mutate(across(everything(), as.factor))
tree <- as.phylo(~v_realm/v_kingdom/v_phylum/v_class/v_order/v_family/v_genus/virus, 
                 data = tree, collapse = F)
meta <- hic %>%
  distinct(virus) %>%
  merge(genes %>%
          filter(dgr_target == T) %>%
          distinct(virus, rt_clade), all.x = T) %>%
  mutate(rt_clade = str_remove(rt_clade, "Clean_DGR_clade_"))
label_duplo <- tree$tip.label[tree$tip.label %in% 
                                (viral %>% filter(v_realm == "Duplodnaviria") %>% 
                                   pull(virus) %>% 
                                   as.character())]
label_duplo <- MRCA(tree, label_duplo)
label_mono <- tree$tip.label[tree$tip.label %in% 
                               (viral %>% filter(v_realm == "Monodnaviria") %>% 
                                  pull(virus) %>% 
                                  as.character())]
label_mono   <- MRCA(tree, label_mono)

p3 <- ggtree(tree, layout = "circular", branch.length = "none", ladderize = F, size = 0.3) %<+% meta +
  geom_tippoint(aes(x = x + 0.05, color = rt_clade), size = 2.5) +
  scale_color_manual(values = sequential_hcl(4, palette = "Reds2"), na.value = "grey") +
  theme(legend.position = "none",
        plot.margin = margin(-15, -15, -15, -15)) +
  geom_cladelab(node = label_duplo, label = "Duplodnaviria  ", fontface = "italic", align = T, offset = 0.2, hjust = 1, fontsize = 8.8/.pt, barsize = 0.4) +
  geom_cladelab(node = label_mono, label = "  Monodnaviria", fontface = "italic", align = T, offset = 0.2, fontsize = 8.8/.pt, barsize = 0.4)

p1 + p2 + p3 +
  plot_layout(design = "AB\nDD\nDD\nDD\nDD", guides = "collect") +
  plot_annotation(tag_levels = "a")
ggsave("C:/Phd_projects/pimms_v5/fig3.jpeg", width = 180, height = 200, units = "mm")
ggsave("C:/Phd_projects/pimms_v5/fig3.pdf", width = 180, height = 200, units = "mm")

rm(label_duplo, label_mono, table, tree)

# FIGURE 4: BROAD HOST RANGE PHAGES AND DGRS ###################################
p1 <- hic %>%
  distinct(virus, bin) %>%
  count(virus) %>%
  merge(viral %>%
          distinct(virus, dgr)) %>%
  mutate(dgr = case_when(dgr ~ "Yes",
                         TRUE ~ "No")) %>%
  ggplot(aes(x = dgr, y = n, fill = dgr)) +
  geom_violin() +
  labs(fill = "Phage encodes DGR ",
       y = "Number of interacting hosts",
       x = "Phage encodes DGR") +
  scale_fill_manual(values = c("Yes" = "#7F000D", "No" = "grey"), guide = "none") +
  stat_compare_means(comparisons = list(c("No", "Yes")), label = "p.signif", label.y = 4.5) +
  scale_y_continuous(limits = c(1, 5), labels = c(1, 2, 3, 4, 5), breaks = c(1, 2, 3, 4, 5))

tmp <- hic %>%
  distinct(virus, bin) %>%
  count(virus) %>%
  mutate(multihost = n > 1) %>%
  merge(viral %>%
          distinct(virus, dgr))
table <- table(tmp$multihost, tmp$dgr)
fisher.test(table)

tmp <- hic %>%
  count(sample, virus) %>%
  merge(viral %>%
          filter(dgr == T) %>%
          distinct(virus)) %>%
  merge(genes %>%
          filter(type == "Bulk") %>%
          distinct(type, sample, virus, cds, dgr_target, nucl_diversity)) %>%
  filter(!is.na(nucl_diversity),
         nucl_diversity > 0) %>%
  mutate(nucl_diversity = log(nucl_diversity),
         n_model = n - 1)
model <- glmmTMB(nucl_diversity ~ dgr_target * n_model + (1 | virus / cds) + (1 | sample), 
                 data = tmp, family = t_family(link = "identity"), dispformula = ~ dgr_target) # adding dispformula = ~ dgr_target * n_model does not improve model nor change results
sim_res <- simulateResiduals(model, plot = T)
plotResiduals(sim_res, form = tmp$dgr_target)
plotResiduals(sim_res, form = tmp$n_model)
summary(model)
emmeans::emtrends(model, ~ dgr_target, var = "n_model", infer = TRUE)

p2 <- tmp %>%
  mutate(dgr_target = factor(case_when(dgr_target ~ "DGR-targeted",
                                       TRUE ~ "Not\nDGR-targeted"),
                             levels = c("Not\nDGR-targeted", "DGR-targeted")),
         vr = case_when(dgr_target == "DGR-targeted" ~ "VR", 
                        TRUE ~ "Non-VR"),
         n = case_when(n == 1 ~ "1 host",
                       n == 2 ~ "2 hosts",
                       n > 2 ~ "2+ hosts")) %>%
  ggplot(aes(x = exp(nucl_diversity), fill = vr)) +
  geom_density() +
  facet_grid(dgr_target ~ n) +
  coord_cartesian(xlim = c(0, 0.035)) +
  labs(x = "Nucleotide diversity of gene", 
       y = "Density", 
       fill = "") +
  scale_fill_manual(values = c("VR" = "#7F000D", "Non-VR" = "grey")) +
  theme(axis.ticks.y = element_blank(), axis.text.y = element_blank())

# 3D PROTEIN MODELS
tmp <- genes %>%
  distinct(virus, cds, category, annot, start, stop, vr_start, vr_stop, vr_position) %>%
  mutate(X4 = paste0(virus, "_", cds)) %>%
  filter(X4 %in% c("k141_263265_M069_2||full_8",
                   "k141_404884_M069_-7||full_54",
                   "k141_460214_M082_28||full_40"))
tmp <- read_table(paste0(directory, "Linux_output/output/pfam/dgr_targets_pfam.domtbl"), comment = "#", col_names = F, show_col_types = F) %>%
  mutate(pfam_name = X1,
         pfam_acc  = X2,
         evalue  = X13,
         dom_start = X20,
         dom_stop  = X21,
         virus = paste0(str_remove(X4, "l_.*"), "l"),
         cds = str_remove(X4, ".*l_")) %>%
  select(virus, cds, dom_start, dom_stop, pfam_name, pfam_acc, evalue) %>%
  filter(evalue < 0.05) %>% 
  merge(tmp, all.y = T)
tmp <- tmp %>%
  mutate(strand = if_else(start > stop, "-", "+"),
         r1 = if_else(strand == "+", floor((vr_start - start) / 3) + 1,
                 floor((start - vr_start) / 3) + 1),
         r2 = if_else(strand == "+", floor((vr_stop  - start) / 3) + 1,
                 floor((start - vr_stop ) / 3) + 1),
         vr_res_start = pmin(r1, r2),
         vr_res_stop  = pmax(r1, r2)) %>%
  select(-r1, -r2)
 
p3 <- image_read_pdf(paste0(directory, "3D_models.pdf"), density = 1200)
p3 <- wrap_elements(full = rasterGrob(as.raster(p3)))

# MUTATIONS IN VR VS REST OF GENE
file_list <- paste0(directory, "FFT_HiC_placebo_2/output/WGS/instrain_viral/instrain/", samples, "/output/", samples, "_SNVs.tsv") %>%
  map( ~ read_delim(., delim = "\t", escape_double = F, trim_ws = T, show_col_types = F, col_names = T))
tmp <- map2(file_list, samples, ~.x %>% mutate(sample = .y)) %>%
  bind_rows() %>%
  filter(class == "SNV",
         mutation_type == "N",
         !is.na(gene)) %>%
  mutate(virus = scaffold,
         cds = str_remove(str_extract(gene, "l_.*"), "l_"),
         position) %>%
  select(sample, virus, cds, position) %>%
  merge(genes %>%
          filter(dgr_target == T) %>%
          select(sample, virus, cds, start, stop, vr_start, vr_stop)) %>%
  mutate(in_vr = position >= vr_start & position <= vr_stop)
tmp %>%
  distinct(virus, cds, .keep_all = T) %>%
  mutate(vr_length = abs(vr_stop - vr_start),
         out_length = abs(stop - start) - vr_length) %>%
  summarise(vr_length = sum(vr_length),
            out_length = sum(out_length))
tmp %>%
  summarise(m_vr = sum(in_vr),
            m_out = sum(in_vr == F))


p1 + p2 + p3 + 
  plot_layout(design = "ABB\nCCC\nCCC", guides = "collect") +
  plot_annotation(tag_levels = "a")
ggsave("C:/Phd_projects/pimms_v5/fig4.jpeg", width = 180, height = 200, units = "mm")
ggsave("C:/Phd_projects/pimms_v5/fig4.pdf", width = 180, height = 200, units = "mm")
