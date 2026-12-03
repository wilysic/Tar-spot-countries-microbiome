
#Install the packages, IF YOU NEED TO :)
install.packages("tidyverse")
install.packages("vegan")
install.packages("devtools")
devtools::install_github("jbisanz/qiime2R")
install.packages("scales")
install_github("pmartinezarbizu/pairwiseAdonis/pairwiseAdonis")

#Load the packages. Everyone needs to do this.
library(devtools)
library(tidyverse)
library(vegan)
library(qiime2R)
library(scales)
library(patchwork)  
library(pairwiseAdonis)

setwd("C:/Users/PC/Desktop/Countries_microbiome/Analysis/alpha-beta")
getwd()

list.files()

if(!dir.exists("output"))
  dir.create("output")

# Metadata
metadata<-read_q2metadata("metadata-fields-its1.tsv")

# Filter samples wiht less than 3 replicates and stored at -20 C. 
metadata <- metadata %>% filter(!Field %in% c("Tecpan", "Parramos", "La Porte B"))
samples_keep <- metadata$SampleID

#Order and change labels from metadata
metadata$Field <- factor(metadata$Field, levels = c("La Porte A","El Eno","La Joya de los Sachas", "Mocache", "Vinces", "Pueblo Viejo", "Quito A", "Quito B",  "Ibarra", "Chimaltenango", "Patzun", "Santo Domingo Xenacoj", "Cubulco", "Rabinal" ))
metadata$Region <- factor(metadata$Region, levels = c("Midwest, U.S.", "Amazon Region, Ecuador", "Coastal Lowlands, Ecuador", "Andean Highlands, Ecuador", "Central Highlands, Guatemala"))
new_labels <- c("La Porte A"="La Porte A - Midwest", "Chimaltenango"="Chimaltenango - Central Highlands", "Patzun"="Patzun - Central Highlands", "Cubulco"="Cubulco - Central Highlands", "Rabinal"="Rabinal - Central Highlands", 
                "Santo Domingo Xenacoj"="Santo Domingo Xenacoj - Central Highlands", "Ibarra"="Ibarra - Andean Highlands", "Quito A"="Quito A - Andean Highlands","Quito B"="Quito B - Andean Highlands", "Mocache"="Mocache - Coastal Lowlands", 
                "Pueblo Viejo"="Pueblo Viejo - Coastal Lowlands", "Vinces"="Vinces - Coastal Lowlands", "El Eno"="El Eno - Amazon Region","La Joya de los Sachas"="La Joya de los Sachas - Amazon Region" )


my_colors <- c(
  "#e41a1c", "#104E8B", "#00BFFF", "#DA5724","orange",  "#a65628",  "#FF6EB4", 
  "#FFAEB9", "#E066FF", "#4daf4a",  "#66c2a5", "#a6d854", "#548B54", "#C0FF3E",
  "#984ea3", '#fb9a99',   "#f781bf", "#999999", "#fc8d62", "#8da0cb", "#e78ac3",   
  "#ffd92f", '#e34a33', '#fdbf6f', '#31a354', '#a6cee3', '#1f78b4',  
  '#6a3d9a',  '#b2df8a', '#8FCE00', "#508578", '#cab2d6', '#e31a1c',
  '#33a02c', "#CBD588", "#5F7FC7"
)


# Get metrics

bc_PCoA<-read_qza("core-metrics-results-fields-its1/bray_curtis_pcoa_results.qza")
wUF_PCoA <- read_qza("core-metrics-results-fields-its1/weighted_unifrac_pcoa_results.qza")

# Filter PCoA vectors since some samples were filtered out

bc_PCoA$data$Vectors <- bc_PCoA$data$Vectors %>% 
  filter(SampleID %in% samples_keep)

wUF_PCoA$data$Vectors <- wUF_PCoA$data$Vectors %>% 
  filter(SampleID %in% samples_keep)

# Align filtered metadata to filtered matrix row order
all(rownames(bc_PCoA) == metadata$SampleID)  # Should return TRUE


# Combine data from BC and WU

extract_coords <- function(pcoa, metric_name) {
  pcoa$data$Vectors %>%
    select(SampleID, PC1, PC2) %>%
    mutate(Metric = metric_name)
}

# Prepare data
bc_coords   <- extract_coords(bc_PCoA, "Bray-Curtis")
wUF_coords  <- extract_coords(wUF_PCoA, "Weighted UniFrac")

pcoa_combined <- bind_rows(bc_coords, wUF_coords) %>%
  inner_join(metadata, by = "SampleID")

# Plot two metrics in the same plot


make_plot <- function(data, x_var, y_var, title, my_colors) {
  centroids <- data %>%
    group_by(Lesion_Phenotype) %>%
    summarise(PC1 = mean(PC1), PC2 = mean(PC2), .groups = "drop")
  ggplot(data, aes(x = PC1, y = PC2)) +
    geom_point(aes(color = Field, shape = Lesion_Phenotype), size = 1.6) +
    geom_point(data = centroids, aes(x = PC1, y = PC2, shape = Lesion_Phenotype),
               color = "black", size = 1.2, stroke = 1) +
    #stat_ellipse(aes(group = Lesion_Phenotype), 
    #             type = "t", level = 0.95, 
    #             color = alpha("black", 0.6), linewidth = 0.3, linetype = "dashed") +
    #scale_color_manual(values = my_colors, name = "Field") +
    scale_shape_manual(values = c(17, 8, 19), name = "Lesion Phenotype") +
    scale_color_manual(values = my_colors, name = "Field", labels = new_labels) +
    #scale_shape_manual(values = c(23, 19, 0, 15, 17), name = "Region") +
    guides(
      shape = guide_legend(order = 1),   # Lesion Phenotype → TOP
      color = guide_legend(order = 2)    # Field → BOTTOM
    ) +
    labs(
      title = title,
      x = paste0("PCoA1 (", round(100 * x_var, 2), "%)"),
      y = paste0("PCoA2 (", round(100 * y_var, 2), "%)")
    ) +
    
    theme_q2r() +
    theme(
      plot.title   = element_text(size = 9, hjust = 0.5, face = "bold"),
      axis.title   = element_text(size = 9),
      axis.text    = element_text(size = 7),
      legend.title = element_text(size = 9),
      legend.text  = element_text(size = 7),
      legend.key.height = unit(0.3, "cm"),
      legend.key.width = unit(0.3, "cm"),
      legend.margin      = margin(0, 0, 0, -6),
      panel.border = element_rect(color = "black", fill = NA, size = 0.4)
    )
}


p1b <- make_plot(
  filter(pcoa_combined, Metric == "Bray-Curtis"),
  bc_PCoA$data$ProportionExplained[1],
  bc_PCoA$data$ProportionExplained[2],
  "Bray-Curtis",
  my_colors
)

p2b <- make_plot(
  filter(pcoa_combined, Metric == "Weighted UniFrac"),
  wUF_PCoA$data$ProportionExplained[1],
  wUF_PCoA$data$ProportionExplained[2],
  "Weighted UniFrac",
  my_colors
)

final_plot <- (p1b | p2b) + plot_layout(guides = "collect") &
  theme(legend.position = "right")


final_plot
ggsave(filename = "Beta_Field_Phenotype_ITS1-november.pdf", plot = final_plot, device = "pdf",
       width = 7, height = 3.5, units = "in" )


#PERMANOVA ANALYSIS FOR FIELD

metadata<-read_q2metadata("metadata-fields-its1.tsv")

# Filter samples wiht less than 3 replicates and storage at -20 C. 
metadata_filt <- metadata %>% filter(!Field %in% c("Tecpan", "Parramos", "La Porte B"))
samples_keep <- metadata_filt$SampleID

# Get beta metrics 
dist_matrix<-read_qza("core-metrics-results-fields-its1/bray_curtis_distance_matrix.qza")
# OR
dist_matrix<-read_qza("core-metrics-results-fields-its1/weighted_unifrac_distance_matrix.qza")

# Convert to a distance matrix
metric_dm <- as.matrix(dist_matrix$data)
class(metric_dm)

# Filter samples filtered out in the distance matrix
metric_dm_filt <- metric_dm[rownames(metric_dm) %in% samples_keep,
                            colnames(metric_dm) %in% samples_keep]

# Align filtered metadata to filtered matrix row order
metadata_sub <- metadata_filt[match(rownames(metric_dm_filt), metadata_filt$SampleID), ]
all(rownames(metric_dm_filt) == metadata_sub$SampleID)  # Should return TRUE

# Check data
metadata_sub %>%
  count(Field)

# Model for Field
adonis2(metric_dm_filt ~ Field, data = metadata_sub)

# Dispersion Test for Field groups

metric_dist_filt <- as.dist(metric_dm_filt)
class(metric_dist_filt)

metric_disp <- betadisper(metric_dist_filt, metadata_sub$Field)
permutest(metric_disp, permutations = 999) # do not assume normality

boxplot(metric_disp)
plot(metric_disp, cex = 1,  label = FALSE)

# Pairwise comparisons

pairwise <- pairwise.adonis2(metric_dm_filt ~ Field, data = metadata_sub, p.adjust.m = "BH")
write.table(pairwise,"output/Field_pairwise_BC_its2.csv",sep=",", row.names = TRUE)

# Count significant non-significant comparisons
pairwise_clean <- pairwise[names(pairwise) != "parent_call"]

pw_df <- tibble(
  pair = names(pairwise_clean),
  p.value = map_dbl(pairwise_clean, ~ .x[1, "Pr(>F)"]))

pw_df <- pw_df %>%
  separate(pair, into = c("Group1", "Group2"), sep = "_vs_")

pw_long <- bind_rows(
  pw_df %>%
    transmute(Group = Group1, Other = Group2, p.value),
  pw_df %>%
    transmute(Group = Group2, Other = Group1, p.value)
) %>%
  mutate(significant = p.value < 0.05)

summary_counts <- pw_long %>%
  group_by(Group) %>%
  summarise(
    n_total = n(),
    n_significant = sum(significant),
    n_not_significant = sum(!significant),
    .groups = "drop")

write.csv(pw_df, "all_pairwise_wUF_ITS1.csv", row.names = FALSE)
write.csv(summary_counts, "summary_counts_wUF_ITS1.csv", row.names = FALSE)



#PERMANOVA ANALYSIS FOR PHENOTYPE

metadata<-read_q2metadata("metadata-fields-its1.tsv")

metadata %>%
  count(Lesion_Phenotype)

# Filter samples stored at -20 C. 
metadata_filt <- metadata %>% filter(!Field %in% c("La Porte B"))
samples_keep <- metadata_filt$SampleID

# Distance matrix Bray curtis
dist_matrix<-read_qza("core-metrics-results-fields-its1/bray_curtis_distance_matrix.qza")
# OR
dist_matrix<-read_qza("core-metrics-results-fields-its1/weighted_unifrac_distance_matrix.qza")

# Convert to a distance matrix
metric_dm <- as.matrix(dist_matrix$data)
class(metric_dm)

# Filter samples filtered out in the distance matrix
metric_dm_filt <- metric_dm[rownames(metric_dm) %in% samples_keep,
                            colnames(metric_dm) %in% samples_keep]

# Align filtered metadata to filtered matrix row order
metadata_sub <- metadata_filt[match(rownames(metric_dm_filt), metadata_filt$SampleID), ]
all(rownames(metric_dm_filt) == metadata_sub$SampleID)  # Should return TRUE

# Check data
metadata_sub %>%
  count(Lesion_Phenotype)

# Model for Phenotype
adonis2(metric_dm_filt ~ Lesion_Phenotype, data = metadata_sub)

# Dispersion test for Phenotype groups

metric_dist <- as.dist(metric_dm_filt)
class(metric_dist)

metric_disp <- betadisper(metric_dist, metadata_sub$Lesion_Phenotype)
permutest(metric_disp, permutations = 999) # do not assume normality
anova(metric_disp)
TukeyHSD(metric_disp)

boxplot(metric_disp)
plot(metric_disp, cex = 1,  label = FALSE)

# Pairwise comparisons
##=====================

pairwise <- pairwise.adonis2(metric_dm_filt ~ Lesion_Phenotype, data = metadata_sub, p.adjust.m = "BH")
write.table(pairwise,"output/Phenotype_pairwise_BC_its2.csv",sep=",", row.names = TRUE)

