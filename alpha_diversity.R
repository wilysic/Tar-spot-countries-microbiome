
getwd()
setwd("C:/Users/Sandra.Gomez/Desktop/Countries_microbiome/Analysis/alpha-beta")
list.files()

install.packages('coin')
install.packages("ggpubr")
library(tidyverse)
library(qiime2R)
library(ggpubr)
library(multcompView)
library(FSA)
library(glmmTMB)
library(lme4)
library(rstatix)


# Load data

meta<-read_q2metadata("metadata-fields-its1.tsv")

evenness = read_qza("core-metrics-results-fields-its1/evenness_vector.qza")
evenness<-evenness$data %>% rownames_to_column("SampleID") # this moves the sample names to a new column that matches the metadata and allows them to be merged

observed_features = read_qza("core-metrics-results-fields-its1/observed_features_vector.qza")
observed_features<-observed_features$data %>% rownames_to_column("SampleID") # this moves the sample names to a new column that matches the metadata and allows them to be merged

shannon = read_qza("core-metrics-results-fields-its1/shannon_vector.qza")
shannon<-shannon$data %>% rownames_to_column("SampleID") # this moves the sample names to a new column that matches the metadata and allows them to be merged

faith_pd = read_qza("core-metrics-results-fields-its1/faith_pd_vector.qza")
faith_pd<-faith_pd$data %>% rownames_to_column("SampleID") # this moves the sample names to a new column that matches the metadata and allows them to be merged
faith_pd<-subset(faith_pd, select = -SampleID)
colnames(faith_pd)[1] <- "SampleID"
colnames(faith_pd)[2] <- "faith_pd"


###Alpha Diversity tables
# These tables will be merged for convenience and added to the 
# metadata table as the original tutorial was organized.

alpha_diversity = merge(x=faith_pd, y=evenness, by.x = "SampleID", by.y = "SampleID")
alpha_diversity = merge(alpha_diversity, observed_features, by.x = "SampleID", by.y = "SampleID")
alpha_diversity = merge(alpha_diversity, shannon, by.x = "SampleID", by.y = "SampleID")
meta = merge(meta, alpha_diversity, by.x = "SampleID", by.y = "SampleID")
row.names(meta) <- meta$SampleID
#meta = meta[,-1]


# Filter samples wiht less than 3 replicates and storage at -20 C. 
meta <- meta %>% filter(!Field %in% c("Tecpan", "Parramos", "La Porte B"))
meta <- meta %>% filter(!Field %in% c("La Porte B"))

## SAMPLES ARE NESTED WITHIN FIELD 

## COMPARISONS BETWEEN FIELDS 

#I do not have a random effect so a mixed model may not be necessary, or I am not
#controlling for confounding effects or non-independent variables. I have confounding effect
#but I can not control them. 

# General analysis
kruskal.test(pielou_evenness ~ Field, data=meta)

# Effect size
kruskal_effsize(meta, pielou_evenness ~ Field)

# Pairwise
FSA::dunnTest(pielou_evenness ~ Field,
              data = meta,
              method = "bh")


## COMPARISONS BETWEEN LESION PHENOTYPE 
## ===========================================================================
# phenotype and field are confounded. I could account for field as random effect
#however, most of the fields have only one lesion type so the model can not 
# distinguish between variance for field and lesion type. Again, kruskal model
# may be the most simple adequate option. 

table(meta$Field, meta$Lesion_Phenotype)
prop.table(table(meta$Field, meta$Lesion_Phenotype), 1)

model <- lmer(pielou_evenness ~ Lesion_Phenotype + (1|Field), data = meta)
summary(model)
anova(model)

model <- glmmTMB(pielou_evenness ~ Lesion_Phenotype + (1|Field),
  family = beta_family(),data = meta)
summary(model)

kruskal.test(shannon_entropy ~ Lesion_Phenotype,
             data = meta)

kruskal_effsize(meta, shannon_entropy ~ Lesion_Phenotype)

FSA::dunnTest(shannon_entropy ~ Lesion_Phenotype,
              data = meta,
              method = "bh")


## COMPARISONS BETWEEN TEMPERATURE GROUPS 
## ==========================================================================
## Temperature is at field level not at sample level, therefore, temperature is 
#confounded with field, so the variation explained by the temperature groups can 
#be also field effect so using a mixed model with field as random effect may not help. 

table(meta$Average_Temperature)
table(meta$Average_Temperature, meta$Field)

wilcox.test(shannon_entropy ~ Average_Temperature,
            data = meta)

#Effect size
wilcox_effsize(meta, shannon_entropy ~ Average_Temperature)




my_colors <- c(
  '#e31a1c', 
  '#ff7f00', '#fdbf6f', '#b15928', '#fb9a99', '#fff300', '#b2df8a', '#33a02c',
  '#55ff00', '#d7ff33', '#1f78b4', '#a6cee3', '#6a3d9a', '#cab2d6', '#d94edd',
  '#e34a33', '#ff7f00', '#a6cee3', '#1f78b4', '#31a354', '#ffff99', '#f63dfc',
  '#b2df8a', "#CD9BCD", '#6a3d9a', '#d7ff33', '#fb9a99', '#b15928', "#508578",
  '#cab2d6', '#e31a1c', '#33a02c', "#CBD588", "#5F7FC7", "orange", "#DA5724"
)




# Change x-axis labes and order 
meta$Field <- factor(meta$Field, levels = c("La Porte A","El Eno", "La Joya de los Sachas", "Mocache", "Vinces",
                                            "Pueblo Viejo","Quito A", "Quito B",  "Ibarra", "Chimaltenango", 
                                            "Patzun","Antigua Guatemala", "Cubulco", "Rabinal" ))

new_labels <- c("La Porte A"="La Porte A - Midwest", "Chimaltenango"="Chimaltenango - Central Highlands", "Patzun"="Patzun - Central Highlands",
                "Cubulco"="Cubulco - Central Highlands", "Rabinal"="Rabinal - Central Highlands", "Antigua Guatemala"="Antigua Guatemala - Central Highlands",
                "Ibarra"="Ibarra - Andean Highlands", "Quito A"="Quito A - Andean Highlands", "Quito B"="Quito B - Andean Highlands", 
                "Mocache"="Mocache - Coastal Lowlands", "Pueblo Viejo"="Pueblo Viejo - Coastal Lowlands",
                "Vinces"="Vinces - Coastal Lowlands", "El Eno"="El Eno - Amazon Region","La Joya de los Sachas"="La Joya de los Sachas - Amazon Region" )


###=================================================================
#Plot two metrics in the same plot

meta_long <- meta %>%
  pivot_longer(cols = c(faith_pd, pielou_evenness),
               names_to = "metric",
               values_to = "value")%>%
  mutate(metric = recode(metric,
                         faith_pd = "Faith PD",
                         pielou_evenness = "Pielou Evenness"))


# Function: get letters per metric
get_sig_letters <- function(data, value_col, group_col = "Field", threshold = 0.05) {
  # Dunn test
  formula <- as.formula(paste(value_col, "~", group_col))
  res <- dunnTest(formula, data = data, method = "bh")$res
  
  # Define groups consistently
  groups <- if (is.factor(data[[group_col]])) levels(data[[group_col]]) else unique(as.character(data[[group_col]]))
  
  # Init p-value matrix
  p_matrix <- matrix(NA_real_,
                     nrow = length(groups), ncol = length(groups),
                     dimnames = list(groups, groups))
  
  # Fill p-value matrix
  for (i in seq_len(nrow(res))) {
    comps <- strsplit(res$Comparison[i], "\\s*-\\s*")[[1]]  # handles "1-2" or "1 - 2"
    g1 <- comps[1]; g2 <- comps[2]
    p <- res$P.adj[i]
    p_matrix[g1, g2] <- p
    p_matrix[g2, g1] <- p
  }
  
  # Get significance letters
  letters <- multcompLetters(p_matrix, threshold = threshold)$Letters
  
  # Map letters back to groups
  letters_df <- tibble(Group = names(letters),
                       label = unname(letters))
  
  # Get max values per group for label placement
  y_positions <- data %>%
    group_by(.data[[group_col]]) %>%
    summarise(max_value = max(.data[[value_col]], na.rm = TRUE), .groups = "drop") %>%
    rename(Group = 1) %>%
    left_join(letters_df, by = "Group") %>%
    mutate(metric = recode(value_col,
                           faith_pd = "Faith PD",
                           pielou_evenness = "Pielou Evenness"))
  
  return(y_positions)
}

# Compute letters for both metrics

y_faith  <- get_sig_letters(meta, "faith_pd")
y_pielou <- get_sig_letters(meta, "pielou_evenness")

# Combine
y_positions <- bind_rows(y_faith, y_pielou)

print(y_pielou)
# Plot

# Custom labels and vline positions, ONLY for the Field plot
vline_positions <- c(1.5, 9.5)  # adjust based on actual sample ordering


# Count samples per field
field_counts <- meta_long %>%
  distinct(SampleID, Field) %>%   # avoids double-counting across metrics
  count(Field)

# Create labels like "Field1\n(n = 12)"
x_labels_n <- setNames(
  paste0("n=", field_counts$n),
  field_counts$Field
)

combined_plot <- ggplot(meta_long, aes(x = Field, y = value, fill = factor(Field))) +
  geom_boxplot() +
  geom_vline(xintercept = vline_positions, linewidth = 0.2) + #ONLY for Field
  scale_x_discrete(labels = x_labels_n) + #ONLY for Field
  scale_fill_manual(values = my_colors, labels = new_labels) +
  theme_q2r() +
  theme(
    axis.ticks.x = element_blank(),
    axis.title.x = element_text(size = 6),
    axis.title.y = element_text(size = 8),
    axis.text.x = element_text(size = 7, angle = 45, vjust = 1, hjust = 1),
    legend.title = element_text(size = 8),
    legend.text = element_text(size = 7),
    legend.key.size = unit(0.4, "cm"),
    #plot.title = element_text(size = 12, face = "bold", hjust = 0.5),
    strip.text = element_text(size = 8, face = "bold"),
    panel.border = element_rect(linewidth = 0.3)
  ) +
  guides(fill = guide_legend(title = "Location - Region")) +
  labs(y = "Alpha Diversity Index", x = " ")+ 
  facet_wrap(~ metric, scales = "free_y", nrow = 1) +
  geom_text(
    data = y_positions,
    aes(x = Group, y = max_value * 1.05, label = label),
    inherit.aes = FALSE, size = 2.5)+
  annotate("text", x = 1, y = -Inf, label = "U.S.", vjust = -0.5, size = 2.5) +
  annotate("text", x = 5, y = -Inf, label = "Ecuador", vjust = -0.5, size = 2.5) +
  annotate("text", x = 12, y = -Inf, label = "Guatemala", vjust = -0.5, size = 2.5) +
  coord_cartesian(clip = "off")

# Save
ggsave("output/alpha_diversity_by_Field_ITS2.png", combined_plot, height = 4, width = 8)
ggsave(filename = "alpha_diversity_by_Field_ITS1-november.pdf", plot = combined_plot, device = "pdf",
       width = 7, height = 3, units = "in" )

## =========================================================================

# GRAPH FOR LESION PHENOTYPE
# Run the meta_long and get_sig_letters fuctions. Only change the variable in the get_sig_letters.

# Count samples per field
phenotype_counts <- meta_long %>%
  distinct(SampleID, Lesion_Phenotype) %>%   # avoids double-counting across metrics
  count(Lesion_Phenotype)

# Create labels like "Field1\n(n = 12)"
x_labels_n <- setNames(
  paste0("n = ", phenotype_counts$n),
  phenotype_counts$Lesion_Phenotype
)

# RUN get_sig_letters fuction

combined_plot <- ggplot(meta_long, aes(x = Lesion_Phenotype, y = value, fill = factor(Lesion_Phenotype))) +
  geom_boxplot(outlier.size = 0.4,  outlier.alpha = 0.9 ) +
  scale_fill_manual(values = my_colors) +
  scale_x_discrete(labels = x_labels_n) + 
  theme_q2r() +
  theme(
    axis.ticks.x = element_blank(),
    #axis.title.x = element_text(size = 8, face = "bold"),
    axis.title.y = element_text(size = 7),
    axis.text.x = element_text(size = 5),
    legend.title = element_text(size = 7),
    legend.text = element_text(size = 6),
    legend.key.size = unit(0.4, "cm"),
    #plot.title = element_text(size = 12, face = "bold", hjust = 0.5),
    strip.text = element_text(size = 7, face = "bold"),
    panel.border = element_rect(linewidth = 0.3)
  ) +
  guides(fill = guide_legend(title = "Lesion Phenotype")) +
  labs(y = "Alpha Diversity Index", x = " ")+ 
  facet_wrap(~ metric, scales = "free_y", nrow = 1) +
  geom_text(
    data = y_positions,
    aes(x = Group, y = max_value * 1.05, label = label),
    inherit.aes = FALSE,
    size = 2
  )

# Save
ggsave("output/alpha_diversity_by_group-its2.png", combined_plot, height = 4, width = 5)
ggsave(filename = "alpha_diversity_by_Phenotype_ITS2f.pdf", plot = combined_plot, device = "pdf",
       width = 3.25, height = 2, units = "in" )
