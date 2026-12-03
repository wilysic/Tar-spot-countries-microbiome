
library(qiime2R)
library(phyloseq)
library(tidyverse)
library(dplyr)
library(ggplot2)

getwd()
setwd("C:/Users/PC/Desktop/Countries_microbiome/Analysis/Bar-plots-R")
list.files()

if(!dir.exists("output"))
  dir.create("output")
  
# Importing data

physeq <- qza_to_phyloseq(
  features="table-merged-modified-its1.qza",
  #tree="rooted-tree.qza",
  taxonomy = "taxonomy-merged-modified-its1.qza",
  metadata = "metadata-fields-its1.tsv"
)

asv_table <- data.frame(otu_table(physeq), check.names = F)
metadata <- data.frame(sample_data(physeq), check.names = F)
taxonomy <- data.frame(tax_table(physeq), check.names = F)
#-------------------------------------------------------------

#Clean up taxonomy
head(taxonomy)
tax.clean <- taxonomy

# ASVs that are unclassified at any level are  classified as the lowest taxonomic 
# level for which there is a classification.

tax.clean[is.na(tax.clean)] <- ""
for (i in 1:nrow(tax.clean)){
  if (tax.clean[i,2] == ""){
    kingdom <- paste("uncl_", tax.clean[i,1], sep = "")
    tax.clean[i, 2:7] <- kingdom
  } else if (tax.clean[i,3] == ""){
    phylum <- paste("uncl_", tax.clean[i,2], sep = "")
    tax.clean[i, 3:7] <- phylum
  } else if (tax.clean[i,4] == ""){
    class <- paste("uncl_", tax.clean[i,3], sep = "")
    tax.clean[i, 4:7] <- class
  } else if (tax.clean[i,5] == ""){
    order <- paste("Uncl. ", tax.clean[i,4], sep = "")
    tax.clean[i, 5:7] <- order
  } else if (tax.clean[i,6] == ""){
    family <- paste("uncl ", tax.clean[i,5], sep = "")
    tax.clean[i, 6:7] <- family
  } else if (tax.clean[i,7] == ""){
    tax.clean$Species[i] <- paste("uncl_",tax.clean$Genus[i], sep = "_")
  }
}


# Taxa Bar Plot
# Assign the edited and formatted tables as variables to be feed into phyloseq

OTU.physeq = otu_table(as.matrix(asv_table), taxa_are_rows=TRUE)
tax.physeq = tax_table(as.matrix(tax.clean))    
meta.physeq = sample_data(metadata)

# Merge these into an object of class phyloseq.

physeq_bar_plot = phyloseq(OTU.physeq, tax.physeq, meta.physeq)

# Set colors for plotting
# ITS2
my_colors <- c('#1f78b4',	'#a6cee3',	'#33a02c',	'#cab2d6',	'#ffcc00', 	'#ff7f00',
               '#00ff00',	'#004616',	'#ffff99',	'#ff9999',  '#42aaff',	'#FF6EB4', 	
               '#6a3d9a',	'#D1A33D',  '#66ffff',  '#DA5724',	'#e31a1c',	'#5F7FC7',
               'black',  	'#fdbf6f',  'gray', '#ff99ff',	'#652926',	'#5E738F',	'#8A7C64',
               '#8569D5', '#C84248',	'#AD6F3B',	'#599861', '#D14285','#0000ff'	)


# ITS1
my_colors <- c('#1f78b4',	'#a6cee3',	'#33a02c',	'#cab2d6',	'#ffcc00', 	'#004616',
               '#ffff99',	'#ff7f00',	'#ff9999',  '#6a3d9a',	'#00ff00',	'#FF6EB4', 
               '#42aaff',	'#DA5724',	'#66ffff',  '#D1A33D', 	'#fdbf6f',  'black',  
               '#e31a1c',	'#5F7FC7', 'gray',	'#5E738F',	'#ff99ff',	'#652926',	'#C84248',	 
               '#8569D5', '#8A7C64',	'#AD6F3B',	'#599861', 		'#D14285')



#Field and Group all samples collapsed                      
my_column_ordered <- c("U.S.-LPA-P1-1",	"U.S.-LPA-P1-2",	"U.S.-LPA-P1-3",	"U.S.-LPA-P1-4",	"U.S.-LPA-P1-5",
                       "U.S.-LPA-P1-6",	"U.S.-LPA-P1-7",	"U.S.-LPA-P1-8",	"U.S.-LPA-P1-9",	"U.S.-LPA-P1-10",	
                       "U.S.-LPB-P1-1",	"U.S.-LPB-P1-5",	"U.S.-LPB-P1-6",	"U.S.-LPB-P1-7",	"U.S.-LPB-P1-8",
                       "U.S.-LPB-P1-10",	"U.S.-LPB-P1-11",	"U.S.-LPB-P1-12",	"ECU-QUA-P1-1",	"ECU-QUA-P1-2",	
                       "ECU-QUA-P1-3",	"ECU-QUA-P1-4",	"ECU-QUB-P1-1",	"ECU-QUB-P1-2",	"ECU-QUB-P1-4",
                       "ECU-QUB-P1-5",	"GTM-SD-P1-1",	"GTM-SD-P1-2",	"GTM-SD-P1-3",	"GTM-CH-P1-1",
                       "GTM-CH-P1-2",	"GTM-CH-P1-3",	"GTM-TE-P1-1",	"GTM-TE-P1-2",	"GTM-PA-P1-1",
                       "GTM-PT-P1-2",	"U.S.-LPB-P2-2",	"U.S.-LPB-P2-3",	"U.S.-LPB-P2-4",	"U.S.-LPB-P2-9",
                       "ECU-IB-P2-1",	"ECU-IB-P2-2",	"ECU-IB-P2-3",	"ECU-IB-P2-4",	"ECU-PV-P2-1",	
                       "ECU-PV-P2-2",	"ECU-PV-P2-3",	"ECU-QUB-P2-3",	"GTM-PT-P2-1",	"GTM-PT-P2-3",
                       "ECU-EN-P3-1",	"ECU-EN-P3-2",	"ECU-EN-P3-3",	"ECU-EN-P3-4",	"ECU-EN-P3-5",
                       "ECU-JS-P3-1",	"ECU-JS-P3-2",	"ECU-JS-P3-3",  "ECU-JS-P3-4",	"ECU-JS-P3-5",
                       "ECU-VI-P3-1",	"ECU-VI-P3-2",	"ECU-VI-P3-3",	"ECU-VI-P3-4",	"ECU-MO-P3-1",	
                       "ECU-MO-P3-2",	"ECU-MO-P3-3",  "GTM-RA-P3-1",	"GTM-RA-P3-2",	"GTM-RA-P3-3",
                       "GTM-CU-P3-1",	"GTM-CU-P3-2",	"GTM-CU-P3-3")

# PARAMETERS

ml <- "Genus"
x_var <- "NameAll"  
facet_var <- "Lesion_type"

abund_filter <- 0.135   

# Melt phyloseq

df <- physeq_bar_plot %>%
  tax_glom(taxrank = ml, NArm = FALSE) %>%
  transform_sample_counts(function(x) x / sum(x)) %>%
  psmelt()

# Identify taxa to KEEP

taxa.keep <- df %>%
  group_by(.data[[ml]]) %>%
  summarise(max_abund = max(Abundance), .groups = "drop") %>%
  filter(max_abund > abund_filter) %>%
  pull(.data[[ml]])


# Collapse others

df_collapsed <- df %>%
  mutate(
    Genus = ifelse(.data[[ml]] %in% taxa.keep,
                       as.character(.data[[ml]]),
                       "Other")
  ) %>%
  group_by(Sample, Region, Genus, .data[[x_var]], .data[[facet_var]]) %>%
  summarise(Abundance = sum(Abundance), .groups = "drop")


# Factor handling

df_collapsed[[facet_var]] <- factor(
  df_collapsed[[facet_var]],
  levels = c("Phenotype 1", "Phenotype 2", "Phenotype 3")
)

if (x_var == "NameAll") {
  df_collapsed[[x_var]] <- factor(
    df_collapsed[[x_var]],
    levels = my_column_ordered
  )
}

# Put "Other" at the bottom of the stack

taxa_levels <- df_collapsed %>%
  group_by(Genus) %>%
  summarise(mean_abund = mean(Abundance)) %>%
  arrange(desc(mean_abund)) %>%
  pull(Genus)

taxa_levels <- c(setdiff(taxa_levels, "Other"), "Other")

df_collapsed$Genus <- factor(df_collapsed$Genus, levels = taxa_levels)


# Add symbols to identify the regions

region_symbol <- c(
  "Central Highlands, Guatemala" = "\u25b2",  # ▲ filled triangle up
  "Andean Highlands, Ecuador"    = "\u25a0",  # ■ filled square
  "Coastal Lowlands, Ecuador"    = "\u25a1",  # ◆ filled diamond  
  "Amazon, Ecuador"              = "\u25cf",  # ● filled circle
  "Midwest, U.S."                = "\u2666"   # ★ filled star
)

# Build a named vector: NameAll -> "symbol stripped_label"

label_lookup <- df_collapsed %>%
  distinct(.data[[x_var]], Region) %>%
  mutate(
    stripped = gsub("-P[0-9]+-", "-", .data[[x_var]]),
    symbol   = region_symbol[as.character(Region)],
    label    = paste0(symbol, " ", stripped)
  ) %>%
  select(.data[[x_var]], label) %>%
  deframe()  # named vector: NameAll -> label

# Plot

p <- ggplot(
  df_collapsed,
  aes(x = .data[[x_var]], y = Abundance, fill = Genus)
) +
  geom_bar(stat = "identity", position = position_stack(reverse = TRUE)) +
  scale_fill_manual(values = my_colors) +
  scale_x_discrete(labels = label_lookup) +  
  facet_grid(
    as.formula(paste("~", facet_var)),
    scales = "free_x",
    space = "free_x"
  ) +
  coord_cartesian(ylim = c(0, 1), clip = "off") +
  theme_classic() +
  theme(
    axis.text.x  = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6),
    axis.text.y  = element_text(size = 6), 
    axis.title.x = element_text(size = 8), 
    axis.title.y = element_text(size = 8),
    legend.title = element_text(size = 8, face = "bold"),
    legend.text  = element_text(size = 7),
    legend.key.size = unit(0.2, "cm"),
    legend.margin      = margin(0, 0, 0, -6),
    strip.background  = element_rect(fill = "white", color = "black", linewidth = 0.5),
    strip.text       = element_text(size = 8)
  ) +
  ylab("Relative Abundance (%)") +
  xlab("Field Location") +
  guides(fill = guide_legend(ncol = 1, reverse = TRUE)) +
  labs(caption = paste(paste(region_symbol, names(region_symbol)), collapse = "   ")) +
  theme(plot.caption = element_text(hjust = 0.5, size = 7, face = "bold"))


p

ggsave("Genus-taxa-ITS1.pdf", plot = p, width = 7, height = 4, device = cairo_pdf)
ggsave("BarPlots_ITS2-november.svg", plot = p, width = 7, height = 4, device = "svg")

