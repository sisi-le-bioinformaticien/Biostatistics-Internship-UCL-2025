if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("phyloseq", "microbiome", "ComplexHeatmap"), update = FALSE)

install.packages("remotes")
remotes::install_github("david-barnett/microViz")

BiocManager::install("phyloseq")
install.packages("patchwork")
install.packages("VennDiagram")
install.packages("tidyverse")
install.packages("RTools")
library(VennDiagram)
library(phyloseq)
library(ggplot2)
library(pheatmap)
library(vegan)
library(patchwork)
library(microViz)
library(dplyr)
library(tidyr)
library(tidyverse)


# Chargement des données dans R

rm(list = ls())  # Remove all objects in the environment
gc()  # Ca
setwd("C:/Users/simon/OneDrive/Bureau/ULB/MA2/STAGE UCL/scripts")

dfWG <- read.table('./data/freshlactinv_virgo2.summary.NR.txt')

dim(dfWG)
dfWG$V1 #print gene id's

physeq_obj <- readRDS('./data/phyloseq_object_20231214.Rds')
physeq_obj




dfOTU <- as.data.frame(otu_table(physeq_obj))
dftax <- as.data.frame(tax_table(physeq_obj))
dfsample <- as.data.frame(sample_data(physeq_obj))

new_row_names <- rownames(dfOTU)
converted_ids <- gsub("\\.", "_", sub("\\.rcbc.*", "", new_row_names))
rownames(dfOTU) <- converted_ids
df_16s = t(dfOTU)

df_shotgun <- read.csv('./data/freshlactinv_virgo2_metagenomic_taxa.csv')
new_virgo_names <- colnames(df_shotgun)
colnames(df_shotgun) <- gsub("^X", "", colnames(df_shotgun))

# Task 1.0.0 - Compute a dictionary to align the species in both experiments 
#GENUS + SPECIES
seq_list <- rownames(dftax) 
species_list <- dftax$Species  
genus_list <- dftax$Genus  
sequence_mapping_df <- data.frame(
  Sequence = seq_list, 
  Species = species_list, 
  Genus = genus_list, 
  stringsAsFactors = FALSE
)

df_16s <- as.data.frame(t(dfOTU))
df_16s_expanded <- data.frame()
genus_species_list <- list()

for (seq in rownames(df_16s)) {
  species <- sequence_mapping_df[sequence_mapping_df$Sequence == seq, "Species"]
  genus <- sequence_mapping_df[sequence_mapping_df$Sequence == seq, "Genus"]
  
  if (grepl("Genus|Family|Class", species)) {
    new_rowname <- gsub(" ", "_", genus)
  } else {
    new_rowname <- paste(gsub(" ", "_", genus), gsub(" ", "_", species), sep = "_")
  }
  
  genus_row <- df_16s[seq, , drop = FALSE]
  genus_row$rownames <- new_rowname
  genus_species_list <- rbind(genus_species_list,new_rowname)
  df_16s_expanded <- rbind(df_16s_expanded, genus_row)
}
sequence_mapping_df$Genus_Species <- genus_species_list

df_16s <- df_16s_expanded

# Dico supplementaire
sixteenS_labels <- df_16s$rownames
sixteenS_sequences <- rownames(df_16s)
shotgun_labels <- df_shotgun$Taxa
shotgun_sequences <- shotgun_labels
common_taxa <- intersect(sixteenS_labels, shotgun_labels)
sixteenS_only <- setdiff(sixteenS_labels, shotgun_labels)
shotgun_only <- setdiff(shotgun_labels, sixteenS_labels)
all_taxa <- unique(c(sixteenS_labels, shotgun_labels))  

taxonomic_dictionary <- data.frame(
  Official_name = all_taxa,
  SixteenS_Sequence = NA, 
  Shotgun_Sequence = NA,  
  Presence = NA,  
  stringsAsFactors = FALSE
)
shotgun_labels <- sort(shotgun_labels)

for (taxa in all_taxa) {
  if (taxa %in% sixteenS_labels) {
    taxonomic_dictionary$SixteenS_Sequence[taxonomic_dictionary$Official_name == taxa] <- taxa
  }
  if (taxa %in% shotgun_labels) {
    taxonomic_dictionary$Shotgun_Sequence[taxonomic_dictionary$Official_name == taxa] <- taxa
  }
  
  if (taxa %in% common_taxa) {
    taxonomic_dictionary$Presence[taxonomic_dictionary$Official_name == taxa] <- "Both_present" 
  } else if (taxa %in% sixteenS_only) {
    taxonomic_dictionary$Presence[taxonomic_dictionary$Official_name == taxa] <- "16s_Only" 
  } else if (taxa %in% shotgun_only) {
    taxonomic_dictionary$Presence[taxonomic_dictionary$Official_name == taxa] <- "Shotgun_only"  
  }
}

output_file_path <- "taxonomic_dictionary.csv"

write.csv2(taxonomic_dictionary, file = "taxonomic_dictionary.csv", row.names = FALSE)

# ONLY GENUS
seq_list <- rownames(dftax) 
genus_species_list <- dftax$Genus_Species  
genus_list <- dftax$Genus  
sequence_mapping_df <- data.frame(
  Sequence = seq_list, 
  Genus_Species = genus_species_list, 
  Genus = genus_list, 
  stringsAsFactors = FALSE
)
df_16s <- as.data.frame(t(dfOTU))
df_16s_expanded <- data.frame()

for (seq in rownames(df_16s)) {
  #genus_species <- sequence_mapping_df[sequence_mapping_df$Sequence == seq, "Genus_Species"]
  genus <- sequence_mapping_df[sequence_mapping_df$Sequence == seq, "Genus"]
  
  #original_row <- df_16s[seq, , drop = FALSE]
  #original_row$rownames <- gsub(" ", "_", genus_species)
  
  genus_row <- df_16s[seq, , drop = FALSE]
  genus_row$rownames <- gsub(" ", "_", genus)
  
  df_16s_expanded <- rbind(df_16s_expanded,genus_row)
}
df_16s <- df_16s_expanded
df_16s$rownames <- sub("_.*", "", df_16s$rownames)
df_shotgun$Taxa <- sub("_.*", "", df_shotgun$Taxa)

# Task 1.0.1 - Compute a dictionary to align the sample data in both experiments  

dfsample <- as.data.frame(sample_data(physeq_obj))

sample_ids <- new_row_names 
visit_labels <- dfsample$visit_label  
control_labels <- dfsample$TRT01P  


process_id <- function(id) {
  parts <- strsplit(id, "_")[[1]]  
  without_last <- parts[1:(length(parts) - 1)]  
  paste0(without_last, collapse = "")  
}

visit_control_mapping_df <- data.frame(
  Sample_ID = sample_ids,
  Visit_Label = visit_labels[match(sample_ids, rownames(dfsample))],  # Matching the sample IDs
  Control = control_labels[match(sample_ids, rownames(dfsample))],  # Matching the sample IDs
  stringsAsFactors = FALSE
)
ids <- visit_control_mapping_df$Sample_ID
converted_ids <- gsub("\\.", "_", sub("\\.rcbc.*", "", ids))
visit_control_mapping_df$Sample_ID <- converted_ids

visit_control_mapping_df$IndividualID <- sapply(visit_control_mapping_df$Sample_ID, process_id)
head(visit_control_mapping_df)

# Apply the function to each ID
processed_ids <- sapply(ids, process_id)

# View the result
processed_ids


# Task 1.1 - Compare 16sRNA and whole metagenome results for common samples 
eps <- 1e-10
df_16s_numeric <- df_16s[, sapply(df_16s, is.numeric)] 
df_16s_rel_abund <- sweep(df_16s_numeric, 2, colSums(df_16s_numeric) + eps, "/")
df_16s_rel_abund$rownames <- df_16s$rownames
df_16s_rel_abund[is.na(df_16s_rel_abund)] <- 0

df_16s_aggregated <- aggregate(. ~ rownames, data = df_16s_rel_abund, FUN = sum)
df_shotgun_aggregated <- aggregate(. ~ Taxa, data = df_shotgun, FUN = sum)

df_16s_numeric <- df_16s_aggregated[, sapply(df_16s_aggregated, is.numeric)] 
df_shotgun_numeric <- df_shotgun_aggregated[, sapply(df_shotgun_aggregated, is.numeric)] 
rownames(df_16s_numeric) <-  df_16s_aggregated$rownames
rownames(df_shotgun_numeric) <-  df_shotgun_aggregated$Taxa

v1 <- colnames(df_16s_numeric)  
v2 <- colnames(df_shotgun_numeric) 

common_ids <- intersect(v1, v2)
only_in_v1 <- setdiff(v1, v2)
only_in_v2 <- setdiff(v2, v1)

total_abundance <- sum(df_16s_numeric) + sum(df_shotgun_numeric)

rel_abund_common <- (sum(df_16s_numeric[, colnames(df_16s_numeric) %in% common_ids]) + 
                       sum(df_shotgun_numeric[, colnames(df_shotgun_numeric) %in% common_ids])) / total_abundance * 100
rel_abund_only_in_v1 <- sum(df_16s_numeric[, colnames(df_16s_numeric) %in% only_in_v1]) / total_abundance * 100
rel_abund_only_in_v2 <- sum(df_shotgun_numeric[, colnames(df_shotgun_numeric) %in% only_in_v2]) / total_abundance * 100

venn.plot <- venn.diagram(
  x = list("V1" = v1, "V2" = v2),
  filename = NULL,
  output = FALSE,
  main = "comparaison of 16sRNA and whole metagenome sample id's",
  fill = c("#E69F00", "#56B4E9"), 
  alpha = 0.5,  
  lty = "solid",  
  lwd = 2, 
  col = "black",  
  cex = 2,  
  fontface = "bold", 
  label.col = c("white", "white", "white"),
  cat.cex = 1,  
  cat.col = c("#E69F00", "#56B4E9"), 
  cat.pos = c(-20, 20), 
  cat.dist = c(0.05, 0.05),  
  print.mode = c("percent", "raw"),  
  scaled = FALSE  
)
grid.draw(venn.plot)
grid.text(paste0("Common abundance: ", round(rel_abund_common, 2), "%"), x = 0.5, y = 0.55, gp = gpar(fontsize = 12))
grid.text(paste0("16S abundance: ", round(rel_abund_only_in_v1, 2), "%"), x = 0.3, y = 0.2, gp = gpar(fontsize = 12))
grid.text(paste0("Shotgun abundance: ", round(rel_abund_only_in_v2, 2), "%"), x = 0.7, y = 0.2, gp = gpar(fontsize = 12))


# Task 1.2 -  Compare 16sRNA and whole metagenome  results for common bacterial presence/absence 
v1 <- sort(df_16s_aggregated$rownames)
v2 <- sort(df_shotgun_aggregated$Taxa)

common_ids <- intersect(v1, v2)
only_in_v1 <- setdiff(v1, v2)
only_in_v2 <- setdiff(v2, v1)

total_abundance <- sum(df_16s_numeric) + sum(df_shotgun_numeric)
rel_abund_common <- (sum(df_16s_numeric[rownames(df_16s_numeric) %in% common_ids, ]) + 
                       sum(df_shotgun_numeric[rownames(df_shotgun_numeric) %in% common_ids, ])) / total_abundance * 100

rel_abund_only_in_v1 <- sum(df_16s_numeric[rownames(df_16s_numeric) %in% only_in_v1, ]) / total_abundance * 100
rel_abund_only_in_v2 <- sum(df_shotgun_numeric[rownames(df_shotgun_numeric) %in% only_in_v2, ]) / total_abundance * 100


# Plot the Venn diagram with relative abundance percentages
venn.plot <- venn.diagram(
  x = list("16S" = v1, "Shotgun" = v2),
  filename = NULL,
  output = TRUE,
  main = "Comparing Relative Abundance between 16S and Shotgun",
  fill = c("#669600", "#FFCFEF"), 
  alpha = 0.5,  
  lty = "solid",  
  lwd = 2, 
  col = "black",  
  cex = 2,  
  fontface = "bold", 
  label.col = c("white", "white", "white"),
  cat.cex = 1,  
  cat.col = c("#669600", "#FFCFEF"), 
  cat.pos = c(-20, 20), 
  cat.dist = c(0.05, 0.05),  
  print.mode = c("percent", "raw"),  
  scaled = FALSE  
)

grid.draw(venn.plot)
grid.text(paste0("Common abundance: ", round(rel_abund_common, 2), "%"), x = 0.5, y = 0.55, gp = gpar(fontsize = 12))
grid.text(paste0("16S abundance: ", round(rel_abund_only_in_v1, 2), "%"), x = 0.3, y = 0.2, gp = gpar(fontsize = 12))
grid.text(paste0("Shotgun abundance: ", round(rel_abund_only_in_v2, 2), "%"), x = 0.7, y = 0.2, gp = gpar(fontsize = 12))

# Task 1.3  - Whole metagenome data visualisation with Microviz plotting (PCA)
pseq <- physeq_obj %>%
  tax_fix() %>%
  phyloseq_validate()

pseq_clean <- pseq %>%
  tax_transform("normalize",chain=TRUE) %>%
  prune_samples(sample_sums(.) > 0, .)

pseq_dist <- pseq_clean %>%
  dist_calc(dist = "bray")

any_negatives <- any(otu_table(pseq_clean) < 0)
print(any_negatives)

pseq_ord <- pseq_dist %>%
  ord_calc(method = "PCoA")

microViz::ord_plot(pseq_ord)

plot_heatmap(pseq_dist)

all_sequences <- taxa_names(physeq_obj)
all_taxa <- list()
for (seq in all_sequences) {
  genus <- sequence_mapping_df[sequence_mapping_df$Sequence == seq, "Genus"]
  all_taxa <- rbind(all_taxa,genus)
}
binary_vector <- all_taxa %in% rownames(df_16s_subset)
print(binary_vector)
physeq_filtered <- prune_taxa(binary_vector, physeq_obj)
 

pseq_ord_pca <- physeq_filtered %>%
  tax_transform(rank = "Genus", trans = "identity") %>%  
  ord_calc(method = "PCA")
pca_plot <- pseq_ord_pca %>%
  ord_plot(
    axes = c(1, 2),   
    colour = "visit_label", 
    fill = "visit_label", 
    shape = "circle",                    
    alpha = 0.7,                         
    size = 2,                            
    plot_taxa = 1:10,                     
    tax_vec_length = 0.625,              
    tax_lab_style = tax_lab_style(        
      max_angle = 90,                    
      aspect_ratio = 1,                   
      size=3,
      alpha=0.7
    ),
    auto_caption = 8                     
  )
customised_pca_plot <- pca_plot +
  stat_ellipse(aes(linetype = visit_label, colour = visit_label), linewidth = 0.3) +  
  scale_colour_brewer(palette = "Set1") +     
  theme(legend.position = "bottom") +         
  coord_fixed(ratio = 1, clip = "off")       

print(customised_pca_plot)



# Customize the PCA plot with ellipses and colour
customised_pca_plot <- pca_plot +
  stat_ellipse(aes(linetype = visit_label, colour = visit_label), linewidth = 0.3) +  
  scale_colour_brewer(palette = "Set1") +     
  theme(legend.position = "bottom") +         
  coord_fixed(ratio = 1, clip = "off")       

# Print the customized PCA plot
print(customised_pca_plot)


# Task 1.4.1  - shotgun metagenome data visualisation with Microviz (PCA)


sample_ids <- colnames(df_shotgun_numeric)

filtered_metadata <- visit_control_mapping_df[visit_control_mapping_df$Sample_ID %in% sample_ids, ]
rownames(filtered_metadata) <- filtered_metadata$Sample_ID

sample_data_shotgun <- sample_data(filtered_metadata)

otu_table_shotgun <- otu_table(as.matrix(df_shotgun_numeric), taxa_are_rows = TRUE)

physeq_shotgun <- phyloseq(otu_table_shotgun, sample_data_shotgun)


pseq_ord_pca <- physeq_shotgun %>%
  ord_calc(method = "PCA")  # Perform PCA
pca_plot <- pseq_ord_pca %>%
  ord_plot(
    axes = c(1, 2),   
    colour = "Visit_Label",  # Adjust based on your actual metadata
    fill = "Visit_Label",    # Adjust based on your actual metadata
    shape = "circle",                    
    alpha = 0.7,                         
    size = 2,  
    plot_taxa = 1:10,                     
    tax_vec_length = 0.625, 
    tax_lab_style = tax_lab_style(        
      max_angle = 90,                    
      aspect_ratio = 1,                   
      size = 3,
      alpha = 0.7
    ),
    auto_caption = 8                     
  )

customised_pca_plot <- pca_plot +
  stat_ellipse(aes(linetype = Visit_Label, colour = Visit_Label), linewidth = 0.3) +  
  scale_colour_brewer(palette = "Set1") +     
  theme(legend.position = "bottom") +         
  coord_fixed(ratio = 1, clip = "off")       

print(customised_pca_plot)


# microviz analysis of rds file (PCA) -

physeq_obj %>%
  tax_transform(rank = "Genus", trans = "log10p") %>%
  ord_calc(
    method = "auto"
  ) %>% 
  ord_plot(
    axes = c(1, 2),
    colour = "visit_label", fill = "visit_label",
    shape = "circle", alpha = 0.5,
    size = 2
  )

#ord_explore(pseq)



# Task 1.4 - Harmonizing the two datasets for unbaised comparaison and computing correlation (Spearman, Pearson)

# Compute relative abundance for each sample (columns sum to 1)
eps <- 1e-10
df_16s_numeric <- df_16s[, sapply(df_16s, is.numeric)]  
df_16s_rel_abund <- sweep(df_16s_numeric, 2, colSums(df_16s_numeric) + eps, "/")
df_16s_rel_abund$rownames <- df_16s$rownames
df_16s_rel_abund[is.na(df_16s_rel_abund)] <- 0



# Sum over all samples for each species in df_16s and df_shotgun
df_16s_aggregated <- aggregate(. ~ rownames, data = df_16s_rel_abund, FUN = sum)
df_shotgun_aggregated <- aggregate(. ~ Taxa, data = df_shotgun, FUN = sum)

# Find common species names between df_16s and df_shotgun
common_species <- intersect(df_16s_aggregated$rownames, df_shotgun_aggregated$Taxa)
df_16s_subset <- df_16s_aggregated[df_16s_aggregated$rownames %in% common_species, ]
df_shotgun_subset <- df_shotgun_aggregated[df_shotgun_aggregated$Taxa %in% common_species, ]
rownames(df_16s_subset) <- df_16s_subset$rownames
rownames(df_shotgun_subset) <- df_shotgun_subset$Taxa
df_16s_subset <- df_16s_subset[order(df_16s_subset$rownames), ]
df_shotgun_subset <- df_shotgun_subset[order(df_shotgun_subset$Taxa), ]

#  Find common patient IDs (column names) between the two dataframes
common_patients <- intersect(colnames(df_16s_subset), colnames(df_shotgun_subset))
df_16s_subset <- df_16s_subset[, common_patients]
df_shotgun_subset <- df_shotgun_subset[, common_patients]
df_16s_subset <- df_16s_subset[, order(colnames(df_16s_subset))]
df_shotgun_subset <- df_shotgun_subset[, order(colnames(df_shotgun_subset))]

# Transform data for heatmap
df_16s_numeric <- df_16s_subset[, sapply(df_16s_subset, is.numeric)]  
df_shotgun_numeric <- df_shotgun_subset[, sapply(df_shotgun_subset, is.numeric)] 
dim(df_16s_numeric)
dim(df_shotgun_numeric)
colSums(df_16s_numeric)
colSums(df_shotgun_numeric)


#visualise data
pheatmap(df_16s_numeric, cluster_rows = F, cluster_cols = F)
pheatmap(df_shotgun_numeric, cluster_rows = F, cluster_cols = F)


# Initialize an empty matrix to store the correlations
compute_cor_matrix <- function(common_features,df1, df2){
  num_common_feature <- length(common_features)
  cor_matrix_square_pearson <- matrix(0, nrow = num_common_feature, ncol = num_common_feature)
  cor_matrix_square_spearman <- matrix(0, nrow = num_common_feature, ncol = num_common_feature)
  
  cor_matrix_square_pearson[is.na(cor_matrix_square_pearson)] <- 0
  cor_matrix_square_spearman[is.na(cor_matrix_square_spearman)] <- 0
  
  rownames(cor_matrix_square_pearson) <- common_features
  colnames(cor_matrix_square_pearson) <- common_features
  rownames(cor_matrix_square_spearman) <- common_features
  colnames(cor_matrix_square_spearman) <- common_features
  
  
  # Calculate the correlation for each common feature across the two datasets
  for (i in 1:num_common_feature) {
    for (j in 1:num_common_feature) {
      cor_matrix_square_pearson[i, j] <- cor(df1[,i], df2[,j], method = "pearson")
    }
  }
  for (i in 1:num_common_feature) {
    for (j in 1:num_common_feature) {
      cor_matrix_square_spearman[i, j] <- cor(df1[,i], df2[,j], method = "spearman")
    }
  }
  
  cor_matrix_square_pearson[is.na(cor_matrix_square_pearson)] <- 0
  cor_matrix_square_spearman[is.na(cor_matrix_square_spearman)] <- 0
  cor_matrix_square_pearson[!is.finite(cor_matrix_square_pearson)] <- 0
  cor_matrix_square_spearman[!is.finite(cor_matrix_square_spearman)] <- 0
  
  breaks_pearson <- c(seq(min(cor_matrix_square_pearson),0,  length.out = 26), 
                      seq(0.000001, max(cor_matrix_square_pearson), length.out = 25))
  breaks_spearman <- c(seq(min(cor_matrix_square_spearman), 0, length.out = 26), 
                       seq(0.0000001, max(cor_matrix_square_spearman), length.out = 25))

  
  heatmap_pearson <- pheatmap(cor_matrix_square_pearson,
           display_numbers = F,   
           number_format = "%.2f",          
           color = colorRampPalette(c("blue", "white", "red"))(50), 
           breaks = breaks_pearson,
           fontsize = 3,                
           fontsize_number = 8,                       
           main = "Global Pearson Correlation Heatmap ",
           cluster_rows = FALSE,     
           cluster_cols = FALSE,
           labels_row = common_features,        
           labels_col = common_features) 

  heatmap_spearman <- pheatmap(cor_matrix_square_spearman,
           display_numbers = F,   
           number_format = "%.2f",          
           color = colorRampPalette(c("blue", "white", "red"))(50), 
           breaks = breaks_spearman,
           fontsize = 3,                
           fontsize_number = 8,                       
           main = "Global Spearman Correlation Heatmap",
           cluster_rows = FALSE,     
           cluster_cols = FALSE,
           labels_row = common_features,        
           labels_col = common_features) 
  
  pearson_diag <- diag(cor_matrix_square_pearson)
  diag_data <- data.frame(Feature = common_features, Pearson_Diagonal = pearson_diag)
  pearson_diag_plot <- ggplot(diag_data, aes(x = Feature, y = Pearson_Diagonal, fill = Pearson_Diagonal)) +
    geom_bar(stat = "identity") +
    scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
    labs(title = "Pearson Correlation Diagonal", x = "Feature") +
    theme_minimal() +
    theme(axis.text.x = element_blank())
  
  spearman_diag <- diag(cor_matrix_square_spearman)
  diag_data <- data.frame(Feature = common_features, Spearman_Diagonal = spearman_diag)
  spearman_diag_plot <- ggplot(diag_data, aes(x = Feature, y = Spearman_Diagonal, fill = Spearman_Diagonal)) +
    geom_bar(stat = "identity") +
    scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
    labs(title = "Spearman Correlation Diagonal", x = "Feature" ) +
    theme_minimal() +
    theme(axis.text.x = element_blank())
  
  pearson_combined_plot <- wrap_plots(heatmap_pearson$gtable, pearson_diag_plot, ncol = 1, heights = c(3, 1))
  print(pearson_combined_plot)
  spearman_combined_plot <- wrap_plots(heatmap_spearman$gtable, spearman_diag_plot, ncol = 1, heights = c(3, 1))
  print(spearman_combined_plot)
  
}

compute_cor_matrix(common_patients, df_16s_subset, df_shotgun_subset)
compute_cor_matrix(common_species, t(df_16s_subset), t(df_shotgun_subset))

# TASK 1.5b

# Assuming df_rel_abund is your relative abundance table with genera as rows and samples as columns
# If it's in wide format, first convert it to long format
df_long <- df_16s_numeric %>%
  rownames_to_column(var = "Genus") %>%  # Move rownames to a new column
  pivot_longer(cols = -Genus, names_to = "Sample", values_to = "Relative_Abundance")

# Plot a stacked bar plot
ggplot(df_long, aes(x = Sample, y = Relative_Abundance, fill = Genus)) +
  geom_bar(stat = "identity", position = "stack") +  # Stacked bar plot
  labs(title = "Taxonomic Composition Across Samples", x = "Sample", y = "Relative Abundance") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +  # Rotate sample labels if needed
  scale_fill_viridis_d()


# INDIV STAT

sample_ids <- colnames(df_16s_numeric)

richness_df <- data.frame(Sample_ID = sample_ids) %>%
  mutate(Richness = colSums(df_16s_numeric > 0)) %>%
  left_join(visit_control_mapping_df[, c("Sample_ID", "IndividualID")], by = "Sample_ID")

# Step 5: Aggregate richness by IndividualID
richness_by_individual <- richness_df %>%
  group_by(IndividualID) %>%
  summarise(Average_Richness = mean(Richness))

# Step 6: Create barplot grouped by IndividualID without a legend
ggplot(richness_by_individual, aes(x = IndividualID, y = Average_Richness, fill = IndividualID)) +
  geom_bar(stat = "identity", position = "dodge") +
  labs(title = "Richness per IndividualID", y = "Average Richness", x = "IndividualID") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none")  

#TEST

long_16S <- df_16s_subset %>%
  rownames_to_column("Genus") %>%
  pivot_longer(cols=-Genus, names_to = "SampleID", values_to = "rel_abs_16s" )


long_virgo <- df_shotgun_subset %>%
  rownames_to_column("Genus") %>%
  pivot_longer(cols=-Genus, names_to = "SampleID", values_to = "rel_abs_V" )

long_combined <- inner_join(long_16S,long_virgo)

long_combined %>% ggplot(aes(x= SampleID, y = Genus, fill=rel_abs_16s)) +
  geom_tile()
  
long_combined %>% ggplot(aes(x= SampleID, y = Genus, fill=rel_abs_V)) +
  geom_tile()

long_combined %>% filter(str_detect(Genus, "Lactobacillus"))

long_combined %>% filter(str_detect(Genus, "Lactobacillus")) %>% ggplot(aes(x= "SampleID", y = "Genus", fill=rel_abs_16s)) +
  geom_tile()



#1.7 alpha diversity + abundance graphs

richness_df_16S <- df_16s_subset %>%
  mutate(across(everything(), ~ . > 0)) %>% # Convert to presence/absence (TRUE/FALSE)
  summarise(across(everything(), sum)) %>%  # Summarize by column (sample)
  pivot_longer(cols = everything(), names_to = "SampleID", values_to = "Richness") %>%
  mutate(Shannon = apply(df_16s_numeric, 2, function(x) diversity(x, index = "shannon")))

richness_df_virgo <- df_shotgun_subset %>%
  mutate(across(everything(), ~ . > 0)) %>%  # Convert to presence/absence (TRUE/FALSE)
  summarise(across(everything(), sum)) %>%  # Summarize by column (sample)
  pivot_longer(cols = everything(), names_to = "SampleID", values_to = "Richness")%>%
  mutate(Shannon = apply(df_shotgun_numeric, 2, function(x) diversity(x, index = "shannon")))

long_16S <- as.data.frame(df_16s_numeric) %>%
  rownames_to_column("Genus") %>%
  pivot_longer(cols = -Genus, names_to = "SampleID", values_to = "rel_abs_16s")

long_virgo <- df_shotgun_subset %>%
  rownames_to_column("Genus") %>%
  pivot_longer(cols=-Genus, names_to = "SampleID", values_to = "rel_abs_V" )

heatmap_16S <- long_16S %>%
  ggplot(aes(x = SampleID, y = Genus, fill = rel_abs_16s)) +
  geom_tile() +
  labs(title = "16S Relative Abundance Heatmap") +
  scale_fill_gradient2(low = "grey", mid = "yellow", high = "red", midpoint = 0.5, 
                       limits = c(0, 1), na.value = "gray90") +
  theme_minimal() +
  theme(axis.text.x = element_blank())

heatmap_virgo <- long_virgo %>%
  ggplot(aes(x = SampleID, y = Genus, fill = rel_abs_V)) +
  geom_tile() +
  labs(title = "Virgo Relative Abundance Heatmap") +
  scale_fill_gradient2(low = "grey", mid = "yellow", high = "red", midpoint = 0.5, 
                       limits = c(0, 1), na.value = "gray90") +
  theme_minimal() +
  theme(axis.text.x = element_blank())


richness_plot_16S <- richness_df_16S %>%
  ggplot(aes(x = SampleID, y = Richness, fill = Richness)) +
  geom_bar(stat = "identity") +
  labs(title = "Richness per Sample", y = "Richness") +
  theme_minimal() +
  theme(axis.text.x = element_blank(), 
        axis.title.x = element_blank())  

richness_plot_virgo <- richness_df_virgo %>%
  ggplot(aes(x = SampleID, y = Richness, fill = Richness)) +
  geom_bar(stat = "identity") +
  labs(title = "Richness per Sample", y = "Richness") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),  
        axis.title.x = element_blank())  

shannon_plot_16S <- richness_df_16S %>%
  ggplot(aes(x = SampleID, y = Shannon, fill = Shannon)) +
  geom_bar(stat = "identity") +
  labs(title = "Shannon Entropy per Sample", y = "Shannon Entropy") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),  
        axis.title.x = element_blank())  

shannon_plot_virgo <- richness_df_virgo %>%
  ggplot(aes(x = SampleID, y = Shannon, fill = Shannon)) +
  geom_bar(stat = "identity") +
  labs(title = "Shannon Entropy per Sample", y = "Shannon Entropy") +
  theme_minimal() +
  theme(axis.text.x = element_blank(), 
        axis.title.x = element_blank()) 

combined_plot_16S <- richness_plot_16S / heatmap_16S / shannon_plot_16S + 
  plot_layout(heights = c(1, 3, 1))
combined_plot_virgo <- richness_plot_virgo / heatmap_virgo / shannon_plot_virgo + 
  plot_layout(heights = c(1, 3, 1))

print(combined_plot_16S)
print(combined_plot_virgo)


 #SCATTER PLOT

richness_df_combined <- merge(richness_df_16S, richness_df_virgo, by = "SampleID", suffixes = c("_16S", "_Shotgun"))

lm_richness <- lm(Richness_Shotgun ~ Richness_16S, data = richness_df_combined)
intercept_richness <- coef(lm_richness)[1]
slope_richness <- coef(lm_richness)[2]

richness_plot <- ggplot(richness_df_combined, aes(x = Richness_16S, y = Richness_Shotgun)) +
  geom_point(color = "blue") +
  geom_smooth(method = "lm", se = FALSE, color = "red", linetype = "dashed",show.legend = T) +
  labs(title = "Richness Comparison: 16S vs Shotgun",
       x = "Richness (16S)",
       y = "Richness (Shotgun)") +
  annotate("text", 
           x = min(richness_df_combined$Richness_16S), 
           y = max(richness_df_combined$Richness_Shotgun),
           label = paste("Intercept:", round(intercept_richness, 2), "\nSlope:", round(slope_richness, 2)),
           hjust = 1, vjust = 0, size = 3, color = "red") +
  theme_minimal()

lm_shannon <- lm(Shannon_Shotgun ~ Shannon_16S, data = richness_df_combined)
intercept_shannon <- coef(lm_shannon)[1]
slope_shannon <- coef(lm_shannon)[2]

shannon_plot <- ggplot(richness_df_combined, aes(x = Shannon_16S, y = Shannon_Shotgun)) +
  geom_point(color = "green") +
  geom_smooth(method = "lm", se = FALSE, color = "red", linetype = "dashed") +
  labs(title = "Shannon Entropy Comparison: 16S vs Shotgun",
       x = "Shannon Entropy (16S)",
       y = "Shannon Entropy (Shotgun)") +
  annotate("text", 
           x = min(richness_df_combined$Shannon_16S), 
           y = max(richness_df_combined$Shannon_Shotgun),
           label = paste("Intercept:", round(intercept_shannon, 2), "\nSlope:", round(slope_shannon, 2)),
           hjust = 0, vjust = 1, size = 3, color = "red") +
  theme_minimal()

combined_plot <- richness_plot + shannon_plot + 
  plot_layout(ncol = 2)  
print(combined_plot)


df_16s_binary <- df_16s_numeric > 0
df_shotgun_binary <- df_shotgun_numeric > 0
jaccard_distances <- sapply(1:ncol(df_16s_numeric), function(i) {
  vegdist(rbind(df_16s_binary[, i], df_shotgun_binary[, i]), method = "jaccard", binary = TRUE)[1]
})
jaccard_df <- data.frame(SampleID = colnames(df_16s_numeric), Jaccard_Distance = jaccard_distances)

ggplot(jaccard_df, aes(x = SampleID, y = Jaccard_Distance, fill = "Jaccard Distance")) +
  geom_bar(stat = "identity", position = "dodge", width = 0.7) +
  labs(title = "Jaccard Distance Between 16S and Shotgun Data",
       x = "Sample",
       y = "Jaccard Distance") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1),legend.position = "none")



# TEST 2

placebo_samples <- visit_control_mapping_df %>%
  filter(Control == "Placebo") %>%
  .$Sample_ID
actin_v_samples <- visit_control_mapping_df %>%
  filter(Control == "LACTIN-V") %>%
  .$Sample_ID

# Function to genuste scatter plots with slope annotation
plot_scatter <- function(df1, df2, sample_ids, group_name) {
  common_samples <- intersect(sample_ids, colnames(df1))
  
  # Create a data frame for plotting
  plot_data <- data.frame(
    Sample = rep(common_samples, each = nrow(df1)),
    Taxa = rep(rownames(df1), length(common_samples)),
    df1_rel = unlist(df1[, common_samples]),
    df2_rel = unlist(df2[, common_samples])
  )
  print(plot_data)
  
  lm_fit <- lm(df2_rel ~ df1_rel, data = plot_data)
  slope <- round(coef(lm_fit)[2], 3) 
  
  p <- ggplot(plot_data, aes(x = df1_rel, y = df2_rel)) +
    geom_point(alpha = 0.5) +  
    geom_smooth(method = "lm", se = FALSE, color = "blue") +
    labs(
      title = paste(group_name, "Group"),
      x = "16sRNA Expression",
      y = "Metagenomic Expression"
    ) +
    annotate("text", x = min(plot_data$df1_rel, na.rm = TRUE), 
             y = max(plot_data$df2_rel, na.rm = TRUE), 
             label = paste("Slope:", slope), 
             hjust = 0, vjust = 1, size = 3.5, color = "black") +  # Slope annotation
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      legend.position = "none"
    )
  
  return(p)
}
# Ensure sample_ids are correctly filtered from your two dataframes
placebo_sample_ids <- intersect(placebo_samples, colnames(df_16s_numeric))
actinv_sample_ids <- intersect(actin_v_samples, colnames(df_16s_numeric))
# genuste scatter plots for placebo and LACTIN-V groups with slope annotation
placebo_plot <- plot_scatter(df_16s_numeric, df_shotgun_numeric, placebo_sample_ids, "Placebo")
actinv_plot <- plot_scatter(df_16s_numeric, df_shotgun_numeric, actinv_sample_ids, "LACTIN-V")

combined_plot <- wrap_plots(placebo_plot, actinv_plot, ncol = 2)
print(combined_plot)



# Task 1.7 - Plot the relative abundance for a couple of samples 

placebo_samples <- visit_control_mapping_df[visit_control_mapping_df$Control == "Placebo", ]
actin_v_samples <- visit_control_mapping_df[visit_control_mapping_df$Control == "LACTIN-V", ]
random_sample_selection <- function(df, num_samples_per_label) {
  df %>%
    group_by(Visit_Label) %>%
    slice_sample(n = num_samples_per_label)
}
random_placebo <- random_sample_selection(placebo_samples, 2)
random_actin_v <- random_sample_selection(actin_v_samples, 2)
selected_samples <- rbind(random_placebo, random_actin_v)
selected_samples$Group <- factor(selected_samples$Control, levels = c("Placebo", "LACTIN-V"))
selected_samples$Visit_Label <- factor(selected_samples$Visit_Label)

plot_list <- list()

for (visit_label in unique(selected_samples$Visit_Label)) {
  for (repeat_index in 1:2) {
    placebo_sample <- selected_samples %>%
      filter(Visit_Label == visit_label & Control == "Placebo") %>%
      slice(repeat_index) %>%
      .$Sample_ID
    
    actin_v_sample <- selected_samples %>%
      filter(Visit_Label == visit_label & Control == "LACTIN-V") %>%
      slice(repeat_index) %>%
      .$Sample_ID
    
    df_16s_placebo <- df_16s_numeric[, placebo_sample]
    df_shotgun_placebo <- df_shotgun_numeric[, placebo_sample]
    
    df_16s_actinv <- df_16s_numeric[, actin_v_sample]
    df_shotgun_actinv <- df_shotgun_numeric[, actin_v_sample]
    
    plot_data <- data.frame(
      Bacteria = rownames(df_16s_subset),
      df_16s_rel = c(df_16s_placebo, df_16s_actinv),
      df_shotgun_rel = c(df_shotgun_placebo, df_shotgun_actinv),
      Group = rep(c("Placebo", "LACTIN-V"), each = nrow(df_16s_subset))
    )
    
    x_range <- range(plot_data$df_16s_rel, na.rm = TRUE)
    y_range <- range(plot_data$df_shotgun_rel, na.rm = TRUE)
    common_range <- range(c(x_range, y_range))
    
    p <- ggplot(plot_data, aes(x = df_16s_rel, y = df_shotgun_rel, color = Group)) +
      geom_point() +
      geom_smooth(method = "lm", se = FALSE, aes(color = Group), fullrange = TRUE) +
      labs(title = paste("Visit:", visit_label),
           x = "16sRNA seq",
           y = "Whole metagenome") +
      scale_x_continuous(limits = common_range) +
      scale_y_continuous(limits = common_range) +
      theme_minimal()
    
    p <- p + theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size= 8),
      axis.title.x = element_text(size = 6),
      axis.title.y = element_text(size = 6)
    )
    
    if (visit_label != 'post-MTZ' || repeat_index==1) {
      p <- p + guides(color = "none")
    }
    
    plot_list[[paste(visit_label, repeat_index)]] <- p
  }
}

combined_plot <- wrap_plots(plot_list, ncol = 5, nrow = 2) &
  theme(legend.position = "bottom")
print(combined_plot)


### Task 1.8 - Plot the alpha and beta diversity for a couple of samples


heatmap_matrix_df <- as.data.frame(heatmap_matrix)

random_sample_selection <- function(df, num_samples_per_label) {
  df %>%
    group_by(Visit_Label) %>%
    slice_sample(n = num_samples_per_label)
}
placebo_samples <- visit_control_mapping_df[visit_control_mapping_df$Control == "Placebo", ]
actin_v_samples <- visit_control_mapping_df[visit_control_mapping_df$Control == "LACTIN-V", ]
random_placebo <- random_sample_selection(placebo_samples, 2)
random_actin_v <- random_sample_selection(actin_v_samples, 2)
selected_samples <- rbind(random_placebo, random_actin_v)
selected_samples$Group <- factor(selected_samples$Control, levels = c("Placebo", "LACTIN-V"))
selected_samples$Visit_Label <- factor(selected_samples$Visit_Label)

heatmap_matrix_df$Alpha_Diversity <- heatmap_matrix_df$RichnessDiff
heatmap_matrix_df$Beta_Diversity <- heatmap_matrix_df$Jaccard

heatmap_matrix_df <- heatmap_matrix_df %>%
  mutate(Sample_ID = rownames(heatmap_matrix_df))

placebo_data <- selected_samples %>%
  filter(Control == "Placebo") %>%
  left_join(heatmap_matrix_df, by = "Sample_ID") %>%
  select(Sample_ID, Visit_Label, RichnessDiff, ShannonDiff) %>%
  rename(Alpha_Diversity = RichnessDiff, Beta_Diversity = ShannonDiff)

lactinv_data <- selected_samples %>%
  filter(Control == "LACTIN-V") %>%
  left_join(heatmap_matrix_df, by = "Sample_ID") %>%
  select(Sample_ID, Visit_Label, RichnessDiff, ShannonDiff) %>%
  rename(Alpha_Diversity = RichnessDiff, Beta_Diversity = ShannonDiff)


placebo_long <- placebo_data %>%
  pivot_longer(cols = c(Alpha_Diversity, Beta_Diversity), 
               names_to = "Diversity_Type", 
               values_to = "Value")

lactinv_long <- lactinv_data %>%
  pivot_longer(cols = c(Alpha_Diversity, Beta_Diversity), 
               names_to = "Diversity_Type", 
               values_to = "Value")
placebo_plot <- ggplot(placebo_long, aes(x = Visit_Label, y = Value, fill = Diversity_Type)) +
  geom_bar(stat = "identity", position = "dodge") +
  labs(title = "Alpha and Beta Diversity by Visit Label (Placebo)", y = "Diversity Value", x = "Visit Label") +
  theme_minimal()
lactin_v_plot <- ggplot(lactinv_long, aes(x = Visit_Label, y = Value, fill = Diversity_Type)) +
  geom_bar(stat = "identity", position = "dodge") +
  labs(title = "Alpha and Beta Diversity by Visit Label (LACTIN-V)", y = "Diversity Value", x = "Visit Label") +
  theme_minimal()

print(placebo_plot)
print(lactin_v_plot)



# TASK 1.6.1 - Comparison of Common and Exclusive genus per Sample

result_list <- list()

for (sample in colnames(df_16s_numeric)) {
  
  genus_df_16s <- rownames(df_16s_numeric[df_16s_numeric[, sample] > 0, ])
  genus_df_shotgun <- rownames(df_shotgun_numeric[df_shotgun_numeric[, sample] > 0, ])
  
  common_genus <- intersect(genus_df_16s, genus_df_shotgun)
  
  exclusive_genus_df_16s <- setdiff(genus_df_16s, genus_df_shotgun)
  exclusive_genus_df_shotgun <- setdiff(genus_df_shotgun, genus_df_16s)
  
  result_list[[sample]] <- data.frame(
    Sample = sample,
    Common = length(common_genus),
    Exclusive_df_16s = length(exclusive_genus_df_16s),
    Exclusive_df_shotgun = length(exclusive_genus_df_shotgun)
  )
}

result_df <- do.call(rbind, result_list)
plot_data <- result_df %>%
  pivot_longer(cols = c(Common, Exclusive_df_16s, Exclusive_df_shotgun), 
               names_to = "Category", 
               values_to = "Count")

avg_common <- mean(result_df$Common)
avg_exclusive_16s <- mean(result_df$Exclusive_df_16s)
avg_exclusive_shotgun <- mean(result_df$Exclusive_df_shotgun)


ggplot(plot_data, aes(x = Sample, y = Count, fill = Category)) +
  geom_bar(stat = "identity", position = "stack") +
  labs(title = "Comparison of Common and Exclusive genus per Sample",
       x = "Sample",
       y = "Percentage of presences") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))+
  annotate("text", 
           label = paste0("Avg Common: ", round(avg_common, 1), "% \n",
                          "Avg 16S Exclusive: ", round(avg_exclusive_16s, 1), "% \n",
                          "Avg Shotgun Exclusive: ", round(avg_exclusive_shotgun, 1),"%"),
           x = Inf, y = Inf, 
           hjust = 1.2, vjust = 1.2, size = 3, 
           color = "black", 
           fontface = "bold") +
  theme(legend.position = "top")

# Task 1.6.2 - Comparaison of common presence/absence of common taxa per sample
result_list <- list()

for (sample in colnames(df_16s_numeric)) {
  
  genus_df_16s <- rownames(df_16s_numeric[df_16s_numeric[, sample] > 0, ])
  genus_df_shotgun <- rownames(df_shotgun_numeric[df_shotgun_numeric[, sample] > 0, ])
  
  common_genus <- intersect(genus_df_16s, genus_df_shotgun)
  exclusive_genus_df_16s <- setdiff(genus_df_16s, genus_df_shotgun)
  exclusive_genus_df_shotgun <- setdiff(genus_df_shotgun, genus_df_16s)
  
  total_abundance_16s <- sum(df_16s_numeric[genus_df_16s, sample], na.rm = TRUE)
  total_abundance_shotgun <- sum(df_shotgun_numeric[genus_df_shotgun, sample], na.rm = TRUE)
  
  
  common_abundance <- sum(df_16s_numeric[common_genus, sample], na.rm = TRUE) + 
    sum(df_shotgun_numeric[common_genus, sample], na.rm = TRUE)
  exclusive_16s_abundance <- sum(df_16s_numeric[exclusive_genus_df_16s, sample], na.rm = TRUE)
  exclusive_shotgun_abundance <- sum(df_shotgun_numeric[exclusive_genus_df_shotgun, sample], na.rm = TRUE)
  
  result_list[[sample]] <- data.frame(
    Sample = sample,
    Common = common_abundance / (total_abundance_16s + total_abundance_shotgun),
    Exclusive_16S = exclusive_16s_abundance / (total_abundance_16s + total_abundance_shotgun),
    Exclusive_Shotgun = exclusive_shotgun_abundance / (total_abundance_16s + total_abundance_shotgun)
  )
}

result_df <- do.call(rbind, result_list)

avg_common <- mean(result_df$Common)*100
avg_exclusive_16s <- mean(result_df$Exclusive_16S)*100
avg_exclusive_shotgun <- mean(result_df$Exclusive_Shotgun)*100


plot_data <- result_df %>%
  pivot_longer(cols = c(Common, Exclusive_16S, Exclusive_Shotgun), 
               names_to = "Category", 
               values_to = "Relative_Abundance")

ggplot(plot_data, aes(x = Sample, y = Relative_Abundance, fill = Category)) +
  geom_bar(stat = "identity", position = "stack") +
  labs(title = "Comparison of Common and Exclusive Taxa per Sample (Relative Abundance)",
       x = "Sample",
       y = "Relative Abundance Percentage") +
  scale_y_continuous(labels = scales::percent) +
  theme_minimal() +
  annotate("text", 
           label = paste0("Avg Common: ", round(avg_common, 2), "% \n",
                          "Avg 16S Exclusive: ", round(avg_exclusive_16s, 2), "% \n",
                          "Avg Shotgun Exclusive: ", round(avg_exclusive_shotgun, 2),"%"),
           x = Inf, y = Inf, 
           hjust = 1.2, vjust = 1.2, size = 3, 
           color = "black", 
           fontface = "bold") +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
        legend.position = "top")



## TEST PHYLOSEC 2

new_sequences <- list()
for (taxa in rownames(otu_table_virgo)){
  # Match Genus with Sequence
  seq_name <- sequence_mapping_df[sequence_mapping_df$Genus == taxa, "Sequence"]
  
  if (length(seq_name) > 0) {
    new_sequences <- rbind(new_sequences, seq_name)
  } else {
    print(paste("No sequence found for:", taxa))
  }
}

# Merge the Genus and Sequence columns to align sequences with taxa
merged_df <- data.frame(Genus = rownames(otu_table_virgo)) %>%
  left_join(sequence_mapping_df, by = "Genus")

# Filter out rows where the sequence is missing
merged_df <- merged_df[!is.na(merged_df$Sequence), ]

# Ensure the OTU table has taxa that are present in the merged_df
otu_table_virgo <- otu_table_virgo[rownames(otu_table_virgo) %in% merged_df$Genus, ]

tax_matrix <- as.matrix(merged_df[, c("Genus_Species", "Genus")])
rownames(tax_matrix) <- merged_df$Sequence
tax_table_16S <- tax_table(tax_matrix)
print(tax_table_16S)

physeq_virgo <- phyloseq(otu_table(otu_table_virgo, taxa_are_rows = TRUE), 
                         tax_table(tax_table_16S))

print(physeq_virgo)



# TEST PCA shotgun

sample_ids <- colnames(df_shotgun_numeric)

filtered_metadata <- visit_control_mapping_df[visit_control_mapping_df$Sample_ID %in% sample_ids, ]
rownames(filtered_metadata) <- filtered_metadata$Sample_ID

sample_data_shotgun <- sample_data(filtered_metadata)

otu_table_shotgun <- otu_table(as.matrix(df_shotgun_numeric), taxa_are_rows = TRUE)

physeq_shotgun <- phyloseq(otu_table_shotgun, sample_data_shotgun)


physeq_shotgun



pseq_ord_pca <- physeq_shotgun %>%
  ord_calc(method = "PCA")  # Perform PCA
pca_plot <- pseq_ord_pca %>%
  ord_plot(
    axes = c(1, 2),   
    colour = "Visit_Label",  # Adjust based on your actual metadata
    fill = "Visit_Label",    # Adjust based on your actual metadata
    shape = "circle",                    
    alpha = 0.7,                         
    size = 2,  
    plot_taxa = 1:10,                     
    tax_vec_length = 0.625, 
    tax_lab_style = tax_lab_style(        
      max_angle = 90,                    
      aspect_ratio = 1,                   
      size = 3,
      alpha = 0.7
    ),
    auto_caption = 8                     
  )

customised_pca_plot <- pca_plot +
  stat_ellipse(aes(linetype = Visit_Label, colour = Visit_Label), linewidth = 0.3) +  
  scale_colour_brewer(palette = "Set1") +     
  theme(legend.position = "bottom") +         
  coord_fixed(ratio = 1, clip = "off")       

print(customised_pca_plot)



#NEW graph 2

#### 2.4.2 - Comparison of Relative Abundance per Sample 

#In this section we plot the percentage of common species relative abundance compared to the total detected abundance for each technique.
#To compute the graph we first evaluate $$x_i = \sum_{j ∈ S_J*} X_{ij}$$ and $$y_i = \sum_{j ∈ S_J*} Y_{ij}$$ where X{ij} the relative abundance of taxa j in sample i for 16s and Y{ij} for metagenomic data and ** S_J* ** is the set of common taxa present in both techniques. We then order the samples according to their total relative abundance.

#```{r eval=TRUE, warning = FALSE, message=FALSE, fig.cap="The relative common abundance of 16s and shotgun data are compared in this graph where the orange line represents 16s RNA relative abundance per sample and the blue line the relative abundance per sample of the shotgun technique. We then ordered the result acconding to the mean expression in both techniques"}

result_df$mean_relative <- rowMeans(result_df[, c("Relative_16S", "Relative_Shotgun")])

result_df_sorted <- result_df %>%
  arrange(mean_relative)

result_long <- result_df_sorted %>%
  pivot_longer(cols = c(Relative_16S, Relative_Shotgun), 
               names_to = "Technique", 
               values_to = "Relative_Abundance")

ggplot(result_long, aes(x = reorder(Sample, mean_relative), y = Relative_Abundance, color = Technique, group = Technique)) +
  geom_line(size = 1.2) +  
  labs(title = "Relative Abundance: 16S vs Shotgun",
       x = "Samples (Arranged by Relative Abundance)",
       y = "Relative Abundances") +
  scale_color_manual(values = c("Relative_16S" = "orange", "Relative_Shotgun" = "blue")) +
  theme_minimal() +
  theme(axis.text.x = element_blank(),  
        legend.title = element_blank())    
#s```