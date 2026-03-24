Disclaimer: The count data obtained after Salmon quantification on contig or gene sequences were analyzed using custom R scripts. Therefore, selected R code used to generate the figures in the manuscript is shown. All R code was written in RStudio 2024.09.1+394 "Cranberry Hibiscus" Release (a1fe401fc08c232d470278d1bc362d05d79753d9, 2024-11-03) for Ubuntu Jammy and executed in R 4.4.2. 

### Quality assessment of metagenome-assembled genomes (MAGs) using CheckM [Supplementary Figure S15]

```
checkm <- fread("<Supplementary Table S5>",header = T,stringsAsFactors = F,data.table = F)
checkm$`Bin Id` <- gsub(".fa","",checkm$`Bin Id`)

checkm_ccs_plot <- ggplot(checkm,aes(x=fct_reorder(`Bin Id`,Completeness),y=Completeness,group=1)) + 
  geom_line(color="salmon",show.legend = T) +
  geom_line(aes(x=fct_reorder(`Bin Id`,Completeness),y=(Contamination - min(Contamination)) / (max(Contamination) - min(Contamination)) * 100,group=1),color="darkgreen") +
  geom_line(aes(x=fct_reorder(`Bin Id`,Completeness),y=`Strain heterogeneity`,group=1),color="royalblue") +
  theme_bw(base_size = 12,base_family = "Times New Roman") +
  theme(axis.text = element_text(colour = "black"), axis.text.x = element_blank(),axis.ticks.x = element_blank()) +
  xlab("Each assembly bin") + ylab("MAG properties") + coord_cartesian(clip = "off")
```

### PCoA of coding sequence (CDS) gene abundances was performed after rCLR transformation of relative counts for both metagenome and metatranscriptome samples. PCoA plots were generated using robust Aitchison distances to accommodate the rCLR-transformed data. [Figure S9]

```
#x is a DGEList object created for initial count quality-check and filtering rows by expression (edgeR::filterByExpr)

##Choosing columns with metagenome samples and rows corresponding to protein-coding genes [CDS]
data_bc_dna <- SingleCellExperiment::SingleCellExperiment(assays = list(as.matrix(x$counts[which(x$genes$ftype=="CDS"),1:4],row.names=x$genes$Name[which(x$genes$ftype=="CDS")])), 
                                                    rowData = data.frame(x$genes[which(x$genes$ftype=="CDS"),]), 
                                                    colData = data.frame(rownames_to_column(x$samples[1:4,],var = "samples")))

##Transforming raw counts to relative abundances [column normalization] and the rCLR transformation [row normalization]
assayNames(data_bc_dna)[1] <- "counts"
data_bc_dna <- mia::transformAssay(data_bc_dna, method = "relabundance")
data_bc_dna <- mia::transformAssay(data_bc_dna, assay.type = "relabundance", method = "rclr")

##MDS using robust.aitchison distances
mds_dna <- scater::runMDS(data_bc_dna, FUN = vegan::vegdist, nmdsFUN = "robust.aitchison", name = "robust_aitchison", exprs_values = "relabundance")

##Dimensionality reduction of the MDS
bray_curtis_plot_dna <- scater::plotReducedDim(mds_dna, "robust_aitchison", colour_by = "group",text_by = "samples",point_size=3,text_size = 2,add_legend=F)
e <- attr(SingleCellExperiment::reducedDim(mds_dna, "robust_aitchison"), "eig");
rel_eig <- e/sum(e[e>0])
bray_curtis_plot_dna <- bray_curtis_plot_dna + labs(x = paste("Dimension 1 (", round(100 * rel_eig[[1]],1), "%", ")", sep = ""),
                                                    y = paste("Dimension 2 (", round(100 * rel_eig[[2]],1), "%", ")", sep = ""),
                                                    title = "MDS Metagenome (rclr)",subtitle = "Distance: Robust Aitchison")

##Choosing columns with metatranscriptome samples  and rows corresponding to protein-coding genes [CDS]
data_bc_rna <- SingleCellExperiment::SingleCellExperiment(assays = list(as.matrix(x$counts[which(x$genes$ftype=="CDS"),5:16],row.names=x$genes$Name[which(x$genes$ftype=="CDS")])),
                                                    rowData = data.frame(x$genes[which(x$genes$ftype=="CDS"),]), 
                                                    colData = data.frame(rownames_to_column(x$samples[5:16,],var = "samples")))

##Transforming raw counts to relative abundances [column normalization] and the rCLR transformation [row normalization]
assayNames(data_bc_rna)[1] <- "counts"
data_bc_rna <- mia::transformAssay(data_bc_rna, method = "relabundance")
data_bc_rna <- mia::transformAssay(data_bc_rna, assay.type = "relabundance", method = "rclr")

##MDS using robust.aitchison distances
mds_rna <- scater::runMDS(data_bc_rna, FUN = vegan::vegdist, nmdsFUN = "robust.aitchison", name = "robust_aitchison", exprs_values = "relabundance")

##Dimensionality reduction of the MDS
bray_curtis_plot_rna <- scater::plotReducedDim(mds_rna, "robust_aitchison", colour_by = "group",text_by = "samples",point_size=3,text_size = 2,add_legend=F)
e <- attr(SingleCellExperiment::reducedDim(mds_rna, "robust_aitchison"), "eig");
rel_eig <- e/sum(e[e>0])
bray_curtis_plot_rna <- bray_curtis_plot_rna + labs(x = paste("Dimension 1 (", round(100 * rel_eig[[1]],1), "%", ")", sep = ""), 
                                                    y = paste("Dimension 2 (", round(100 * rel_eig[[2]],1), "%", ")", sep = ""),
                                                    title = "MDS Metatranscriptome (rclr)",subtitle = "Distance: Robust Aitchison")
```

### Differential gene expression analysis and enriched pathway analysis was carried out using the bioconductor package limma v3.60.6 [PMID: 25605792] and its function FRY [PMID: 20610611] respectively. 

Prokka’s predicted enzyme numbers were used to assign KEGG modules to carry out gene-set enrichment analysis using limma’s FRY. FRY (Fry’s Rotation Gene Set Test) is a method for identifying differential expression across gene sets using linear models, often in gene expression studies. FRY tests whether groups of genes are collectively up- or down-regulated, without needing extensive rotations or simulations. FRY’s output includes p-values for directional and mixed (non-directional) expression changes across gene sets, with False Discovery Rate (FDR) adjustments for multiple testing. 

```
##data_bc_rna generated in the previous code, creating a design matrix. Can also be done by hand.
x_rna <- DGEList(counts=assay(data_bc_rna,1),group = data_bc_rna$group,samples =data_bc_rna$samples,genes = rowData(data_bc_rna))
x_rna$samples$group <- c(4,3,3,1,1,1,3,4,4,2,2,2)
design <- model.matrix(~0+group, data = data.frame(cbind(samples=x_rna$samples$samples,group=x_rna$samples$group),row.names = x_rna$samples$samples,stringsAsFactors = F))
colnames(design) <- c("Feb22","Mar22","eOct22","lOct22")
all_contrasts <- makeContrasts(eOF=eOct22-Feb22,lOF=lOct22-Feb22,eOM=eOct22-Mar22,lOM=lOct22-Mar22,levels=colnames(design))

fit <- lmFit(assay(data_bc_rna,"rclr") , design)
fit <- contrasts.fit(fit, contrasts=all_contrasts)
fit <- eBayes(fit, trend=TRUE)

##FRY analysis
##Function get_h_path_indices_forFry to create a indicies file by associating KEGG modality IDs to enzyme number.
get_h_path_indices_forFry <- function(x, gene_names){
  path_list <- list()
  for (i in as.character(unique(x$module))){
    if(length(which(gene_names %in% x[x$module == i, 2])) < 100 && length(which(gene_names %in% x[x$module == i, 2])) > 1){
      path_list[[i]] = gene_names[gene_names %in% x[x$module == i, 2]]
    }
  }
  return(path_list)
}

##https://www.kegg.jp/kegg/rest/keggapi.html
h_path_ec <- read.table("<table downloaded from KEGG https://rest.kegg.jp/link/enzyme/module>", sep="\t", stringsAsFactors=F, header=T, quote="\"")
h_path_ec$module <- gsub("md:","",h_path_ec$module)
h_path_ec$enzyme <- gsub("ec:","",h_path_ec$enzyme)

indices_forFry <- get_h_path_indices_forFry(h_path_ec, unique(rowData(data_bc_rna)$EC_number))
for (i in 1:4) {
  fry_rna <- fry(assay(data_bc_rna,"rclr"), indices_forFry, design=design, contrast=all_contrasts[,i],geneid=rowData(data_bc_rna)$EC_number)
  module_df <- read.table("<kegg_module.tsv, table generated to extract KEGG module names and descriptions, see code below>", header=T,sep="\t",stringsAsFactors = F)
  fry_rna_df <- left_join(rownames_to_column(fry_rna,var = "KEGG_ID"),module_df,by="KEGG_ID")
  write.table(fry_rna_df,file = paste0("fry_rna_table_",colnames(all_contrasts)[i],".tsv"), row.names = F,sep = "\t")
}
```

### Extracting information for each KEGG module ID from KEGGREST

```
module_df_na <- do.call(rbind, lapply(unique(module_df$KEGG_ID[which(is.na(module_df$NAME))]), function(x) {
  result <- tryCatch({
    # Fetch KEGG data
    kegg_data <- KEGGREST::keggGet(x)[[1]]
    
    # Extract PATHWAY_MAP and NAME, handle cases where these fields might be missing
    pathway_map <- if (!is.null(kegg_data$PATHWAY)) {
      paste(kegg_data$PATHWAY, collapse = ";")
    } else {
      NA
    }
    
    name <- if (!is.null(kegg_data$NAME)) {
      paste(kegg_data$NAME, collapse = ";")
    } else {
      NA
    }
    orthology <- if (!is.null(kegg_data$ORTHOLOGY)) {
      paste(kegg_data$ORTHOLOGY, collapse = ";")
    } else {
      NA
    }
    class <- if (!is.null(kegg_data$CLASS)) {
      paste(kegg_data$CLASS, collapse = ";")
    } else {
      NA
    }
    # Create data frame with consistent columns
    data.frame(
      KEGG_ID = x,
      NAME = name,
      PATHWAY_MAP = pathway_map,
      ORTHOLOGY = orthology,
      CLASS = class,
      stringsAsFactors = FALSE
    )
  }, error = function(e) {
    # Return a data frame with NA values in case of an error
    data.frame(
      KEGG_ID = x,
      NAME = NA,
      PATHWAY_MAP = NA,
      ORTHOLOGY = NA,
      CLASS = NA,
      stringsAsFactors = FALSE
    )
  })
  
  return(result)
}))

module_df <- module_df[which(!is.na(module_df$NAME)),]
module_df <- bind_rows(module_df,module_df_na)
write.table(module_df,"kegg_module.tsv",row.names = F,sep = "\t")
```

### Differential expression analysis was followed by pathway enrichment using the FRY method to identify statistically significant KEGG modules. [Figure 5 and Supplementary Figure S11]

```
##Supplementary Table S6 and Figure S11
#PValue.Mixed
filtered_table <- long_table %>%
  group_by(KEGG_ID, NGenes, NAME, PATHWAY_MAP, ORTHOLOGY, CLASS) %>%
  filter(any(PValue.Mixed <= 0.05)) %>%
  ungroup()

##For bar plot directions
filtered_table$Regulation <- ifelse(filtered_table$Direction == "Up", filtered_table$NGenes * 1, filtered_table$NGenes * -1)
filtered_table$CLASS_modified <- str_split_fixed(filtered_table$CLASS,pattern = ";",n=3)[,2]

##For significance asterisk (*)
filtered_table <-  filtered_table %>% mutate(label = case_when(
  PValue.Mixed > 0.05 ~ "",
  PValue.Mixed <= 0.05 ~ "*",
  !is.na(PValue.Mixed) ~ ""))

mixed_pvalue_plot <- ggplot(filtered_table, aes(x = Regulation/100, y = NAME, group = NAME, fill = PValue.Mixed)) +
  geom_col(show.legend = F) +
  geom_vline(xintercept = 0, colour = "red") +
  geom_text(aes(label = label, size = 16), position = position_dodge2(width = 0.9,preserve = "single",padding = 0.5)) +
  theme_bw(base_size = 12,base_family = "Times New Roman") +
  facet_grid(CLASS_modified ~ fct_relevel(Sample,"eOF","lOF","eOM","lOM"), scales = "free_y", 
             labeller = labeller(CLASS_modified = label_wrap_gen(width = 10))) +  # Fixed scales across facets
  labs(x = "Regulation", y = "Pathway", fill = "P-Value (Mixed)") +
  theme(panel.grid.minor = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(colour = "black"),
    strip.background = element_rect(fill = "transparent")
  )

##Supplementary Table S7 and Figure 5
#PValue
merge_keys <- c("KEGG_ID", "NGenes", "NAME", "PATHWAY_MAP", "ORTHOLOGY", "CLASS")

long_table <- lapply(file_paths, function(path) {
  suffix <- sub("fry_rna_table_", "", file_path_sans_ext(basename(path)))
  read_tsv(path, show_col_types = FALSE) %>%
    select(all_of(merge_keys), Direction, PValue, FDR) %>%
    mutate(Sample = suffix)
}) %>%
  bind_rows()


#DATA TRANSFORMATION
custom_levels <- c("Gene set", "Metabolism of cofactors and vitamins","Lipid metabolism","Nucleotide metabolism","Amino acid metabolism","Carbohydrate metabolism","Energy metabolism")

consensus_data <- long_table %>%
  filter(PValue <= 0.05) %>%
  mutate(
    # Clean Category Name
    Category_String = str_trim(str_split_fixed(CLASS, ";", 3)[,2]),
    
    # Assign Season (Your logic is correct)
    Season = case_when(
      (Sample == "eOF" | Sample == "lOF") & Direction == "Down" ~ "Feb22",
      (Sample == "eOM" | Sample == "lOM") & Direction == "Down" ~ "Mar22",
      (Sample == "eOF" | Sample == "eOM") & Direction == "Up"   ~ "eOct22",
      (Sample == "lOF" | Sample == "lOM") & Direction == "Up"   ~ "lOct22",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(Season)) %>%
  
  # Keep most frequent season per ID
  add_count(KEGG_ID, Season) %>%
  group_by(KEGG_ID) %>%
  slice_max(n, with_ties = FALSE) %>%
  ungroup() %>%
  
  # Assign Numeric X Coordinates
  mutate(
    x_pos = case_when(
      Season == "Feb22" ~ 1,
      Season == "Mar22" ~ 2,
      Season == "eOct22" ~ 3,
      Season == "lOct22" ~ 4
    )
  ) %>%
  
  filter(Category_String %in% custom_levels) %>%
  mutate(Category_Factor = factor(Category_String, levels = custom_levels)) %>%
  mutate(y_pos = as.numeric(Category_Factor))

if(nrow(consensus_data) == 0) stop("Error: No data plotted. Check if your 'Category_String' matches 'custom_levels' exactly.")

#Changing Gene Set to Antibiotic stress
consensus_data$Category_String[which(consensus_data$Category_String == "Gene set")] <- "Antibiotic stress"
custom_levels <- c("Antibiotic stress", "Metabolism of cofactors and vitamins","Lipid metabolism","Nucleotide metabolism","Amino acid metabolism","Carbohydrate metabolism","Energy metabolism")

#PLOTTING
# Define timeline arrows
timeline_arrows <- data.frame(
  x_start = c(1, 2, 3),
  x_end = c(2, 3, 4),
  y = -0.5 
)

n_cats <- length(custom_levels)

pvalue_plot <- ggplot(consensus_data, aes(x = x_pos, y = y_pos)) +
  geom_hline(yintercept = 1:n_cats, linetype = "dotted", color = "grey85", size = 1) +
  annotate("text", x = -0.8, y = 1:n_cats, 
           label = custom_levels, 
           hjust = 0, fontface = "italic", size = 6, color = "black") +
  geom_segment(data = timeline_arrows, aes(x=x_start, xend=x_end, y=y, yend=y), 
               arrow = arrow(length = unit(0.3, "cm"), type = "closed"), 
               color = "grey50", size = 1.2) +
  geom_point(data = data.frame(x=1:4, y=-0.5), aes(x=x, y=y), size=0.5, color="black") +
  annotate("text", x = 1:4, y = -1.2, label = c("Feb22", "Mar22", "eOct22", "lOct22"), 
           fontface = "bold", size = 6) +
  geom_label_repel(aes(label = KEGG_ID, fill = Category_Factor), 
                   size = 4, 
                   color = "white",
                   fontface = "bold",
                   segment.color = "grey60",
                   segment.size = 0.5,
                   box.padding = 0.4,
                   point.padding = 0.3,
                   min.segment.length = 0,
                   force = 10,
                   max.overlaps = Inf,
                   nudge_y = 0.2) +
  xlab("KEGG modules significantly upregulated in each season") +
  scale_x_continuous(limits = c(-1, 5), breaks = NULL) +
  scale_y_continuous(limits = c(-1.5, n_cats + 0.5), breaks = NULL) +
  scale_fill_viridis_d(option = "turbo", guide = "none") + 
  theme_void(base_family = "Times New Roman") + 
  theme(axis.title.x = element_text(size = 12), plot.margin = margin(1, 1, 1, 1, "cm"))
```

### Overview of microbial abundances and metabolic activity across metagenomes and metatranscriptomes. [Figure 4]

```
suppressMessages(library(data.table))
suppressMessages(library(tidyverse))

###Modules for overview####

Carbon_fixation <- c("Carbon fixation")
acetate_oxidation <- c("Methane metabolism","Bacterial acetogenesis [Fuchs et al. (2011)]",
                     "Bacterial acetogenesis [Panagiotis et al. (2018)]","Bacterial acetogenesis; Short chain aliphatic acid kinase")
fefe_nife <- c("Group 1 [FeFe]- and [NiFe]-hydrogenase [Peters et al. (2015)]", 
               "Group 2b [FeFe]- and [NiFe]-hydrogenase [Peters et al. (2015)]",
               "Other [FeFe]- and [NiFe]-hydrogenase [Peters et al. (2015)]")

Fermentation <- c("Acetoacetate decarboxylase","Alcohol dehydrogenase","Pyruvate ferredoxin oxidoreductase",
                  "Acetolactate decarboxylase","Acetyl-CoA transferase","Formate dehydrogenase",
                  "Lactate dehydrogenase","Dihydroxyacetone kinase","Bacterial acetogenesis; Short chain aliphatic acid kinase")
metabolisms <- c("Nitrogen metabolism","Sulfur metabolism","Peptidase [MEROPS database]",
                 "Iron oxidation [Suhadolnik et al. (2021)]", "Manganese-oxidizing mechanisms [Wang et al. (2020)]",
                 "Arsenic cycle [Suhadolnik et al. (2021)]", "Manganese transporter")
photorespiration <- c("Light-Driven Oxygen-Releasing Systems")
cofactors <- c("Cofactor and vitamin metabolism")
####Relabundance####
dna_rna_rela_modules <- fread("Supplementary Table S8",stringsAsFactors = F,data.table = F)
sample_names_mg <- colnames(dna_rna_rela_modules)[16:19]
sample_names_mt <- colnames(dna_rna_rela_modules)[20:31]
sample_names <- colnames(dna_rna_rela_modules)[16:31]

get_rela_modules_kegg_long <- function(dna_rna_rela_modules, pathway, sample_names_mg, sample_names_mt, sample_names,name) {
  rela_modules_kegg_long <- dna_rna_rela_modules %>% 
    filter(CLASS_specificPathway.KEGG %in% pathway | CLASS_specificPathway.OMd %in% pathway) %>% 
    summarise(across(all_of(sample_names_mg), ~ sum(.x, na.rm = TRUE)),
              across(all_of(sample_names_mt), ~ sum(.x, na.rm = TRUE)),
              #count = round(n() / n_distinct(NAME))
              count = sum(count)
              ) %>% 
    #filter(!is.na(CLASS_specificPathway.KEGG)) %>%
    pivot_longer(cols = all_of(sample_names), names_to = "Sample", values_to = "relab")
  
  rela_modules_kegg_long$Sample <- gsub("metagenome", "DNA", rela_modules_kegg_long$Sample)
  rela_modules_kegg_long$Sample <- gsub("metatranscriptome", "RNA", rela_modules_kegg_long$Sample)
  rela_modules_kegg_long$Pathway <- name
  
  return(rela_modules_kegg_long)
}


# Apply the function to each pathway and store results in a list
results_list <- lapply(metabolisms, function(p) {
  get_rela_modules_kegg_long(dna_rna_rela_modules, p, sample_names_mg, sample_names_mt, sample_names,p)
})

# Optionally, combine all results into a single dataframe
rela_modules_kegg_long_combined <- NULL
rela_modules_kegg_long_combined <- do.call(rbind, results_list)

combine_results <- function(pathways, label) {
  do.call(rbind, lapply(pathways, function(p) {
    get_rela_modules_kegg_long(dna_rna_rela_modules, p, sample_names_mg, sample_names_mt, sample_names, label)
  }))
}

rela_modules_kegg_long_combined <- rbind(rela_modules_kegg_long_combined,
                                         get_rela_modules_kegg_long(dna_rna_rela_modules, Fermentation, sample_names_mg, sample_names_mt, sample_names, "Fermentation"),
                                         get_rela_modules_kegg_long(dna_rna_rela_modules, Carbon_fixation, sample_names_mg, sample_names_mt, sample_names, "Carbon fixation"),
                                         get_rela_modules_kegg_long(dna_rna_rela_modules, acetate_oxidation, sample_names_mg, sample_names_mt, sample_names, "Acetate oxidation"),
                                         get_rela_modules_kegg_long(dna_rna_rela_modules, fefe_nife, sample_names_mg, sample_names_mt, sample_names, "[FeFe]- and [NiFe]-hydrogenase"),
                                         get_rela_modules_kegg_long(dna_rna_rela_modules, photorespiration, sample_names_mg, sample_names_mt, sample_names, "O2 respiration"),
                                         get_rela_modules_kegg_long(dna_rna_rela_modules, cofactors, sample_names_mg, sample_names_mt, sample_names, "Cofactor and vitamin metabolism"))

##Adding CAZyme counts but R-code note shown used to generate counts for CAZymes
rela_modules_kegg_long_combined <- rbind(rela_modules_kegg_long_combined,cazymes)

##Metagenome
# Get quantile breaks
q_raw_mg <- quantile(rela_modules_kegg_long_combined$relab[which(rela_modules_kegg_long_combined$Sample %in% mg)], probs = c(0, 0.25, 0.5, 0.75, 1))

# Rescale quantiles to 0–1 for gradient mapping
q_rescaled_mg <- scales::rescale(q_raw_mg, to = c(0, 1))

# Define color palette with 5 colors
color_palette_mg <- hcl.colors(5, palette = "Blue-Red 3", rev = T)

#Calculate CVs from your long data
cv_summary <- rela_modules_kegg_long_combined %>%
  group_by(type, Pathway) %>%
  summarise(
    cv_val = (sd(mean_value) / mean(mean_value)) * 100,
    mean_abundance = mean(mean_value),
    # For the CV row, we need a 'count' to satisfy the size aesthetic
    count = max(count), 
    .groups = "drop"
  ) %>%
  mutate(season = "CV (%)") # This creates our "header" row

#Combine with original data
plot_data <- bind_rows(
  rela_modules_kegg_long_combined %>% mutate(season = as.character(season)),
  cv_summary %>% mutate(mean_value = cv_val) # Use mean_value column to store CV for the color aesthetic
)

#Plot
bubble_plot <- ggplot() +
  # Layer 1: The original monthly bubbles
  geom_point(
    data = rela_modules_kegg_long_combined,
    aes(x = fct_relevel(Pathway, "CAZymes", "Carbon (re)cycling", "Acetate oxidation", 
                        "Nitrogen metabolism", "Sulfur metabolism", "Fermentation", 
                        "Peptidase [MEROPS database]", "Iron oxidation [Suhadolnik et al. (2021)]", 
                        "Manganese-oxidizing mechanisms [Wang et al. (2020)]", 
                        "Arsenic cycle [Suhadolnik et al. (2021)]", "Manganese transporter", 
                        "[FeFe]- and [NiFe]-hydrogenase", "O2 respiration", 
                        "Cofactor and vitamin metabolism"),
        y = fct_relevel(season,"lOct22", "eOct22", "Mar22","Feb22"),
        size = log10(count),
        color = mean_value)
  ) +
  # Layer 2: The CV "Header" bubbles (making them hollow or grey)
  geom_point(
    data = cv_summary,
    aes(x = Pathway, y = season, size = log10(count)),
    color = "grey80", alpha = 0.5
  ) +
  # Layer 3: The actual CV numbers
  geom_text(
    data = cv_summary,
    aes(x = Pathway, y = season, label = paste0(round(cv_val, 0), "%")),
    family = "Times New Roman", size = 2, color = "black"
  ) +
  facet_grid(fct_relevel(type, "metagenome", "metatranscriptome") ~ ., switch = "y") +
  # Keep your existing scale_color_gradientn and theme...
  scale_color_gradientn(
    colors = color_palette,
    values = q_rescaled,
    limits = range(q_raw),
    # ... rest of your scale code
  ) +
  theme_minimal(base_size = 12, base_family = "Times New Roman") +
  labs(
    color = "Relative\nabundance",
    size = "Number of genes (log scale)"
  ) +
  theme(
    axis.text = element_text(colour = "black"),
    axis.text.x = element_text(angle = 90, hjust = 0),
    axis.title = element_blank(),
    legend.position = "bottom",
    panel.grid = element_blank()
  ) +
  scale_x_discrete(position = "top",labels = c(
    "Peptidase [MEROPS database]" = "Peptidase", 
    "Iron oxidation [Suhadolnik et al. (2021)]" = "Iron cycling", 
    "Manganese-oxidizing mechanisms [Wang et al. (2020)]" = "Manganese-oxidizing mechanisms",
    "Arsenic cycle [Suhadolnik et al. (2021)]" = "Arsenic cycle", 
    "Manganese transporter" = "Manganese transporter", 
    "[FeFe]- and [NiFe]-hydrogenase" = "[FeFe]- and [NiFe]-hydrogenase"
  ))

```

### Overview of Microbial abundance/expression [Supplementary figure 10]

```
##metagenome_counts_gtdb is supplementary table S8

suppressMessages(library(SummarizedExperiment))
taxa <- as.matrix(metagenome_counts_gtdb[,c(1:8)])

data <- SummarizedExperiment(assays = list(counts=as.matrix(metagenome_counts_gtdb[,c(9:24)],
                                                            row.names=metagenome_counts_gtdb[,1])),
                             rowData = taxa,colData = DataFrame(samples=colnames(metagenome_counts_gtdb)[9:24],
                                                                type=str_split_fixed(colnames(metagenome_counts_gtdb)[9:24],"_",n=2)[,1],
                                                                time=str_split_fixed(colnames(metagenome_counts_gtdb)[9:24],"_",n=2)[,2]))
##Transforming raw counts to relative abundances [column normalization] and z-scores [row normalization]
assayNames(data)[1] <- "counts"
tse <- mia::transformAssay(data, method = "relabundance")
####Z-scores for relative counts####
# Calculate z-scores across the 4 time points for each species (i.e., row) and module (metagenome, metatranscriptome)
data_zscores_dna <- mia::transformAssay(tse[,c(2,4,1,3)], method = "standardize",assay.type = "relabundance", MARGIN = "features")
data_zscores_rna <- mia::transformAssay(tse[,c(8,9,10,14,15,16,11,6,7,5,12,13)], method = "standardize",assay.type = "relabundance", MARGIN = "features")

##Merging necessary information
metagenome_counts_gtdb_zscores <- bind_cols(metagenome_counts_gtdb[,c(1:8)],assay(data_zscores_dna,"standardize"),assay(data_zscores_rna,"standardize"))
zscores_matrix_allTaxa <- as.matrix(metagenome_counts_gtdb_zscores[, 9:24])
rownames(zscores_matrix_allTaxa) <- paste(metagenome_counts_gtdb_zscores$Kingdom,
                                          metagenome_counts_gtdb_zscores$Phylum,
                                          metagenome_counts_gtdb_zscores$Class,
                                          metagenome_counts_gtdb_zscores$Order,
                                          metagenome_counts_gtdb_zscores$Species,
                                          sep = ";")
rownames(zscores_matrix_allTaxa) <- gsub(";NA;NA;NA;NA","",rownames(zscores_matrix_allTaxa))

# zscores_matrix_allTaxa <- zscores_matrix_allTaxa[,c(2,4,1,3,8,9,10,14,15,16,11,6,7,5,12,13)]
colnames(zscores_matrix_allTaxa) <- str_split_fixed(colnames(zscores_matrix_allTaxa),"\\...",n=2)[,1]
amyrose_palette <- hcl.colors(3, palette = "Fall")
zscores_matrix_allTaxa_hm <- Heatmap(zscores_matrix_allTaxa[-11,c(4,3,2,1,rev(5:16))],
                                     name = "Z-score",                        # Title for the legend
                                     column_labels = str_split_fixed(colnames(zscores_matrix_allTaxa)[c(4,3,2,1,rev(5:16))],"_",n=2)[,2],
                                     row_labels = c(rownames(zscores_matrix_allTaxa)[c(1:10,12,13,14)],paste(metagenome_counts_gtdb_zscores$Class[15:51],metagenome_counts_gtdb_zscores$Order[15:51],metagenome_counts_gtdb_zscores$Species[15:51],sep = ";")),
                                     col = colorRamp2(c(range(zscores_matrix_allTaxa)[1],0,range(zscores_matrix_allTaxa)[2]), amyrose_palette),  # Color scale for z-scores
                                     show_row_names = TRUE,                   # Show row names (time points)
                                     show_column_names = TRUE,                # Show column names (species/taxa)
                                     row_names_side = "left",                 # Place row names on the left
                                     column_names_side = "bottom",               # Place column names on the top
                                     cluster_rows = F,                     # Cluster rows (time points)
                                     cluster_columns = F,                  # Cluster columns (species/taxa)
                                     column_dend_side = "top",
                                     row_dend_side = "left",
                                     show_row_dend = F,
                                     heatmap_legend_param = list(title = "Z-scores",legend_direction = "vertical"),  # Customize the legend
                                     rect_gp = gpar(col = "white", lwd = 2),
                                     row_names_gp = gpar(fontsize = 6,fontfamily="Times New Roman"),
                                     column_names_gp = gpar(fontsize = 8,fontfamily="Times New Roman"),
                                     #row_km = 4,
                                     column_names_rot = 90,
                                     row_names_centered = FALSE, 
                                     column_names_centered = TRUE,
                                     column_split = c(1,1,1,1,2,2,2,3,3,3,4,4,4,5,5,5), row_split = c(rep(1,13),2,3,rep(4,5),rep(5,3),rep(6,3),rep(7,2),rep(8,10),rep(9,1),rep(10,2),rep(11,8),12),
                                     row_gap = unit(0.3,"cm"),column_gap = unit(0.3,"cm"),
                                     row_names_max_width = max_text_width(rownames(zscores_matrix_allTaxa), gp = gpar(fontsize = 8)),
                                     width = unit(8,"cm"),height = unit(16,"cm"),
                                     left_annotation = rowAnnotation(
                                       Kingdom = metagenome_counts_gtdb_zscores$Kingdom[-11],
                                       Phylum = metagenome_counts_gtdb_zscores$Phylum[-11],
                                       col = list(Kingdom = c("d__Archaea"="#BF00FF","d__Bacteria"="gold","Unclassified Archaea Feb22"="#BF00FF","Unclassified Archaea Mar22"="#BF00FF","Unclassified Archaea co-assembly"="#BF00FF","Unclassified Archaea eOct22"="#BF00FF",
                                                              "Unclassified Archaea lOct22"="#BF00FF","Unclassified Bacteria Feb22"="gold","Unclassified Bacteria Mar22"="gold","Unclassified Bacteria co-assembly"="gold",
                                                              "Unclassified Bacteria eOct22"="gold","Unclassified Bacteria lOct22"="gold","Unclassified Mar22"="lightgrey","Unclassified co-assembly"="lightgrey","Unclassified lOct22"="lightgrey"),
                                                  Phylum = c("NA"="lightgrey","p__Thermoplasmatota"='#e6194b',"p__Acidobacteriota"="#bfef45","p__Actinomycetota"='#4363d8',"p__Bacteroidota"= '#f032e6',"p__Chloroflexota"='#3cb44b',
                                                             "p__Cyanobacteriota"='#000000',"p__Desulfobacterota"= '#9a6324',"p__Myxococcota"= '#e6beff',"p__Planctomycetota"='#f58231',
                                                             "p__Pseudomonadota"= '#fabebe',"p__Verrucomicrobiota"= '#000075')),
                                       gap=unit(1,"mm"),annotation_name_gp=gpar(fontsize = 10,fontfamily="Times New Roman"),
                                       annotation_name_rot=90),
                                     top_annotation = columnAnnotation(
                                       Type = str_split_fixed(colnames(zscores_matrix_allTaxa),"_",n=2)[,1],
                                       col = list(Type = c("metagenome"="#089392","metatranscriptome"="#CF597E")),
                                       gap=unit(2,"mm"),annotation_name_gp=gpar(fontsize = 10,fontfamily="Times New Roman"),
                                       annotation_name_rot=0)
)
```
### Differential Expression as denoted by KEGG modules and taxonomic distribution for nitrogen metabolism, sulfur metabolism and iron cycling. [Figure 6]
```
suppressMessages(library(data.table))
suppressMessages(library(tidyverse))
suppressMessages(library(ComplexHeatmap))
suppressMessages(library(circlize))
suppressMessages(library(factoextra))
suppressMessages(library(phyloseq))

####load_data####
Supplementary table S8 relative abundances (dna_rna_relab_modules) and rclr transformed (dna_rna_rclr_modules)
#####HEATMAPS####
################ Nitrogen Metabolism HM ##################
nitrogen_met_rclr_modules <- dna_rna_rclr_modules %>% filter(CLASS_specificPathway.KEGG == "Nitrogen metabolism" | CLASS_specificPathway.OMd == "Nitrogen metabolism")
nitrogen_met_rclr_modules$NAME[which(is.na(nitrogen_met_rclr_modules$NAME))] <- nitrogen_met_rclr_modules$product[which(is.na(nitrogen_met_rclr_modules$NAME))]

sample_names <- c("metagenome_eOct22_R1","metagenome_Feb22_R1", "metagenome_lOct22_R1","metagenome_Mar22_R1","metatranscriptome_eOct22_R1","metatranscriptome_eOct22_R2",
                  "metatranscriptome_eOct22_R3","metatranscriptome_Feb22_R1","metatranscriptome_Feb22_R2","metatranscriptome_Feb22_R3","metatranscriptome_lOct22_R1","metatranscriptome_lOct22_R2",
                  "metatranscriptome_lOct22_R3","metatranscriptome_Mar22_R1","metatranscriptome_Mar22_R2","metatranscriptome_Mar22_R3")

df <- nitrogen_met_rclr_modules %>% group_by(NAME) %>% summarise(across(all_of(sample_names), mean),count = n())

colnames(df) <- gsub("metatranscriptome_","",colnames(df))
colnames(df) <- gsub("metagenome_","",colnames(df))
df <- df[,c(1,18,3,5,2,4,9:11,15:17,6,7,8,12,13,14)]
color_palette <- hcl.colors(3, palette = "Blue-Yellow 3",rev = T)
ranges_palette <- c(range(as.matrix(df[,c(3:18)]))[1],-0.01,range(as.matrix(df[,c(3:18)]))[2])
df_hm_nm <- Heatmap(as.matrix(df[,c(3:18)]),
                 row_labels = df$NAME,
                 column_labels = gsub("_R[1-3]","",colnames(df)[3:18]),
                 name = "df_energy",                        # Title for the legend
                 col = colorRamp2(ranges_palette, color_palette),  # Color scale for z-scores
                 show_row_names = TRUE,                   # Show row names (time points)
                 show_column_names = TRUE,                # Show column names (species/taxa)
                 row_names_side = "left",                 # Place row names on the left
                 column_names_side = "bottom",               # Place column names on the top
                 cluster_rows = T,                     # Cluster rows (time points)
                 cluster_columns = F,                  # Cluster columns (species/taxa)
                 show_row_dend = F,
                 heatmap_legend_param = list(title = "Robust CLR"),  # Customize the legend
                 rect_gp = gpar(col = "white", lwd = 0.5),
                 row_names_gp = gpar(fontsize = 10,fontfamily="Times New Roman"),
                 column_names_gp = gpar(fontsize = 10,fontfamily="Times New Roman"),
                 #row_split = names(text_annotations_energy),row_title = NULL, 
                 column_split = c(1,1,1,1,2,2,2,3,3,3,4,4,4,5,5,5),column_title = "Nitrogen metabolism", column_title_gp = gpar(fontsize = 14,fontfamily="Times New Roman"),
                 # row_km = 6,
                 column_names_rot = 90,
                 row_names_centered = FALSE, 
                 column_names_centered = TRUE,
                 row_names_max_width = max_text_width(df$NAME, gp = gpar(fontsize = 8)),
                 row_dend_width=unit(8,"mm"),
                 column_dend_height = unit(5,"mm"),
                 width = unit(6,"cm"), height = unit(3,"cm"),
                 right_annotation = rowAnnotation(
                   `No. of Genes` = anno_barplot(df$count,border = T,gp = gpar(fill = "black", col = "black"),width = unit(2,"cm")),
                   #`Significant score` = anno_barplot(df$significant_score,border = T,gp = gpar(fill = "black", col = "black"),width = unit(3,"cm")),
                   #textbox = anno_textbox(names(text_annotations_energy), text_annotations_energy,by = "anno_block", background_gp = gpar(fill="transparent",col="transparent"),gp=gpar(fontsize = 6,fontfamily="Times New Roman",color="black")),
                   gap=unit(1,"mm"),annotation_name_gp=gpar(fontsize = 10,fontfamily="Times New Roman"),
                   annotation_name_rot=0),
                 top_annotation = columnAnnotation(
                   Type = c(rep("metagenome",4),rep("metatranscriptome",12)),
                   col = list(Type = c("metagenome"="#089392","metatranscriptome"="#CF597E")),
                   gap=unit(2,"mm"),annotation_name_gp=gpar(fontsize = 10,fontfamily="Times New Roman"),
                   annotation_name_rot=0, annotation_name_side = "left")
)

################ Sulfur Metabolism HM  ##################
sulfur_met_rclr_modules <- dna_rna_rclr_modules %>% filter(CLASS_specificPathway.KEGG == "Sulfur metabolism" | CLASS_specificPathway.OMd == "Sulfur metabolism")
sulfur_met_rclr_modules$NAME[which(is.na(sulfur_met_rclr_modules$NAME))] <- sulfur_met_rclr_modules$product[which(is.na(sulfur_met_rclr_modules$NAME))]
sulfur_met_rclr_modules$NAME[which(sulfur_met_rclr_modules$CLASS_specificPathway.KEGG == "Methane metabolism")] <- sulfur_met_rclr_modules$product[which(sulfur_met_rclr_modules$CLASS_specificPathway.KEGG == "Methane metabolism")]

sample_names <- c("metagenome_eOct22_R1","metagenome_Feb22_R1", "metagenome_lOct22_R1","metagenome_Mar22_R1","metatranscriptome_eOct22_R1","metatranscriptome_eOct22_R2",
                  "metatranscriptome_eOct22_R3","metatranscriptome_Feb22_R1","metatranscriptome_Feb22_R2","metatranscriptome_Feb22_R3","metatranscriptome_lOct22_R1","metatranscriptome_lOct22_R2",
                  "metatranscriptome_lOct22_R3","metatranscriptome_Mar22_R1","metatranscriptome_Mar22_R2","metatranscriptome_Mar22_R3")

df <- sulfur_met_rclr_modules %>% group_by(NAME) %>% summarise(across(all_of(sample_names), mean),count = n())

colnames(df) <- gsub("metatranscriptome_","",colnames(df))
colnames(df) <- gsub("metagenome_","",colnames(df))

df <- df[,c(1,18,3,5,2,4,9:11,15:17,6,7,8,12,13,14)]
color_palette <- hcl.colors(3, palette = "Blue-Yellow 3",rev = T)
ranges_palette <- c(range(as.matrix(df[,c(3:18)]))[1],-0.01,range(as.matrix(df[,c(3:18)]))[2])
df_hm_sm <- Heatmap(as.matrix(df[,c(3:18)]),
                 row_labels = df$NAME,
                 column_labels = gsub("_R[1-3]","",colnames(df)[3:18]),
                 name = "df_energy",                        # Title for the legend
                 col = colorRamp2(ranges_palette, color_palette),  # Color scale for z-scores
                 show_row_names = TRUE,                   # Show row names (time points)
                 show_column_names = TRUE,                # Show column names (species/taxa)
                 row_names_side = "left",                 # Place row names on the left
                 column_names_side = "bottom",               # Place column names on the top
                 cluster_rows = T,                     # Cluster rows (time points)
                 cluster_columns = F,                  # Cluster columns (species/taxa)
                 show_row_dend = F,
                 heatmap_legend_param = list(title = "Robust CLR"),  # Customize the legend
                 rect_gp = gpar(col = "white", lwd = 0.5),
                 row_names_gp = gpar(fontsize = 10,fontfamily="Times New Roman"),
                 column_names_gp = gpar(fontsize = 10,fontfamily="Times New Roman"),
                 #row_split = names(text_annotations_energy),row_title = NULL, 
                 column_split = c(1,1,1,1,2,2,2,3,3,3,4,4,4,5,5,5),column_title = "Sulfur metabolism", column_title_gp = gpar(fontsize = 14,fontfamily="Times New Roman"),
                 # row_km = 6,
                 column_names_rot = 90,
                 row_names_centered = FALSE, 
                 column_names_centered = TRUE,
                 row_names_max_width = max_text_width(df$NAME, gp = gpar(fontsize = 8)),
                 row_dend_width=unit(8,"mm"),
                 column_dend_height = unit(5,"mm"),
                 width = unit(6,"cm"), height = unit(4.5,"cm"),
                 right_annotation = rowAnnotation(
                   `No. of Genes` = anno_barplot(df$count,border = T,gp = gpar(fill = "black", col = "black"),width = unit(2,"cm")),
                   #`Significant score` = anno_barplot(df$significant_score,border = T,gp = gpar(fill = "black", col = "black"),width = unit(3,"cm")),
                   #textbox = anno_textbox(names(text_annotations_energy), text_annotations_energy,by = "anno_block", background_gp = gpar(fill="transparent",col="transparent"),gp=gpar(fontsize = 6,fontfamily="Times New Roman",color="black")),
                   gap=unit(1,"mm"),annotation_name_gp=gpar(fontsize = 10,fontfamily="Times New Roman"),
                   annotation_name_rot=0),
                 top_annotation = columnAnnotation(
                   Type = c(rep("metagenome",4),rep("metatranscriptome",12)),
                   col = list(Type = c("metagenome"="#089392","metatranscriptome"="#CF597E")),
                   gap=unit(2,"mm"),annotation_name_gp=gpar(fontsize = 10,fontfamily="Times New Roman"),
                   annotation_name_rot=0, annotation_name_side = "left")
)

################ Iron cycling HM  ##################
iron_rclr_modules <- dna_rna_rclr_modules %>% filter(CLASS_specificPathway.KEGG == "Iron oxidation [Suhadolnik et al. (2021)]" | CLASS_specificPathway.OMd == "Iron oxidation [Suhadolnik et al. (2021)]")
iron_rclr_modules$NAME[which(is.na(iron_rclr_modules$NAME))] <- iron_rclr_modules$product[which(is.na(iron_rclr_modules$NAME))]

sample_names <- c("metagenome_eOct22_R1","metagenome_Feb22_R1", "metagenome_lOct22_R1","metagenome_Mar22_R1","metatranscriptome_eOct22_R1","metatranscriptome_eOct22_R2",
                  "metatranscriptome_eOct22_R3","metatranscriptome_Feb22_R1","metatranscriptome_Feb22_R2","metatranscriptome_Feb22_R3","metatranscriptome_lOct22_R1","metatranscriptome_lOct22_R2",
                  "metatranscriptome_lOct22_R3","metatranscriptome_Mar22_R1","metatranscriptome_Mar22_R2","metatranscriptome_Mar22_R3")

df <- iron_rclr_modules %>% group_by(NAME) %>% summarise(across(all_of(sample_names), mean),count = n()) 

colnames(df) <- gsub("metatranscriptome_","",colnames(df))
colnames(df) <- gsub("metagenome_","",colnames(df))

df <- df[,c(1,18,3,5,2,4,9:11,15:17,6,7,8,12,13,14)]
color_palette <- hcl.colors(3, palette = "Blue-Yellow 3",rev = T)
ranges_palette <- c(range(as.matrix(df[,c(3:18)]))[1],-0.01,range(as.matrix(df[,c(3:18)]))[2])
df_hm_ic <- Heatmap(as.matrix(df[,c(3:18)]),
                 row_labels = df$NAME,
                 column_labels = gsub("_R[1-3]","",colnames(df)[3:18]),
                 name = "df_energy",                        # Title for the legend
                 col = colorRamp2(ranges_palette, color_palette),  # Color scale for z-scores
                 show_row_names = TRUE,                   # Show row names (time points)
                 show_column_names = TRUE,                # Show column names (species/taxa)
                 row_names_side = "left",                 # Place row names on the left
                 column_names_side = "bottom",               # Place column names on the top
                 cluster_rows = T,                     # Cluster rows (time points)
                 cluster_columns = F,                  # Cluster columns (species/taxa)
                 show_row_dend = F,
                 heatmap_legend_param = list(title = "Robust CLR"),  # Customize the legend
                 rect_gp = gpar(col = "white", lwd = 0.5),
                 row_names_gp = gpar(fontsize = 10,fontfamily="Times New Roman"),
                 column_names_gp = gpar(fontsize = 10,fontfamily="Times New Roman"),
                 #row_split = names(text_annotations_energy),row_title = NULL,
                 column_split = c(1,1,1,1,2,2,2,3,3,3,4,4,4,5,5,5),column_title = "Iron cycling", column_title_gp = gpar(fontsize = 14,fontfamily="Times New Roman"),
                 # row_km = 6,
                 column_names_rot = 90,
                 row_names_centered = FALSE, 
                 column_names_centered = TRUE,
                 row_names_max_width = max_text_width(df$NAME, gp = gpar(fontsize = 8)),
                 row_dend_width=unit(8,"mm"),
                 column_dend_height = unit(5,"mm"),
                 width = unit(6,"cm"), height = unit(9,"cm"),
                 right_annotation = rowAnnotation(
                   `No. of Genes` = anno_barplot(df$count,border = T,gp = gpar(fill = "black", col = "black"),width = unit(2,"cm")),
                   #`Significant score` = anno_barplot(df$significant_score,border = T,gp = gpar(fill = "black", col = "black"),width = unit(3,"cm")),
                   #textbox = anno_textbox(names(text_annotations_energy), text_annotations_energy,by = "anno_block", background_gp = gpar(fill="transparent",col="transparent"),gp=gpar(fontsize = 6,fontfamily="Times New Roman",color="black")),
                   gap=unit(1,"mm"),annotation_name_gp=gpar(fontsize = 10,fontfamily="Times New Roman"),
                   annotation_name_rot=0),
                 top_annotation = columnAnnotation(
                   Type = c(rep("metagenome",4),rep("metatranscriptome",12)),
                   col = list(Type = c("metagenome"="#089392","metatranscriptome"="#CF597E")),
                   gap=unit(2,"mm"),annotation_name_gp=gpar(fontsize = 10,fontfamily="Times New Roman"),
                   annotation_name_rot=0, annotation_name_side = "left")
)

```
### Carbon metabolism metatranscritomic abundances and PCA [Supplementary Figure S12B]

```
suppressMessages(library(data.table))
suppressMessages(library(tidyverse))
suppressMessages(library(ggfortify))

##Data
dna_rna_rclr_modules <- fread("Supplementary Table S8",stringsAsFactors = F,data.table = F)
aggregate_seasonal_means <- function(data, sample_names, group_cols) {
  # Separate seasonal replicate structure
  data_long <- data %>%
    pivot_longer(cols = sample_names, names_to = "samples", values_to = "value") %>%
    separate(samples, into = c("type", "season", "replicate"), sep = "_", remove = FALSE, convert = TRUE) %>%
    group_by(across(all_of(group_cols)), type, season) %>%
    summarise(mean_value = mean(value, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(names_from = c(type, season), values_from = mean_value)
  
  return(data_long)
}
carbon_met_rclr_modules <- dna_rna_rclr_modules %>% filter(CLASS_specificPathway.KEGG %in% c("Carbon fixation") | CLASS_specificPathway.OMd %in% c("Carbon fixation"))

carbon_met_rclr_modules$NAME[which(is.na(carbon_met_rclr_modules$NAME))] <- carbon_met_rclr_modules$product[which(is.na(carbon_met_rclr_modules$NAME))]

sample_names <- c("metagenome_eOct22_R1","metagenome_Feb22_R1", "metagenome_lOct22_R1","metagenome_Mar22_R1","metatranscriptome_eOct22_R1","metatranscriptome_eOct22_R2",
                  "metatranscriptome_eOct22_R3","metatranscriptome_Feb22_R1","metatranscriptome_Feb22_R2","metatranscriptome_Feb22_R3","metatranscriptome_lOct22_R1","metatranscriptome_lOct22_R2",
                  "metatranscriptome_lOct22_R3","metatranscriptome_Mar22_R1","metatranscriptome_Mar22_R2","metatranscriptome_Mar22_R3")

df_cf <- carbon_met_rclr_modules %>% group_by(NAME) %>% summarise(across(all_of(sample_names), mean),count = n())
group_names <- c("NAME")
df_cf <- aggregate_seasonal_means(df_cf,sample_names,group_names)
df_cf <- df_cf[which(!df_cf$NAME %in% c("Carbonic anhydrase 2","Carbonic anhydrase")),]

###PCA
pca_matrix <- as.matrix(t(df_cf[,-1]))
colnames(pca_matrix) <- df_cf$NAME

keep <- apply(pca_matrix[5:8,], 2, sd, na.rm = TRUE) > 0
wide_df <- pca_matrix[5:8,][, keep, drop = FALSE]
pca_res_mt <- prcomp(wide_df, scale. = TRUE)

biplot_mt <- factoextra::fviz_pca_biplot(pca_res_mt, repel = TRUE, col.var = "#CF597E", # Variables color
                                         col.ind = "black",  # Individuals color
                                         pointsize = 4,            # bigger season dots
                                         arrowsize = 0.4,# thinner pathway arrows
                                         title = "Seasonal variation in metatranscriptomic pathway profiles (PCA biplot)")

```