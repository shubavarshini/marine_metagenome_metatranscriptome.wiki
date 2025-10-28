Disclaimer: The count data obtained after Salmon quantification on contig or gene sequences were analyzed using custom R scripts. Therefore, selected R code used to generate the figures in the manuscript is shown. All R code was written in RStudio 2024.09.1+394 "Cranberry Hibiscus" Release (a1fe401fc08c232d470278d1bc362d05d79753d9, 2024-11-03) for Ubuntu Jammy and executed in R 4.4.2. 

### Quality assessment of metagenome-assembled genomes (MAGs) using CheckM [Supplementary Figure S2]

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

### PCoA of coding sequence (CDS) gene abundances was performed after rCLR transformation of relative counts for both metagenome and metatranscriptome samples. PCoA plots were generated using robust Aitchison distances to accommodate the rCLR-transformed data. [Figure S10]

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

### Differential expression analysis was followed by pathway enrichment using the FRY method to identify statistically significant KEGG modules. [Figure 6 and Supplementary Figure S11]

```
##Supplementary Table S6 and Figure S19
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

##Supplementary Table S7 and Figure 6
#PValue
# View result
filtered_table <- long_table %>%
  group_by(KEGG_ID, NGenes, NAME, PATHWAY_MAP, ORTHOLOGY, CLASS) %>%
  filter(any(PValue <= 0.05)) %>%
  ungroup()

##For bar plot directions
filtered_table$Regulation <- ifelse(filtered_table$Direction == "Up", filtered_table$NGenes * 1, filtered_table$NGenes * -1)
filtered_table$CLASS_modified <- str_split_fixed(filtered_table$CLASS,pattern = ";",n=3)[,2]

##For significance asterisk (*)
filtered_table <-  filtered_table %>% mutate(label = case_when(
  PValue > 0.05 ~ "",
  PValue <= 0.05 ~ "*",
  !is.na(PValue) ~ ""))

pvalue_plot <- ggplot(filtered_table, aes(x = Regulation/100, y = NAME, group = NAME, fill = PValue)) +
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
                                         get_rela_modules_kegg_long(dna_rna_rela_modules, photorespiration, sample_names_mg, sample_names_mt, sample_names, "Light-Driven Oxygen-Releasing Systems"),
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

# Plot
bubble_plot_mg <- ggplot(rela_modules_kegg_long_combined[which(rela_modules_kegg_long_combined$Sample %in% mg),], aes(
  x = fct_relevel(Pathway, "Carbon fixation","Acetate oxidation","Nitrogen metabolism","Sulfur metabolism","Fermentation", "CAZymes", 
                  "Peptidase [MEROPS database]", "Iron oxidation [Suhadolnik et al. (2021)]", "Manganese-oxidizing mechanisms [Wang et al. (2020)]",
                  "Arsenic cycle [Suhadolnik et al. (2021)]", "Manganese transporter", "[FeFe]- and [NiFe]-hydrogenase"),
  y = fct_relevel(Sample,
                  "DNA_Feb22_R1", "DNA_Mar22_R1", "DNA_eOct22_R1", "DNA_lOct22_R1"),
  size = log10(count),
  color = relab
)) +
  geom_point(alpha = 0.5) +
  scale_color_gradientn(
    colors = color_palette_mg,
    values = q_rescaled_mg,                     # <- properly scaled color positions
    limits = range(q_raw_mg),                   # <- actual data range
    breaks = q_raw_mg,                          # <- legend tick positions
    labels = c("low","low","low","low","high"),  # <- custom labels
    oob = scales::squish
  ) + scale_y_discrete(labels = c(
    "DNA_Feb22_R1" = "Feb 2022",
    "DNA_Mar22_R1" = "Mar 2022",
    "DNA_eOct22_R1" = "early Oct 2022",
    "DNA_lOct22_R1" = "late Oct 2022"
  )) +
  theme_minimal(base_size = 12, base_family = "Times New Roman") +
  labs(color = "Relative\nabundance", size = "Number of genes (log scale)") + 
  theme(axis.text = element_text(colour = "black"),
        axis.text.x = element_text(angle = -90,hjust = 1), axis.title = element_blank(), legend.position = "bottom",panel.grid = element_blank()) + 
  scale_x_discrete(position = "top",labels = c(
    "Peptidase [MEROPS database]" = "Peptidase", 
    "Iron oxidation [Suhadolnik et al. (2021)]" = "Iron oxidation", 
    "Manganese-oxidizing mechanisms [Wang et al. (2020)]" = "Manganese-oxidizing mechanisms",
    "Arsenic cycle [Suhadolnik et al. (2021)]" = "Arsenic cycle", 
    "Manganese transporter" = "Manganese transporter", 
    "[FeFe]- and [NiFe]-hydrogenase" = "[FeFe]- and [NiFe]-hydrogenase"
  )) 

##Metatranscriptome
# Get quantile breaks
q_raw_mt <- quantile(rela_modules_kegg_long_combined$relab[which(rela_modules_kegg_long_combined$Sample %in% mt)], probs = c(0, 0.25, 0.5, 0.75, 1))

# Rescale quantiles to 0–1 for gradient mapping
q_rescaled_mt <- scales::rescale(q_raw_mt, to = c(0, 1))

# Define color palette with 5 colors
color_palette_mt <- hcl.colors(5, palette = "Blue-Red 3", rev = T)

# Plot
bubble_plot_mt <- ggplot(rela_modules_kegg_long_combined[which(rela_modules_kegg_long_combined$Sample %in% mt),], aes(
  x = fct_relevel(Pathway, "Carbon fixation","Acetate oxidation","Nitrogen metabolism","Sulfur metabolism","Fermentation", "CAZymes", 
                  "Peptidase [MEROPS database]", "Iron oxidation [Suhadolnik et al. (2021)]", "Manganese-oxidizing mechanisms [Wang et al. (2020)]",
                  "Arsenic cycle [Suhadolnik et al. (2021)]", "Manganese transporter", "[FeFe]- and [NiFe]-hydrogenase"),
  y = fct_relevel(Sample,
                  "RNA_Feb22_R1", "RNA_Feb22_R2", "RNA_Feb22_R3",
                  "RNA_Mar22_R1", "RNA_Mar22_R2", "RNA_Mar22_R3",
                  "RNA_eOct22_R1", "RNA_eOct22_R2", "RNA_eOct22_R3",
                  "RNA_lOct22_R1", "RNA_lOct22_R2", "RNA_lOct22_R3"),
  size = log10(count),
  color = relab
)) +
  geom_point(alpha = 0.5) +
  scale_color_gradientn(
    colors = color_palette_mt,
    values = q_rescaled_mt,                     # <- properly scaled color positions
    limits = range(q_raw_mt),                   # <- actual data range
    breaks = q_raw_mt,                          # <- legend tick positions
    labels = c("low","low","low","low","high"),  # <- custom labels
    oob = scales::squish
  ) + scale_y_discrete(labels = c(
    "RNA_Feb22_R1" = "Feb 2022",
    "RNA_Feb22_R2" = "Feb 2022",
    "RNA_Feb22_R3" = "Feb 2022",
    "RNA_Mar22_R1" = "Mar 2022",
    "RNA_Mar22_R2" = "Mar 2022",
    "RNA_Mar22_R3" = "Mar 2022",
    "RNA_eOct22_R1" = "early Oct 2022",
    "RNA_eOct22_R2" = "early Oct 2022",
    "RNA_eOct22_R3" = "early Oct 2022",
    "RNA_lOct22_R1" = "late Oct 2022",
    "RNA_lOct22_R2" = "late Oct 2022",
    "RNA_lOct22_R3" = "late Oct 2022"
  )) +
  theme_minimal(base_size = 12, base_family = "Times New Roman") +
  labs(color = "Relative\nabundance", size = "Number of genes (log scale)") + 
  theme(axis.text = element_text(colour = "black"),axis.text.x = element_blank(),axis.ticks.x = element_blank(), axis.title = element_blank(), 
        legend.position = "bottom",panel.grid = element_blank()) + 
  scale_x_discrete(position = "top")

```

### Microbial abundance/expression [second part of Figure 4]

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
### Differential Expression as denoted by KEGG modules and taxonomic distribution for CAZymes (A), carbon (re)cycling (B), nitrogen metabolism (C), sulfur metabolism (D) and iron cycling (E). [Figure 5]
```
suppressMessages(library(data.table))
suppressMessages(library(tidyverse))
suppressMessages(library(ComplexHeatmap))
suppressMessages(library(circlize))
suppressMessages(library(factoextra))
suppressMessages(library(phyloseq))

####load_data####
###Metatranscriptome labels already changed in script pathwayModuleNames_taxanomy_abundances.R

dna_rna_relabundance_modules <- fread("~/Documents/GEOMAR_Keil_oceanMicrobome_Wyler/salmonQuant_genes/individual_metabolism_plots/pathwayModuleNames_taxanomy_dna_rna_relabundance_allRows.tsv",
                                      sep="\t",stringsAsFactors = F,data.table = F)
dna_rna_rclr_modules <- fread("~/Documents/GEOMAR_Keil_oceanMicrobome_Wyler/salmonQuant_genes/individual_metabolism_plots/pathwayModuleNames_taxanomy_dna_rna_rclr_allRows.tsv",
                              sep="\t",stringsAsFactors = F,data.table = F)
#####HEATMAPS####
################ CAZymes HM ##################
cazyme_db <- fread("~/Documents/GEOMAR_Keil_oceanMicrobome_Wyler/subfam_EC_mapping.tsv",sep="\t",stringsAsFactors = F,data.table = F)
dna_rna_rclr_cazyme <- left_join(dna_rna_rclr_modules,cazyme_db,by=c("EC_number"="V2"),multiple = "first")
dna_rna_rclr_cazyme$V5[dna_rna_rclr_cazyme$EC_number == "2.4.1.-"] <- "Hexosyltransferases"
dna_rna_rclr_cazyme$V5[dna_rna_rclr_cazyme$EC_number == "1.-.-.-"] <- "Oxidoreductases"
dna_rna_rclr_cazyme <- dna_rna_rclr_cazyme %>% filter(if_all(c(V1, V3, V4, V5),~ !is.na(.x)))
dna_rna_rclr_cazyme$CAZyme <- str_extract(dna_rna_rclr_cazyme$V1,"^([A-Za-z]{2,3})")
dna_rna_rclr_cazyme$V5[which(dna_rna_rclr_cazyme$V5 == "-")] <- "Others"

sample_names <- c("metagenome_eOct22_R1","metagenome_Feb22_R1", "metagenome_lOct22_R1","metagenome_Mar22_R1","metatranscriptome_eOct22_R1","metatranscriptome_eOct22_R2",
                  "metatranscriptome_eOct22_R3","metatranscriptome_Feb22_R1","metatranscriptome_Feb22_R2","metatranscriptome_Feb22_R3","metatranscriptome_lOct22_R1","metatranscriptome_lOct22_R2",
                  "metatranscriptome_lOct22_R3","metatranscriptome_Mar22_R1","metatranscriptome_Mar22_R2","metatranscriptome_Mar22_R3")

dna_rna_rclr_cazyme_df <- dna_rna_rclr_cazyme %>% group_by(CAZyme,V5) %>% 
  summarise(count = n(),
            #significant_score= (mean(logFC)*-log10(min(adj.P.Val))), 
            across(all_of(sample_names),mean))
dna_rna_rclr_cazyme_df <- dna_rna_rclr_cazyme_df[,c(1,2,3,5,7,4,6,11,12,13,17,18,19,8,9,10,14,15,16)]
dna_rna_rclr_cazyme_df <- dna_rna_rclr_cazyme_df[which(rowSums(dna_rna_rclr_cazyme_df[,8:19]) != 0),]
colnames(dna_rna_rclr_cazyme_df) <- gsub("metagenome_|metatranscriptome_","",colnames(dna_rna_rclr_cazyme_df))


color_palette <- hcl.colors(3, palette = "Blue-Yellow 3",rev = T)
ranges_palette <- c(range(as.matrix(dna_rna_rclr_cazyme_df[,c(4:19)]))[1],-0.01,range(as.matrix(dna_rna_rclr_cazyme_df[,c(4:19)]))[2])

cazyme_hm <- Heatmap(as.matrix(dna_rna_rclr_cazyme_df[,c(4:19)]),
                     row_labels = paste(dna_rna_rclr_cazyme_df$CAZyme,dna_rna_rclr_cazyme_df$V5,sep = "-"),
                     column_labels = gsub("_R[1-3]","",colnames(dna_rna_rclr_cazyme_df)[4:19]),
                     name = "dna_rna_rclr_cazyme_df",                        # Title for the legend
                     col = colorRamp2(ranges_palette, color_palette),  # Color scale for z-scores
                     show_row_names = TRUE,                   # Show row names (time points)
                     show_column_names = TRUE,                # Show column names (species/taxa)
                     row_names_side = "left",                 # Place row names on the left
                     column_names_side = "bottom",               # Place column names on the top
                     cluster_rows = F,                     # Cluster rows (time points)
                     cluster_columns = F,                  # Cluster columns (species/taxa)
                     show_row_dend = F,
                     heatmap_legend_param = list(title = "Robust CLR"),  # Customize the legend
                     rect_gp = gpar(col = "white", lwd = 0.5),
                     row_names_gp = gpar(fontsize = 10,fontfamily="Times New Roman"),
                     column_names_gp = gpar(fontsize = 10,fontfamily="Times New Roman"),
                     column_split = c(1,1,1,1,2,2,2,3,3,3,4,4,4,5,5,5),column_title = "Carbohydrate-Active enzymes [CAZymes]", column_title_gp = gpar(fontsize = 14,fontfamily="Times New Roman"),
                     # row_km = 6,
                     column_names_rot = 90,
                     row_names_centered = FALSE, 
                     column_names_centered = TRUE,
                     row_names_max_width = max_text_width(paste(dna_rna_rclr_cazyme_df$CAZyme,dna_rna_rclr_cazyme_df$V5,sep = "-"), gp = gpar(fontsize = 8)),
                     row_dend_width=unit(8,"mm"),
                     column_dend_height = unit(5,"mm"),
                     width = unit(5,"cm"),height = unit(7,"cm"),
                     right_annotation = rowAnnotation(
                       `No. of Genes` = anno_barplot(dna_rna_rclr_cazyme_df$count,border = T,gp = gpar(fill = "black", col = "black"),width = unit(2,"cm")),
                       #`Significant score` = anno_barplot(dna_rna_rclr_cazyme_df$significant_score,border = T,gp = gpar(fill = "black", col = "black"),width = unit(2,"cm")),
                       gap=unit(0.2,"cm"),annotation_name_gp=gpar(fontsize = 10,fontfamily="Times New Roman"),
                       annotation_name_rot=0),
                     top_annotation = columnAnnotation(
                       Type = c(rep("metagenome",4),rep("metatranscriptome",12)),
                       col = list(Type = c("metagenome"="#089392","metatranscriptome"="#CF597E")),
                       gap=unit(2,"mm"),annotation_name_gp=gpar(fontsize = 10,fontfamily="Times New Roman"),
                       annotation_name_rot=0, annotation_name_side = "left")
)

################ Carbon fixation HM ##################
carbon_met_rclr_modules <- dna_rna_rclr_modules %>% filter(CLASS_specificPathway.KEGG == "Carbon fixation" | CLASS_specificPathway.OMd == "Carbon fixation" | CLASS_specificPathway.OMd == "Bacterial acetogenesis")
carbon_met_rclr_modules$NAME[which(is.na(carbon_met_rclr_modules$NAME))] <- carbon_met_rclr_modules$product[which(is.na(carbon_met_rclr_modules$NAME))]

sample_names <- c("metagenome_eOct22_R1","metagenome_Feb22_R1", "metagenome_lOct22_R1","metagenome_Mar22_R1","metatranscriptome_eOct22_R1","metatranscriptome_eOct22_R2",
                  "metatranscriptome_eOct22_R3","metatranscriptome_Feb22_R1","metatranscriptome_Feb22_R2","metatranscriptome_Feb22_R3","metatranscriptome_lOct22_R1","metatranscriptome_lOct22_R2",
                  "metatranscriptome_lOct22_R3","metatranscriptome_Mar22_R1","metatranscriptome_Mar22_R2","metatranscriptome_Mar22_R3")

df_cf <- carbon_met_rclr_modules %>% group_by(NAME) %>% summarise(across(all_of(sample_names), mean),count = n())
colnames(df_cf) <- gsub("metatranscriptome_","",colnames(df_cf))
colnames(df_cf) <- gsub("metagenome_","",colnames(df_cf))
df_cf  <- df_cf [,c(1,18,3,5,2,4,9:11,15:17,6,7,8,12,13,14)]
color_palette <- hcl.colors(3, palette = "Blue-Yellow 3",rev = T)
ranges_palette <- c(range(as.matrix(df_cf[,c(3:18)]))[1],-0.01,range(as.matrix(df_cf[,c(3:18)]))[2])
df_hm_cf <- Heatmap(as.matrix(df_cf[,c(3:18)]),
                 row_labels = df_cf$NAME,
                 column_labels = gsub("_R[1-3]","",colnames(df_cf)[3:18]),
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
                 column_split = c(1,1,1,1,2,2,2,3,3,3,4,4,4,5,5,5),column_title = "Carbon (re)cycling", column_title_gp = gpar(fontsize = 14,fontfamily="Times New Roman"),
                 # row_km = 6,
                 column_names_rot = 90,
                 row_names_centered = FALSE, 
                 column_names_centered = TRUE,
                 row_names_max_width = max_text_width(df_cf$NAME, gp = gpar(fontsize = 8)),
                 row_dend_width=unit(8,"mm"),
                 column_dend_height = unit(5,"mm"),
                 width = unit(7,"cm"), height = unit(7,"cm"),
                 right_annotation = rowAnnotation(
                   `No. of Genes` = anno_barplot(df_cf$count,border = T,gp = gpar(fill = "black", col = "black"),width = unit(2,"cm")),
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
#######################################################################################################################################################################################################
#### TAXONOMY PLOTS ####
##### CAZymes ####
dna_rna_relabundance_cazyme <- left_join(dna_rna_relabundance_modules,cazyme_db,by=c("EC_number"="V2"),multiple = "first")
dna_rna_relabundance_cazyme$V5[dna_rna_relabundance_cazyme$EC_number == "2.4.1.-"] <- "Hexosyltransferases"
dna_rna_relabundance_cazyme$V5[dna_rna_relabundance_cazyme$EC_number == "1.-.-.-"] <- "Oxidoreductases"
dna_rna_relabundance_cazyme <- dna_rna_relabundance_cazyme %>% filter(if_all(c(V1, V3, V4, V5),~ !is.na(.x)))
dna_rna_relabundance_cazyme$CAZyme <- str_extract(dna_rna_relabundance_cazyme$V1,"^([A-Za-z]{2,3})")
dna_rna_relabundance_cazyme$V5[which(dna_rna_relabundance_cazyme$V5 == "-")] <- "Others"

sample_names <- c("metagenome_eOct22_R1","metagenome_Feb22_R1", "metagenome_lOct22_R1","metagenome_Mar22_R1","metatranscriptome_eOct22_R1","metatranscriptome_eOct22_R2",
                  "metatranscriptome_eOct22_R3","metatranscriptome_Feb22_R1","metatranscriptome_Feb22_R2","metatranscriptome_Feb22_R3","metatranscriptome_lOct22_R1","metatranscriptome_lOct22_R2",
                  "metatranscriptome_lOct22_R3","metatranscriptome_Mar22_R1","metatranscriptome_Mar22_R2","metatranscriptome_Mar22_R3")

dna_rna_relabundance_cazyme_df_taxa <- dna_rna_relabundance_cazyme %>% group_by(classification) %>% 
  summarise(count = n(),
            #significant_score= (mean(logFC)*-log10(min(adj.P.Val))), 
            across(all_of(sample_names),sum)) %>% 
  separate(classification,into = c("Kingdom","Phylum","Class","Order","Family","Genus","Species"), sep = ";",remove = F,convert = T)

dna_rna_relabundance_cazyme_df_taxa$classification[37] <- "Unclassified"

library("phyloseq")
otu <- as.matrix(dna_rna_relabundance_cazyme_df_taxa[,sample_names])
colnames(otu) <- gsub("metatranscriptome_","",colnames(otu))
colnames(otu) <- gsub("metagenome","DNA",colnames(otu))
rownames(otu) <- dna_rna_relabundance_cazyme_df_taxa$classification
taxa <- as.matrix(dna_rna_relabundance_cazyme_df_taxa[,c("Kingdom","Phylum","Class","Order","Family","Genus","Species")])
rownames(taxa) <- dna_rna_relabundance_cazyme_df_taxa$classification

OTU = otu_table(otu, taxa_are_rows = TRUE)
TAX = tax_table(taxa)
physeq = phyloseq(OTU, TAX)
physeq <- microViz::tax_fix(physeq)
sample_order_vec <- c("DNA_lOct22_R1","DNA_eOct22_R1","DNA_Mar22_R1","DNA_Feb22_R1",
                      "lOct22_R1","lOct22_R2","lOct22_R3",
                      "lOct22_R1","lOct22_R2","lOct22_R3",
                      "Mar22_R1", "Mar22_R2","Mar22_R3",
                      "Feb22_R1","Feb22_R2","Feb22_R3")

# Create a sample_data dataframe
sdf <- data.frame(
  SAMPLE = sample_names(physeq),
  new_label = gsub("_R[1-3]", "", sample_names(physeq))
)
rownames(sdf) <- sdf$SAMPLE

# Attach it to the phyloseq object
physeq_cazyme <- merge_phyloseq(physeq, sample_data(sdf))

taxa_order_plot_cazymes <- physeq_cazyme %>% microViz::comp_barplot(tax_level = "Order", order_with_all_taxa = TRUE, merge_other = FALSE,
    bar_outline_colour = TRUE, sample_order = sample_order_vec, n_taxa = 20,
    tax_transform_for_plot = "identity", label = "new_label",   # <- name of the new sample_data column
    bar_width = 0.95, palette = microViz::distinct_palette(pal = "kelly", add = "lightgrey")
  ) + coord_flip() + guides(fill = guide_legend(ncol = 1))

#####Carbon fixation#####
carbon_met_relabundanc_modules <- dna_rna_relabundance_modules %>% filter(CLASS_specificPathway.KEGG == "Carbon fixation" | CLASS_specificPathway.OMd == "Carbon fixation" | CLASS_specificPathway.OMd == "Bacterial acetogenesis")
carbon_met_relabundanc_modules$NAME[which(is.na(carbon_met_relabundanc_modules$NAME))] <- carbon_met_relabundanc_modules$product[which(is.na(carbon_met_relabundanc_modules$NAME))]

dna_rna_relabundance_energymet_taxa <- carbon_met_relabundanc_modules %>% 
  group_by(classification) %>% 
  summarise(across(all_of(c(sample_names,"count")),sum)) %>% 
  separate(classification,into = c("Kingdom","Phylum","Class","Order","Family","Genus","Species"), sep = ";",remove = F,convert = T)

otu <- as.matrix(dna_rna_relabundance_energymet_taxa[,sample_names])
colnames(otu) <- gsub("metatranscriptome_","",colnames(otu))
colnames(otu) <- gsub("metagenome","DNA",colnames(otu))
rownames(otu) <- dna_rna_relabundance_energymet_taxa$classification
taxa <- as.matrix(dna_rna_relabundance_energymet_taxa[,c("Kingdom","Phylum","Class","Order","Family","Genus","Species")])
rownames(taxa) <- dna_rna_relabundance_energymet_taxa$classification

OTU = otu_table(otu, taxa_are_rows = TRUE)
TAX = tax_table(taxa)
physeq = phyloseq(OTU, TAX)
physeq <- microViz::tax_fix(physeq)
sample_order_vec <- c("DNA_lOct22_R1","DNA_eOct22_R1","DNA_Mar22_R1","DNA_Feb22_R1",
                      "lOct22_R1","lOct22_R2","lOct22_R3",
                      "lOct22_R1","lOct22_R2","lOct22_R3",
                      "Mar22_R1", "Mar22_R2","Mar22_R3",
                      "Feb22_R1","Feb22_R2","Feb22_R3")

# Create a sample_data dataframe
sdf <- data.frame(SAMPLE = sample_names(physeq), new_label = gsub("_R[1-3]", "", sample_names(physeq)))
rownames(sdf) <- sdf$SAMPLE

# Attach it to the phyloseq object
physeq_cf <- merge_phyloseq(physeq, sample_data(sdf))

# Now plot, using the column name (not the vector) for label
taxa_order_plot_cf <- physeq_cf %>% microViz::comp_barplot(tax_level = "Order",order_with_all_taxa = TRUE,merge_other = FALSE,
    bar_outline_colour = TRUE, sample_order = sample_order_vec, n_taxa = 20,
    tax_transform_for_plot = "identity",label = "new_label",   # <- name of the new sample_data column
    bar_width = 0.95, palette = microViz::distinct_palette(pal = "kelly", add = "lightgrey")
  ) + coord_flip() + guides(fill = guide_legend(ncol = 1))

#####Nitrogen metabolism#####
nitrogen_met_relabundanc_modules <- dna_rna_relabundance_modules %>% filter(CLASS_specificPathway.KEGG == "Nitrogen metabolism" | CLASS_specificPathway.OMd == "Nitrogen metabolism")
nitrogen_met_relabundanc_modules$NAME[which(is.na(nitrogen_met_relabundanc_modules$NAME))] <- nitrogen_met_relabundanc_modules$product[which(is.na(nitrogen_met_relabundanc_modules$NAME))]

dna_rna_relabundance_energymet_taxa <- nitrogen_met_relabundanc_modules %>% 
  group_by(classification) %>% 
  summarise(across(all_of(c(sample_names,"count")),sum)) %>% 
  separate(classification,into = c("Kingdom","Phylum","Class","Order","Family","Genus","Species"), sep = ";",remove = F,convert = T)

otu <- as.matrix(dna_rna_relabundance_energymet_taxa[,sample_names])
colnames(otu) <- gsub("metatranscriptome_","",colnames(otu))
colnames(otu) <- gsub("metagenome","DNA",colnames(otu))
rownames(otu) <- dna_rna_relabundance_energymet_taxa$classification
taxa <- as.matrix(dna_rna_relabundance_energymet_taxa[,c("Kingdom","Phylum","Class","Order","Family","Genus","Species")])
rownames(taxa) <- dna_rna_relabundance_energymet_taxa$classification

OTU = otu_table(otu, taxa_are_rows = TRUE)
TAX = tax_table(taxa)
physeq = phyloseq(OTU, TAX)
physeq <- microViz::tax_fix(physeq)
sample_order_vec <- c("DNA_lOct22_R1","DNA_eOct22_R1","DNA_Mar22_R1","DNA_Feb22_R1",
                      "lOct22_R1","lOct22_R2","lOct22_R3",
                      "lOct22_R1","lOct22_R2","lOct22_R3",
                      "Mar22_R1", "Mar22_R2","Mar22_R3",
                      "Feb22_R1","Feb22_R2","Feb22_R3")

# Create a sample_data dataframe
sdf <- data.frame(SAMPLE = sample_names(physeq), new_label = gsub("_R[1-3]", "", sample_names(physeq)))
rownames(sdf) <- sdf$SAMPLE

# Attach it to the phyloseq object
physeq_nm <- merge_phyloseq(physeq, sample_data(sdf))

# Now plot, using the column name (not the vector) for label
taxa_order_plot_nm <- physeq_nm %>% microViz::comp_barplot(tax_level = "Order",order_with_all_taxa = TRUE,merge_other = FALSE,
                                                           bar_outline_colour = TRUE, sample_order = sample_order_vec, n_taxa = 20,
                                                           tax_transform_for_plot = "identity",label = "new_label",   # <- name of the new sample_data column
                                                           bar_width = 0.95, palette = microViz::distinct_palette(pal = "kelly", add = "lightgrey")
) + coord_flip() + guides(fill = guide_legend(ncol = 1))

#####Sulfur metabolism####
sulfur_met_relabundanc_modules <- dna_rna_relabundance_modules %>% filter(CLASS_specificPathway.KEGG == "Sulfur metabolism" | CLASS_specificPathway.OMd == "Sulfur metabolism")
sulfur_met_relabundanc_modules$NAME[which(is.na(sulfur_met_relabundanc_modules$NAME))] <- sulfur_met_relabundanc_modules$product[which(is.na(sulfur_met_relabundanc_modules$NAME))]

dna_rna_relabundance_energymet_taxa <- sulfur_met_relabundanc_modules %>% 
  group_by(classification) %>% 
  summarise(across(all_of(c(sample_names,"count")),sum)) %>% 
  separate(classification,into = c("Kingdom","Phylum","Class","Order","Family","Genus","Species"), sep = ";",remove = F,convert = T)

otu <- as.matrix(dna_rna_relabundance_energymet_taxa[,sample_names])
colnames(otu) <- gsub("metatranscriptome_","",colnames(otu))
colnames(otu) <- gsub("metagenome","DNA",colnames(otu))

rownames(otu) <- dna_rna_relabundance_energymet_taxa$classification
taxa <- as.matrix(dna_rna_relabundance_energymet_taxa[,c("Kingdom","Phylum","Class","Order","Family","Genus","Species")])
rownames(taxa) <- dna_rna_relabundance_energymet_taxa$classification

OTU = otu_table(otu, taxa_are_rows = TRUE)
TAX = tax_table(taxa)
physeq = phyloseq(OTU, TAX)
physeq <- microViz::tax_fix(physeq)
sample_order_vec <- c("DNA_lOct22_R1","DNA_eOct22_R1","DNA_Mar22_R1","DNA_Feb22_R1",
                      "lOct22_R1","lOct22_R2","lOct22_R3",
                      "lOct22_R1","lOct22_R2","lOct22_R3",
                      "Mar22_R1", "Mar22_R2","Mar22_R3",
                      "Feb22_R1","Feb22_R2","Feb22_R3")

# Create a sample_data dataframe
sdf <- data.frame(SAMPLE = sample_names(physeq), new_label = gsub("_R[1-3]", "", sample_names(physeq)))
rownames(sdf) <- sdf$SAMPLE

# Attach it to the phyloseq object
physeq_sm <- merge_phyloseq(physeq, sample_data(sdf))

# Now plot, using the column name (not the vector) for label
taxa_order_plot_sm <- physeq_sm %>% microViz::comp_barplot(tax_level = "Order",order_with_all_taxa = TRUE,merge_other = FALSE,
                                                           bar_outline_colour = TRUE, sample_order = sample_order_vec, n_taxa = 20,
                                                           tax_transform_for_plot = "identity",label = "new_label",   # <- name of the new sample_data column
                                                           bar_width = 0.95, palette = microViz::distinct_palette(pal = "kelly", add = "lightgrey")
) + coord_flip() + guides(fill = guide_legend(ncol = 1))

####Iron cycling####
iron_relabundanc_modules <- dna_rna_relabundance_modules %>% filter(CLASS_specificPathway.KEGG == "Iron oxidation [Suhadolnik et al. (2021)]" | CLASS_specificPathway.OMd == "Iron oxidation [Suhadolnik et al. (2021)]")
iron_relabundanc_modules$NAME[which(is.na(iron_relabundanc_modules$NAME))] <- iron_relabundanc_modules$product[which(is.na(iron_relabundanc_modules$NAME))]
dna_rna_relabundance_energymet_taxa <- iron_relabundanc_modules %>% 
  group_by(classification) %>% 
  summarise(across(all_of(c(sample_names,"count")),sum)) %>% 
  separate(classification,into = c("Kingdom","Phylum","Class","Order","Family","Genus","Species"), sep = ";",remove = F,convert = T)

otu <- as.matrix(dna_rna_relabundance_energymet_taxa[,sample_names])
colnames(otu) <- gsub("metatranscriptome_","",colnames(otu))
colnames(otu) <- gsub("metagenome","DNA",colnames(otu))

rownames(otu) <- dna_rna_relabundance_energymet_taxa$classification
taxa <- as.matrix(dna_rna_relabundance_energymet_taxa[,c("Kingdom","Phylum","Class","Order","Family","Genus","Species")])
rownames(taxa) <- dna_rna_relabundance_energymet_taxa$classification

OTU = otu_table(otu, taxa_are_rows = TRUE)
TAX = tax_table(taxa)
physeq = phyloseq(OTU, TAX)
physeq <- microViz::tax_fix(physeq)
sample_order_vec <- c("DNA_lOct22_R1","DNA_eOct22_R1","DNA_Mar22_R1","DNA_Feb22_R1",
                      "lOct22_R1","lOct22_R2","lOct22_R3",
                      "lOct22_R1","lOct22_R2","lOct22_R3",
                      "Mar22_R1", "Mar22_R2","Mar22_R3",
                      "Feb22_R1","Feb22_R2","Feb22_R3")

# Create a sample_data dataframe
sdf <- data.frame(SAMPLE = sample_names(physeq), new_label = gsub("_R[1-3]", "", sample_names(physeq)))
rownames(sdf) <- sdf$SAMPLE

# Attach it to the phyloseq object
physeq_ic <- merge_phyloseq(physeq, sample_data(sdf))

# Now plot, using the column name (not the vector) for label
taxa_order_plot_ic <- physeq_ic %>% microViz::comp_barplot(tax_level = "Order",order_with_all_taxa = TRUE,merge_other = FALSE,
                                                           bar_outline_colour = TRUE, sample_order = sample_order_vec, n_taxa = 20,
                                                           tax_transform_for_plot = "identity",label = "new_label",   # <- name of the new sample_data column
                                                           bar_width = 0.95, palette = microViz::distinct_palette(pal = "kelly", add = "lightgrey")
) + coord_flip() + guides(fill = guide_legend(ncol = 1))

####Combining the taxa plot####
# combined_plot <- (taxa_order_plot_cazymes / taxa_order_plot_cf / taxa_order_plot_nm / taxa_order_plot_sm / taxa_order_plot_ic) + 
#   patchwork::plot_layout(guides = "collect") &
#   theme(legend.position = "right")
###############################################################################################################################################################################################################
#### GENE PLOT ####
#### CAZymes gene plot####

dna_rna_rclr_cazyme_df <- dna_rna_rclr_cazyme %>% group_by(CAZyme,V5)

gene_rclr_plot_cazyme <- dna_rna_rclr_cazyme_df %>% pivot_longer(cols = sample_names,names_to = "samples",values_to = "rclr") %>% 
  separate(samples,into = c("type","month","replicate"),sep = "_",remove = F,convert = T) %>%
  group_by(CAZyme,V5, type, month) %>%  # group by what you want to average across
  summarise(mean_rclr = mean(rclr, na.rm = TRUE), .groups = "drop") %>%
  ggplot(aes(x=paste0(CAZyme,"_",V5),y=mean_rclr)) + geom_col(fill = "brown") + facet_grid(type~fct_relevel(month,"Feb22","Mar22","eOct22","lOct22"),scales = "free") + theme_bw(base_size = 12,base_family = "Times New Roman") +
  theme(axis.text = element_text(colour = "black",size = 16),axis.text.x = element_text(angle = 45,hjust = 1,size = 7.5),
        strip.background = element_rect(fill = "transparent"), strip.text = element_text(family = "Times New Roman",colour = "black",size = 18),
        axis.title = element_text(colour = "black",size = 16),
        panel.grid = element_blank()) + ylab("Mean rCLR") + xlab("CAZymes")

#### Carbon fixation gene plot####
df_rclr_carbon <- carbon_met_rclr_modules %>% group_by(product,gene) %>% summarise(across(all_of(sample_names), mean),across("count",sum))

gene_rclr_plot_cf <- df_rclr_carbon %>% pivot_longer(cols = sample_names,names_to = "samples",values_to = "rclr") %>% 
  separate(samples,into = c("type","month","replicate"),sep = "_",remove = F,convert = T) %>%
  group_by(gene, type, month) %>%  # group by what you want to average across
  summarise(mean_rclr = mean(rclr, na.rm = TRUE), .groups = "drop") %>%
  ggplot(aes(x=gene,y=mean_rclr)) + geom_col(fill = "mediumpurple1") + facet_grid(type~fct_relevel(month,"Feb22","Mar22","eOct22","lOct22"),scales = "free") + theme_bw(base_size = 12,base_family = "Times New Roman") +
  theme(axis.text = element_text(colour = "black",size = 16),axis.text.x = element_text(angle = 45,hjust = 1),
        strip.background = element_rect(fill = "transparent"),strip.text = element_text(family = "Times New Roman",colour = "black",size = 18),
        axis.title = element_text(colour = "black",size = 16),
        panel.grid = element_blank()) + ylab("Mean rCLR") + xlab("CAZymes")

energy_mat_pca <- t(as.matrix(df_cf[,c(3:18)]))
rownames(energy_mat_pca)[1:4] <- paste0("DNA_",rownames(energy_mat_pca)[1:4])
colnames(energy_mat_pca) <- df_cf$NAME

#MT
res.pca.mt <- prcomp(energy_mat_pca[-c(1:4),which(apply(energy_mat_pca[-c(1:4),], 2, var) != 0)], scale = TRUE)
screen_plot_mt <- factoextra::fviz_eig(res.pca.mt)

biplot_mt <- factoextra::fviz_pca_biplot(res.pca.mt, repel = TRUE, col.var = "mediumpurple1", # Variables color
                                         col.ind = "black",  # Individuals color
                                         title = paste0("Metatranscriptome ","Carbon (re)cycling"," - PCA biplot")
)


#### Nitrogen metabolism gene plot####
df_rclr_nitrogen_met <- nitrogen_met_rclr_modules %>% group_by(product,gene) %>% summarise(across(all_of(sample_names), mean),across("count",sum))

gene_rclr_plot_nm <- df_rclr_nitrogen_met %>% pivot_longer(cols = sample_names,names_to = "samples",values_to = "rclr") %>% 
  separate(samples,into = c("type","month","replicate"),sep = "_",remove = F,convert = T) %>%
  group_by(gene, type, month) %>%  # group by what you want to average across
  summarise(mean_rclr = mean(rclr, na.rm = TRUE), .groups = "drop") %>%
  ggplot(aes(x=gene,y=mean_rclr)) + geom_col(fill = "navy") + facet_grid(type~fct_relevel(month,"Feb22","Mar22","eOct22","lOct22"),scales = "free") + theme_bw(base_size = 12,base_family = "Times New Roman") +
  theme(axis.text = element_text(colour = "black",size = 16),axis.text.x = element_text(angle = 45,hjust = 1),
        strip.background = element_rect(fill = "transparent"),strip.text = element_text(family = "Times New Roman",colour = "black",size = 18),
        axis.title = element_text(colour = "black",size = 16),
        panel.grid = element_blank()) + ylab("Mean rCLR") + xlab("Genes involved in Nitrogen Metabolism")

#### Sulfur metabolism gene plot####
df_rclr_sulfur_met <- sulfur_met_rclr_modules %>% group_by(product,gene) %>% summarise(across(all_of(sample_names), mean),across("count",sum))

gene_rclr_plot_sm <- df_rclr_sulfur_met %>% pivot_longer(cols = sample_names,names_to = "samples",values_to = "rclr") %>% 
  separate(samples,into = c("type","month","replicate"),sep = "_",remove = F,convert = T) %>%
  group_by(gene, type, month) %>%  # group by what you want to average across
  summarise(mean_rclr = mean(rclr, na.rm = TRUE), .groups = "drop") %>%
  ggplot(aes(x=gene,y=mean_rclr)) + geom_col(fill = "goldenrod") + facet_grid(type~fct_relevel(month,"Feb22","Mar22","eOct22","lOct22"),scales = "free") + 
  theme_bw(base_size = 12,base_family = "Times New Roman") +
  theme(axis.text = element_text(colour = "black",size = 16),axis.text.x = element_text(angle = 45,hjust = 1),
        strip.background = element_rect(fill = "transparent"), strip.text = element_text(family = "Times New Roman",colour = "black",size = 18),
        axis.title = element_text(colour = "black",size = 16),
        panel.grid = element_blank()) + ylab("Mean rCLR") + xlab("Genes involved in Sulfur Metabolism")

#### Iron cycling ####
df_rclr_iron <- iron_rclr_modules %>% group_by(product,gene) %>% summarise(across(all_of(sample_names), mean),across("count",sum))

gene_rclr_plot_ic <- df_rclr_iron %>% pivot_longer(cols = sample_names,names_to = "samples",values_to = "rclr") %>% 
  separate(samples,into = c("type","month","replicate"),sep = "_",remove = F,convert = T) %>%
  group_by(gene, type, month) %>%  # group by what you want to average across
  summarise(mean_rclr = mean(rclr, na.rm = TRUE), .groups = "drop") %>%
  ggplot(aes(x=gene,y=mean_rclr)) + geom_col(fill = "grey") + facet_grid(type~fct_relevel(month,"Feb22","Mar22","eOct22","lOct22"),scales = "free") + theme_bw(base_size = 12,base_family = "Times New Roman") +
  theme(axis.text = element_text(colour = "black",size = 16),axis.text.x = element_text(angle = 45,hjust = 1),
        strip.background = element_rect(fill = "transparent"),strip.text = element_text(family = "Times New Roman",colour = "black",size = 18),
        axis.title = element_text(colour = "black",size = 16),
        panel.grid = element_blank()) + ylab("Mean rCLR") + xlab("Genes involved in Iron cycling")

##############################################################################################################################################################################################################
cairo_pdf(filename = "/home/shuba/Documents/GEOMAR_Keil_oceanMicrobome_Wyler/salmonQuant_genes/individual_metabolism_plots_ABCD/figure_5_13Oct25.pdf",
          width = 30,height = 30,onefile = T,family = "Times New Roman",bg = "transparent")
print(ggpubr::ggarrange(grid.grabExpr(draw(cazyme_hm)),taxa_order_plot_cazymes,gene_rclr_plot_cazyme,
                        grid.grabExpr(draw(df_hm_cf)),taxa_order_plot_cf,biplot_mt,
                        grid.grabExpr(draw(df_hm_nm)),taxa_order_plot_nm,gene_rclr_plot_nm,
                        grid.grabExpr(draw(df_hm_sm)),taxa_order_plot_sm,gene_rclr_plot_sm,
                        grid.grabExpr(draw(df_hm_ic)),taxa_order_plot_ic,gene_rclr_plot_ic,
                        ncol= 3,nrow = 5, labels = "AUTO"))
dev.off()

cairo_pdf(filename = "/home/shuba/Documents/GEOMAR_Keil_oceanMicrobome_Wyler/salmonQuant_genes/individual_metabolism_plots_ABCD/figure_5_geneAbundance_supplementary.pdf",
          width = 15,height = 30,onefile = T,family = "Times New Roman",bg = "transparent")
print(ggpubr::ggarrange(gene_rclr_plot_cazyme,
                        biplot_mt,
                        gene_rclr_plot_nm,
                        gene_rclr_plot_sm,
                        gene_rclr_plot_ic,
                        ncol= 1,nrow = 5, labels = "AUTO",font.label = list(font="Times New Roman", size=20,face="bold")))
dev.off()

# Create your arranged plot first (without opening the device yet)
combined_plot <- ggpubr::ggarrange(
  gene_rclr_plot_cazyme,
  biplot_mt,
  gene_rclr_plot_nm,
  gene_rclr_plot_sm,
  gene_rclr_plot_ic,
  ncol = 1,
  nrow = 5,
  labels = "AUTO",
  font.label = list(size = 20, face = "bold")  # keep it simple, remove font name to avoid Cairo font issues
)

# Now save as high-resolution PNG using Cairo
Cairo::CairoPNG(
  filename = "/home/shuba/Documents/GEOMAR_Keil_oceanMicrobome_Wyler/salmonQuant_genes/individual_metabolism_plots_ABCD/figure_5_geneAbundance_supplementary.png",
  width = 4800,    # pixels; 150 px was too small before
  height = 9000,   # increase size for stacked plots
  dpi = 300,
  bg = "white"
)

# Print the arranged plot into the PNG device
print(combined_plot)

# Always close the device
dev.off()

```
### Carbon metabolism [Supplementary Figure S12]

```
suppressMessages(library(data.table))
suppressMessages(library(tidyverse))
suppressMessages(library(ComplexHeatmap))
suppressMessages(library(circlize))
suppressMessages(library(factoextra))
suppressMessages(library(phyloseq))

##Data
dna_rna_relabundance_modules <- fread("Supplementary Table S8",stringsAsFactors = F,data.table = F)
#carbon_met_relabundanc_modules <- dna_rna_relabundance_modules %>% filter(`KEGG specific pathway` == "Carbon fixation" | `Manuel specific pathway` == "Carbon fixation")
dna_rna_relabundance_modules$NAME[which(is.na(dna_rna_relabundance_modules$NAME))] <- dna_rna_relabundance_modules$product[which(is.na(dna_rna_relabundance_modules$NAME))]
dna_rna_relabundance_modules$classification[is.na(dna_rna_relabundance_modules$classification)] <- "Unclassified"
sample_names <- c("metagenome_eOct22_R1","metagenome_Feb22_R1", "metagenome_lOct22_R1","metagenome_Mar22_R1","metatranscriptome_eOct22_R1","metatranscriptome_eOct22_R2", metatranscriptome_eOct22_R3","metatranscriptome_Feb22_R1","metatranscriptome_Feb22_R2","metatranscriptome_Feb22_R3","metatranscriptome_lOct22_R1","metatranscriptome_lOct22_R2",  "metatranscriptome_lOct22_R3","metatranscriptome_Mar22_R1","metatranscriptome_Mar22_R2","metatranscriptome_Mar22_R3")


##Taxonomy barplot

dna_rna_relabundance_allmodules_taxa <- dna_rna_relabundance_modules %>% filter(`KEGG specific pathway` %in% c("Carbon fixation","Central carbohydrate metabolism") | `Manuel specific pathway` %in% c("Carbon fixation","Central carbohydrate metabolism")) %>% 
  group_by(classification,NAME) %>% 
  summarise(across(all_of(c(sample_names,"count")),sum)) %>% 
  separate(classification,into = c("Kingdom","Phylum","Class","Order","Family","Genus","Species"), sep = ";",remove = F,convert = T)

otu <- as.matrix(dna_rna_relabundance_allmodules_taxa[,sample_names])
colnames(otu) <- gsub("metatranscriptome_","",colnames(otu))
colnames(otu) <- gsub("metagenome","DNA",colnames(otu))

OTU = otu_table(otu, taxa_are_rows = TRUE)
TAX = tax_table(taxa)
physeq = phyloseq(OTU, TAX)
physeq <- microViz::tax_fix(physeq)
sample_order_vec <- c("DNA_Feb22_R1","DNA_Mar22_R1","DNA_eOct22_R1","DNA_lOct22_R1","Feb22_R1","Feb22_R2","Feb22_R3","Mar22_R1","Mar22_R2","Mar22_R3","eOct22_R1","eOct22_R2","eOct22_R3","lOct22_R1","lOct22_R2","lOct22_R3")

# Get unique pathway names
unique_names <- unique(taxa[, "NAME"])

# Optional: store all plots in a list
cairo_pdf(filename = "Supp_Fig_S12.pdf", width = 8,height = 5,onefile = T,family = "Times New Roman",bg = "transparent")
for (nm in unique_names) {
  # message("Plotting: ", nm)
  
  # Subset physeq for current pathway
  physeq_sub <- subset_taxa(physeq, NAME == nm)
  
  # Skip if nothing left after filtering
  if (ntaxa(physeq_sub) == 0) next
  
  # Make barplot
  p <- physeq_sub %>%
    microViz::comp_barplot(
      tax_level = "Order",
      order_with_all_taxa = TRUE,
      merge_other = FALSE,
      bar_outline_colour = TRUE,
      sample_order = sample_order_vec,
      n_taxa = 20,
      tax_transform_for_plot = "identity",
      bar_width = 0.7,
      palette = microViz::distinct_palette(pal = "kelly", add = "lightgrey")
    ) +
    coord_flip() +
    ggtitle(nm) +
    guides(fill = guide_legend(ncol = 1))
  
  # Save to list or print
  #plot_list[[nm]] <- p
  print(p)
}

##Saving plot
dev.off()
```