Disclaimer: The count data obtained after Salmon quantification on contig or gene sequences were analyzed using custom R scripts. Therefore, selected R code used to generate the figures in the manuscript is shown.
## Quality assessment of metagenome-assembled genomes (MAGs) using CheckM [Supplementary Figure S16]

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

## PCoA of coding sequence (CDS) gene abundances was performed after rCLR transformation of relative counts for both metagenome and metatranscriptome samples. PCoA plots were generated using robust Aitchison distances to accommodate the rCLR-transformed data. [Figure 3]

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

Differential gene expression analysis and enriched pathway analysis was carried out using the bioconductor package limma v3.60.6 [PMID: 25605792] and its function FRY [PMID: 20610611] respectively. Prokka’s predicted enzyme numbers were used to assign KEGG modules to carry out gene-set enrichment analysis using limma’s FRY. FRY (Fry’s Rotation Gene Set Test) is a method for identifying differential expression across gene sets using linear models, often in gene expression studies. FRY tests whether groups of genes are collectively up- or down-regulated, without needing extensive rotations or simulations. FRY’s output includes p-values for directional and mixed (non-directional) expression changes across gene sets, with False Discovery Rate (FDR) adjustments for multiple testing. 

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

Extracting information for each KEGG module ID from KEGGREST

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
Figure 4 and Supplementary Figure S19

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

##Supplementary Table S7 and Figure 4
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