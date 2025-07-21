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



```
####RNA limma####
x_rna <- DGEList(counts=assay(data_bc_rna,1),group = data_bc_rna$group,samples =data_bc_rna$samples,genes = rowData(data_bc_rna))
x_rna$samples$group <- c(4,3,3,1,1,1,3,4,4,2,2,2)
x_rna <- calcNormFactors(x_rna)
design <- model.matrix(~0+group, data = data.frame(cbind(samples=x_rna$samples$samples,group=x_rna$samples$group),row.names = x_rna$samples$samples,stringsAsFactors = F))
colnames(design) <- c("Feb22","Mar22","eOct22","lOct22")
all_contrasts <- makeContrasts(FM=Feb22-Mar22, eOF=eOct22-Feb22,lOF=lOct22-Feb22,
                               OO=lOct22-eOct22, eOM=eOct22-Mar22,lOM=lOct22-Mar22,
                               FMOO=(Mar22-Feb22)-(lOct22-eOct22),
                               levels=colnames(design))

# logCPM_afterNormFac_rna <- edgeR::cpm(x_rna, log=TRUE)
# row.names(logCPM_afterNormFac_rna) <- x_rna$genes$defined_taxa
# CPM_afterNormFac_rna <- edgeR::cpm(x_rna, log=F)
# row.names(CPM_afterNormFac_rna) <- x_rna$genes$defined_taxa

fit <- lmFit(assay(data_bc_rna,"rclr") , design)
fit <- contrasts.fit(fit, contrasts=all_contrasts)
fit <- eBayes(fit, trend=TRUE)

####Fry####
get_h_path_indices_forFry <- function(x, gene_names){
  path_list <- list()
  for (i in as.character(unique(x$module))){
    if(length(which(gene_names %in% x[x$module == i, 2])) < 100 && length(which(gene_names %in% x[x$module == i, 2])) > 1){
      path_list[[i]] = gene_names[gene_names %in% x[x$module == i, 2]]
    }
  }
  return(path_list)
}
h_path_ec <- read.table("/home/shuba/Documents/GEOMAR_Keil_oceanMicrobome_Wyler/kegg_module_enzyme.tsv", 
                        sep="\t", stringsAsFactors=F, header=T, quote="\"")
# h_path_ec <- h_path_ec[-which(grepl("path:ec",h_path_ec$pathway)),]
h_path_ec$module <- gsub("md:","",h_path_ec$module)
h_path_ec$enzyme <- gsub("ec:","",h_path_ec$enzyme)

path_indices_forFry <- get_h_path_indices_forFry(h_path_ec, unique(rowData(data_bc_rna)$EC_number))
plot_list_fry <- list()
for (i in 1:7) {
  fry_rna <- fry(assay(data_bc_rna,"rclr"), path_indices_forFry, design=design, contrast=all_contrasts[,i],geneid=rowData(data_bc_rna)$EC_number)
module_df <- read.table("/home/shuba/Documents/GEOMAR_Keil_oceanMicrobome_Wyler/kegg_module.tsv", header=T,sep="\t",stringsAsFactors = F)
  fry_rna_df <- left_join(rownames_to_column(fry_rna,var = "KEGG_ID"),module_df,by="KEGG_ID")
  write.table(fry_rna_df,file = paste0("fry_rna_table_",colnames(all_contrasts)[i],".tsv"),
              row.names = F,sep = "\t")
 

```