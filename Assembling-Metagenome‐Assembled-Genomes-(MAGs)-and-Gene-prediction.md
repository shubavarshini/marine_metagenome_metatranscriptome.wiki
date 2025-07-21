Disclaimer: All the bash scripts were run on a SLURM scheduler under the HPC partition with 128cores/slots [4nodes].

## Assembling Metagenome-Assembled Genomes (MAGs) from the Four Metagenome Samples

Metagenome assembly was applied separately to each sample using metaSPAdes from SPAdes genome assembler v4.0.0 [PMID:28298430].

```
metaspades.py -1 $R1 -2 $R2 -t 10 -m 200 -o ${folder_path}/${unique_sample_names}_metaSpades --tmp-dir $tmp
```

A co-assembly was then produced by pooling all reads with MEGAHIT v1.2.9 [PMID:25609793].

```
megahit --kmin-1pass -m 2e+11 -1 ${path_qc_reads}/metagenome_Feb22_R1_qced.fq.gz,${path_qc_reads}/metagenome_Mar22_R1_qced.fq.gz,${path_qc_reads}/metagenome_eOct22_R1_qced.fq.gz,${path_qc_reads}/metagenome_lOct22_R1_qced.fq.gz -2 ${path_qc_reads}/metagenome_Feb22_R2_qced.fq.gz,${path_qc_reads}/metagenome_Mar22_R2_qced.fq.gz,${path_qc_reads}/metagenome_eOct22_R2_qced.fq.gz,${path_qc_reads}/metagenome_lOct22_R2_qced.fq.gz -o ${folder_path}/megahit --tmp-dir $tmp
```

Each single-sample assembly and co-assembly was subsequently subjected to metagenomic binning, utilizing tetranucleotide frequency and contig abundance with MetaBAT2 v2.17 [PMID:31388474]. BWA mapping reads back to their assemblies to calculate read coverage of metaspade/MEGAHIT contigs/scaffolds. Script jgi_summarize_bam_contig_depths from the MetaBAT2 (v.2:2.17) package was used to calculate coverage from the resulting BAM files.

```
bwa index -p ${index_path}/spades_bwaIndex ${folder_path}/${unique_sample_names}_metaSpades/scaffolds.fasta

bwa mem -t 10 -o ${folder_path}/${unique_sample_names}.sam ${index_path}/spades_bwaIndex $R1 $R2

samtools view -@ 10 -b -O BAM ${folder_path}/${unique_sample_names}.sam | samtools sort -@ 10 -o ${folder_path}/${unique_sample_names}_sorted.bam

rm ${folder_path}/${sample_alias}.sam


jgi_summarize_bam_contig_depths --outputDepth ${folder_path}/${unique_sample_names}_depth.txt ${folder_path}/${unique_sample_names}_sorted.bam


metabat2 -t 10 -i ${folder_path}/${unique_sample_names}_metaSpades/scaffolds.fasta -o ${folder_path}/${unique_sample_names}_bins -a ${folder_path}/${unique_sample_names}_depth.txt -m 1500 -x 2 --unbinned
```

Dereplicated using dRep v3.5 [PMID:28742071]. dRep runs CheckM [PMID: 38809778] and therefore provides a table from checkM's output.

```
dRep dereplicate $path -p 20 -g file_paths_of__bins.txt
```

## Taxonomic classification and gene prediction

The taxonomic classification of all bins was conducted using GTDB-Tk v2.4.0 [PMID:31730192]

```
gtdbtk classify_wf --genome_dir $MAGs --out_dir $gtdbtk_output --pplacer_cpus 20 --cpus 20 --extension fa --mash_db < path to mash directory downloaded with GTDB-Tk database>

```

Further analysis of the contigs/scaffolds with the deep-learning tool tiara v1.0.3 [PMID: 34570171] to identify eukaryotic sequences within the metagenomic datasets.

```
tiara -i $all_the_bins -o ${out_folder}/all_bins_tiara.txt -t 20 -m 1500 --tf all
```

Based on tiara’s categorization of contigs/scaffolds, gene annotation was carried out using prokka v1.14.6 [PMID: 24642063].

```
#For Tiara's Archaea sequences
#prokka --kingdom Archaea --outdir ${out_path}/archaea --metagenome --cpus 20 $archaea --force --centre ARC --compliant

#For Tiara's  Bacteria sequences
#prokka --kingdom Bacteria --outdir ${out_path}/bacteria --metagenome --cpus 20 $bacteria --force --centre BAC --compliant

#For Tiara's  mitochondrion sequences
#prokka --kingdom Mitochondria --outdir ${out_path}/mitochondrion --metagenome --cpus 20 $mitochondrion --force --centre MIT --compliant

#For Tiara's  prokarya sequnces
#prokka --outdir ${out_path}/prokarya --metagenome --cpus 20 $prokarya --force --centre PRO --compliant

#For Tiara's  unknown sequences
prokka --outdir ${out_path}/unknown --metagenome --cpus 20 $unknown
```

The quality-controlled sequenced reads (post adapter-sequence removal) were mapped to all MAGs and genes, including eukaryotic and plastid contigs/scaffolds, using salmon v1.10.3 [PMID: 28263959, PMID: 32894187]

```
#Concatenating all the binned fasta [including the ones with lowDepth, tooShort and unbinned]
cat ${mags_path}/*.fa | gzip > ${mags_path}/all_the_spades_megahit_bins_fasta.fa.gz

#Salmon indexing
salmon index -t ${mags_path}/all_the_spades_megahit_bins_fasta.fa.gz -i ${mags_path}/all_the_spades_bins_fasta.fa.gz_salmonIndex -p 20

#Prokaryotic genes
#Creating the decoy for Eukaryotic and plastid contigs
#Greping the headers and removing extra header descriptions after the first space since salmon truncates the headers at the first space occurance.
grep ">" ${euk} | cut -d " " -f 1 > ${genes_prokka}/decoys_euk_plastid.txt
grep ">" ${plastid} | cut -d " " -f 1 >> ${genes_prokka}/decoys_euk_plastid.txt
#Replacing the fasta header > at the beginning
sed -i -e 's/>//g' ${genes_prokka}/decoys_euk_plastid.txt

#Concatenating all the fasta sequences
cat ${genes_prokka}/*/PROKKA_*.ffn ${euk} ${plastid} | gzip > ${genes_prokka}/all_the_prokaryotic_genes_decoys_euk_plastid.fa.gz

#Salmon indexing
salmon index -t ${genes_prokka}/all_the_prokaryotic_genes_decoys_euk_plastid.fa.gz -i ${genes_prokka}/all_the_prokaryotic_genes_decoys_euk_plastid_salmonIndex --decoys ${genes_prokka}/decoys_euk_plastid.txt -p 20

```