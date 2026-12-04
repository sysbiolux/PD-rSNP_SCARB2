# Creating contact matrices with HicExplorer (h5 format)

Using <https://hicexplorer.readthedocs.io/en/latest/>

Work on HPC after installing hicexplorer in a micromamba environment

## Prepare restriction sites file

``` bash
micromamba activate hicexp # v3.7.6
seqtk  seq -l 120 juicer/references/GRCh38.genome.fa.gz > GRCh38.genome.fa
hicFindRestSite -f GRCh38.genome.fa -p GATC -o hg38_MboI.bed
```

## Align reads and build contact matrices

``` bash
# for each replicate
module load env/deprecated
module load bio/SAMtools
module load bio/BWA

micromamba activate hicexp

for FOLDER in LowC_mDAN.D30_0? LowC_smNPC_0?
  do echo $FOLDER
  bwa mem -A 1 -B 4 -E 50 -L 0 -t 12 /work/projects/lowc_mdan/GRCh38.genome.fa ${FOLDER}/*R1*fastq.gz | \
    samtools view -Shb - > ${FOLDER}/R1.bam
  bwa mem -A 1 -B 4 -E 50 -L 0 -t 12 /work/projects/lowc_mdan/GRCh38.genome.fa ${FOLDER}/*R2*fastq.gz | \
    samtools view -Shb - > ${FOLDER}/R2.bam

  # build matrix with HicExplorer, MQ 15 is the default
  hicBuildMatrix --samFiles ${FOLDER}/R1.bam ${FOLDER}/R2.bam --outBam ${FOLDER}/hicexp.bam \
  --outFileName ${FOLDER}/hic_10kb.h5 --QCfolder ${FOLDER}/HiC_file_10kb_QC --binSize 10000 \
  --restrictionSequence GATC --danglingSequence GATC \
  --restrictionCutFile /work/projects/lowc_mdan/hg38_MboI.bed --threads 8 --inputBufferSize 400000 \
  --genomeAssembly hg38 --minMappingQuality 15
done
```

Send over the `.h5` files to Jafar Sharif for downstream analysis.

## RNA-seq signal

500kb bins needed for correlation with Hi-C data

- Convert to `saf` format

``` bash
module load bio/R-bundle-Bioconductor/3.20-foss-2024a-R-4.4.2
awk 'BEGIN{OFS="\t"}{print $1"_"$2"_"$3, $1, $2, $3, "."}' 500kb_bins.bed > 500kb_bins.saf
```

Count reads in each bin with `Rsubread`

``` bash
library(Rsubread)

bam <- c("20190712_RNA_seq_Samples_NESC_D15_D30_D50_ASTRO/STAR/q30/smNPC_20190312_reads.Aligned.sortedByCoord.out.q30.bam",
         "20190712_RNA_seq_Samples_NESC_D15_D30_D50_ASTRO/STAR/q30/D30_possort_20190228_reads.Aligned.sortedByCoord.out.q30.bam",
         "20190712_RNA_seq_Samples_NESC_D15_D30_D50_ASTRO/STAR/q30/smNPC_20190319_reads.Aligned.sortedByCoord.out.q30.bam",
         "20190712_RNA_seq_Samples_NESC_D15_D30_D50_ASTRO/STAR/q30/D30_possort_20190328_reads.Aligned.sortedByCoord.out.q30.bam",
         "20190712_RNA_seq_Samples_NESC_D15_D30_D50_ASTRO/STAR/q30/smNPC_20190322_reads.Aligned.sortedByCoord.out.q30.bam",
         "20190712_RNA_seq_Samples_NESC_D15_D30_D50_ASTRO/STAR/q30/D30_possort_20190321_reads.Aligned.sortedByCoord.out.q30.bam")


message("BAMS: ", head(bam), length(bam))

ref <- "500kb_bins.saf"

fc <- featureCounts(
  as.character(bam), isPairedEnd = FALSE,
  annot.ext = ref,
  isGTFAnnotationFile = FALSE,
  minMQS = 15,
  strandSpecific = 2,
  nthreads = 8,
  useMetaFeatures = FALSE, allowMultiOverlap = FALSE)

colnames(fc$counts) <- sub("_reads.Aligned.sortedByCoord.out.q30.bam", "",  colnames(fc$counts))

head(fc$stat)

saveRDS(fc, "rna_seq_500k_bins_fc.rds")

```

## Compartment analysis and TAD calling by Jafar Sharif

### Sum matrices

``` bash
# hicexplorer, version 3.7.2, bioconda python3.8
hicSumMatrices -m LowC_smNPC_01_10kb.h5 LowC_smNPC_03_10kb.h5 -o LowC_smNPC_01_03_merged_10kb.h5
hicSumMatrices -m LowC_mDAN.D30_01_10kb.h5 LowC_mDAN.D30_03_10kb.h5 -o LowC_mDAN.D30_01_03_merged_10kb.h5
```

### merge matrix bins

``` bash
# hicexplorer, version 3.7.2, bioconda python3.8
hicMergeMatrixBins -m LowC_smNPC_01_03_merged_10kb.h5 --numBins 5 -o LowC_smNPC_01_03_merged_50kb.h5
hicMergeMatrixBins -m LowC_smNPC_01_03_merged_10kb.h5 --numBins 100 -o LowC_smNPC_01_03_merged_1mb.h5
hicMergeMatrixBins -m LowC_smNPC_01_03_merged_10kb.h5 --numBins 200 -o LowC_smNPC_01_03_merged_2mb.h5

hicMergeMatrixBins -m LowC_mDAN.D30_01_03_merged_10kb.h5 --numBins 5 -o LowC_mDAN.D30_01_03_merged_50kb.h5
hicMergeMatrixBins -m LowC_mDAN.D30_01_03_merged_10kb.h5 --numBins 100 -o LowC_mDAN.D30_01_03_merged_1mb.h5
hicMergeMatrixBins -m LowC_mDAN.D30_01_03_merged_10kb.h5 --numBins 200 -o LowC_mDAN.D30_01_03_merged_2mb.h5
```

### correct matrices

``` bash
# matrix diagnostic plot
hicCorrectMatrix diagnostic_plot -m LowC_smNPC_01_03_merged_10kb.h5 --plotName diagnostic_plot_LowC_smNPC_01_03_merged_10kb.png --chromosomes chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX
hicCorrectMatrix diagnostic_plot -m LowC_mDAN.D30_01_03_merged_10kb.h5 --plotName diagnostic_plot_LowC_mDAN.D30_01_03_merged_10kb.png --chromosomes chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX

# correct matrix
hicCorrectMatrix correct -m LowC_smNPC_01_03_merged_10kb.h5 --filterThreshold -3.4114711111111116 4 --perchr -o corrected_LowC_smNPC_01_03_merged_10kb.h5 --chromosomes chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX
hicCorrectMatrix correct -m LowC_smNPC_01_03_merged_50kb.h5 --filterThreshold -3.4114711111111116 4 --perchr -o corrected_LowC_smNPC_01_03_merged_50kb.h5 --chromosomes chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX
hicCorrectMatrix correct -m LowC_smNPC_01_03_merged_1mb.h5 --filterThreshold -3.4114711111111116 4 --perchr -o corrected_LowC_smNPC_01_03_merged_1mb.h5 --chromosomes chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX
hicCorrectMatrix correct -m LowC_smNPC_01_03_merged_2mb.h5 --filterThreshold -3.4114711111111116 4 --perchr -o corrected_LowC_smNPC_01_03_merged_2mb.h5 --chromosomes chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX

hicCorrectMatrix correct -m LowC_mDAN.D30_01_03_merged_10kb.h5 --filterThreshold -6.057491785714285 4 --perchr -o corrected_LowC_mDAN.D30_01_03_merged_10kb.h5 --chromosomes chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX
hicCorrectMatrix correct -m LowC_mDAN.D30_01_03_merged_50kb.h5 --filterThreshold -6.057491785714285 4 --perchr -o corrected_LowC_mDAN.D30_01_03_merged_50kb.h5 --chromosomes chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX
hicCorrectMatrix correct -m LowC_mDAN.D30_01_03_merged_1mb.h5 --filterThreshold -6.057491785714285 4 --perchr -o corrected_LowC_mDAN.D30_01_03_merged_1mb.h5 --chromosomes chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX
hicCorrectMatrix correct -m LowC_mDAN.D30_01_03_merged_2mb.h5 --filterThreshold -6.057491785714285 4 --perchr -o corrected_LowC_mDAN.D30_01_03_merged_2mb.h5 --chromosomes chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX
```

### convert format

``` bash
# hicexplorer, version 3.7.2, bioconda python3.8
hicConvertFormat -m corrected_LowC_smNPC_01_03_merged_1mb.h5 --inputFormat h5 --outputFormat cool -o corrected_LowC_smNPC_01_03_merged_1mb.cool
hicConvertFormat -m corrected_LowC_smNPC_01_03_merged_2mb.h5 --inputFormat h5 --outputFormat cool -o corrected_LowC_smNPC_01_03_merged_2mb.cool

hicConvertFormat -m corrected_LowC_mDAN.D30_01_03_merged_1mb.h5 --inputFormat h5 --outputFormat cool -o corrected_LowC_mDAN.D30_01_03_merged_1mb.cool
hicConvertFormat -m corrected_LowC_mDAN.D30_01_03_merged_2mb.h5 --inputFormat h5 --outputFormat cool -o corrected_LowC_mDAN.D30_01_03_merged_2mb.cool
```

### find TADs

``` bash
# hicexplorer, version 3.7.2, bioconda python3.8
hicFindTADs -m corrected_LowC_smNPC_01_03_merged_10kb.h5 --minDepth 150000 --maxDepth 300000 --numberOfProcessors 16 --outPrefix corrected_LowC_smNPC_01_03_merged_10kb --minBoundaryDistance 200000 --correctForMultipleTesting fdr --threshold 0.05
hicFindTADs -m corrected_LowC_smNPC_01_03_merged_50kb.h5 --minDepth 750000 --maxDepth 1500000 --numberOfProcessors 16 --outPrefix corrected_LowC_smNPC_01_03_merged_50kb --minBoundaryDistance 200000 --correctForMultipleTesting fdr --threshold 0.05
hicFindTADs -m corrected_LowC_mDAN.D30_01_03_merged_10kb.h5 --minDepth 150000 --maxDepth 300000 --numberOfProcessors 16 --outPrefix LowC_mDAN.D30_01_03_merged_10kb --minBoundaryDistance 200000 --correctForMultipleTesting fdr --threshold 0.05
hicFindTADs -m corrected_LowC_mDAN.D30_01_03_merged_50kb.h5 --minDepth 750000 --maxDepth 1500000 --numberOfProcessors 16 --outPrefix LowC_mDAN.D30_01_03_merged_50kb --minBoundaryDistance 200000 --correctForMultipleTesting fdr --threshold 0.05
```

### fancplot

``` bash
fancplot -o plot/LowC_smNPC_01_03_merged_10kb_chr4_90,600,000-91,100,000.png chr4:90,600,000-91,100,000 -p triangular -e -vmin -2 -vmax 2 -c RdBu_r cool/corrected_LowC_smNPC_01_03_merged_10kb.cool
fancplot -o plot/LowC_mDAN_01_03_merged_10kb_chr4_90,600,000-91,100,000.png chr4:90,600,000-91,100,000 -p triangular -e -vmin -2 -vmax 2 -c RdBu_r cool/corrected_LowC_mDAN.D30_01_03_merged_10kb.cool
```

### Plotting TAD insulation

``` bash
computeMatrix reference-point -S corrected_LowC_smNPC_01_03_merged_50kb.bw -R corrected_LowC_smNPC_01_03_merged_50kb_domains.bed -m 100000 -a 50000 -b 50000
computeMatrix reference-point -S Corrected_LowC_mDAN.D30_01_03_merged_50kb.bw -R corrected_LowC_mDAN.D30_01_03_merged_50kb_domains.bed -m 100000 -a 50000 -b 50000
```

### boxplot generation

``` r
boxplot (TAD_length, col = c ("navyblue", "blue"), ylim = c (0, 5000000))
smNPC <- TAD_length [[1]]
mDAN <- TAD_length [[2]]
t.test (smNPC, mDAN)
```
