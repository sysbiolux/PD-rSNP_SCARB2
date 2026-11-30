# Correction for mapping bias and whole-genome sequencing

## Whole-genome sequencing

Three cell-lines were deep sequenced (Novogene):

- TH-REP1.
- TH-REP2.
- TH-REP2 with the SNP-BAG edited.

Processing of the FASTQ files was done [this snakemake template](https://gitlab.com/uniluxembourg/fstm/dlsm/bioinfo/snakemake-wgs) v0.1.0. The genome was the human reference GRCh38 Ensembl release 102.

The BAM files produced by [`minibwa`](https://github.com/lh3/minibwa) were added readgroups and reference / dbSNP fetched (for recalibration):

``` bash
# read group are mandatory
samtools addreplacerg -@ 3 -r "@RG\tID:RG1\tSM:REP1_WT\tPL:Illumina\tLB:REP1_WT" -o REP1_WT.bam REP1_WT_sort.bam
samtools addreplacerg -@ 3 -r "@RG\tID:RG1\tSM:REP2_WT\tPL:Illumina\tLB:REP2_WT" -o REP2_WT.bam REP2_WT_sort.bam
samtools addreplacerg -@ 3 -r "@RG\tID:RG1\tSM:REP1_SNP_BAG3\tPL:Illumina\tLB:REP1_SNP_BAG3" -o REP1_SNP_BAG3.bam REP1_SNP_BAG3_sort.bam
# reference file
VERSION=102
curl -O ftp://ftp.ensembl.org/pub/release-$VERSION/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna_sm.primary_assembly.fa.gz
gunzip Homo_sapiens.GRCh38.dna_sm.primary_assembly.fa.gz

# DBSNP for recalibrations
curl -o GCF_000001405.40.vcf.gz https://ftp.ncbi.nih.gov/snp/latest_release/VCF/GCF_000001405.40.gz 
curl -o GCF_000001405.40.vcf.gz.tbi https://ftp.ncbi.nih.gov/snp/latest_release/VCF/GCF_000001405.40.gz.tbi
```

Then used as input for the [nf-core sarek workflow v3.9.0](https://nf-co.re/sarek/3.9.0/) with `nextflow` v26.04.6. In this pipeline, the starting step was from `MarkDuplicates` to two variant callers.

Command line:

``` bash
# nextflow version 26.04.6
nextflow run nf-core/sarek -r 3.9.0 -profile standard,docker -params-file params.json \
  --step markduplicates --tools strelka,haplotypecaller
```

with `params.json`:

``` json
{
  "input": "sarek_samplesheet.csv",
  "outdir": "sarek_results",
  "fasta": "/home/gino/Work/250603/Gerard_et_al_2026/SNPs/GRCh38_r102.fasta",
  "genome": null,
  "igenomes_ignore": true,
  "dbsnp": "/home/gino/Work/250603/Gerard_et_al_2026/SNPs/GCF_000001405.GRCh38.vcf.gz",
  "vep_cache_version": "102",
  "max_memory": "50.GB",
  "max_cpus": 12
}
```


### To correct for mappability bias

TH-REP1 was called using `HaplotypeCaller` from GATK.

### To assess off-target editing

TH-REP2 and TH-REP2-SNP-BAG3 were set as the normal and tumor sample respectively in `Strelka2`. The resulting somatic mutations that passed the Strelka2 internal filter were 6050 out of 792 411 differences to TH-REP2. The inserted mutation in the BAG3 promoter (chr10:119651405, C>T) was confirmed with a coverage of 46X.


#### Phasing the VCF from HaplotypeCaller

Using https://whatshap.readthedocs.io/en/latest/guide.html

``` bash
micromamba create -c conda-forge -c bioconda  -n whatshap whatshap
```

this install `WhatsHap` v2.8 running under `Python` 3.12.13.

``` bash
micromamba activate whatshap

samtools faidx GRCh38_r102.fasta

whatshap phase -o WT.gatk.variants.phased.vcf --reference=GRCh38_r102.fasta  --only-snvs \
  sarek_results/variant_calling/haplotypecaller/WT/WT.haplotypecaller.filtered.vcf.gz sarek_results/preprocessing/recalibrated/WT/WT.recal.cram

bcftools norm -m- -f GRCh38_r102.fasta WT.gatk.variants.phased.vcf -Oz -o WT.gatk.variants.phased.norm.vcf
# Lines   total/split/joined/realigned/mismatch_removed/dup_removed/skipped:	5443877/86830/0/41518/0/0/0
bgzip WT.gatk.variants.phased.norm.vcf
bcftools view --phased WT.gatk.variants.phased.norm.vcf.gz -Oz -o WT.gatk.variants.phased.only.norm.vcf.gz
bcftools index -t WT.gatk.variants.phased.only.norm.vcf.gz
```

## Correction for mapping bias in allelic imbalance


[**WASP**](https://github.com/bmvdgeijn/WASP) is a tool that will generate reads with alternated bases at heterozygous snps. Unfortunately, the version 1 cannot be installed easily and version 2 (developed in Rust) is in development and currently not working.

Here is what is needed to do to have a functional WASP1:

``` bash
micromamba env create -n wasp
micromamba activate wasp
cd install
git clone https://github.com/bmvdgeijn/WASP.git
micromamba install -c conda-forge -c bioconda pysam numpy scipy pytables
```

Problem: compilation snp2h5 fails, to fix in `WASP/snp2h5/vcf.h`, change:
`void vcf_info_free();` -> `void vcf_info_free(VCFInfo *vcf_info);`

Numpy syntax: in `WASP/mapping/snptable.py`, replace both occurrences of `dtype=np.int` with `dtype=int—at` lines 103 and 212.

In `WASP/mapping/find_intersecting_snps.py`, line 806, replace for `idx_idxs = np.nonzero(np.isin(snp_idx[i], snp_idx[(i+1) % 2]))[0]`

Then, protocol is from: https://github.com/bmvdgeijn/WASP/tree/master/mapping


### Step1

Prep the reference and SNPs from the phasing of TH-REP1 WGS.

``` bash
curl -O http://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/chromInfo.txt.gz

# must split VCF per chromosome
mkdir WT.gatk.variants.phased.only.norm.chr
for chr in chr{1..22} chrX chrY
    do echo $chr
    bcftools view -O z -o WT.gatk.variants.phased.only.norm.chr/${chr}.vcf.gz WT.gatk.variants.phased.only.norm.chr.vcf.gz ${chr}
done

WASP/snp2h5/snp2h5 --chrom chromInfo.txt.gz \
         --format vcf \
         --haplotype haplotypes.h5 \
         --snp_index snp_index.h5 \
         --snp_tab   snp_tab.h5 \
         --geno_prob geno_probs.h5 \
         WT.gatk.variants.phased.only.norm.chr/chr*vcf.gz
```

### Step2

Use the 4 BAM files from ATAC-Seq of smNPC, mDAND15, D30 and D50.

``` bash
FOLDER="SmNPC"

python WASP/mapping/find_intersecting_snps.py \
          --is_paired_end \
          --is_sorted \
          --output_dir ${FOLDER} \
          --snp_tab snp_tab.h5 \
          --snp_index snp_index.h5 \
          --haplotype haplotypes.h5 \
          --samples REP1_WT \
          ../ATAC_BAMs/${FOLDER}.bam
```

### Step 3

Remap FASTQ with alternate alleles using the same parameters as in [Gomez-Ramos et al. 2024](https://doi.org/10.1038/s44319-023-00024-2)

``` bash
bwa aln -t 8 GRCh38.p1.fasta ${FOLDER}/*.remap.fq1.gz > ${FOLDER}/remap.fq1.gz.sai
bwa aln -t 8 GRCh38.p1.fasta ${FOLDER}/*.remap.fq2.gz > ${FOLDER}/remap.fq2.gz.sai
bwa sampe GRCh38.p1.fasta ${FOLDER}/remap.fq1.gz.sai \
 ${FOLDER}/remap.fq2.gz.sai \
 ${FOLDER}/*.remap.fq1.gz \
 ${FOLDER}/*.remap.fq2.gz | samtools sort -@ 3 -o ${FOLDER}/swapped_alleles.bam -
 samtools index ${FOLDER}/swapped_alleles.bam
```

### Step 4

Filter reads


``` bash
python WASP/mapping/filter_remapped_reads.py \
  ${FOLDER}/*.to.remap.bam \
  ${FOLDER}/swapped_alleles.bam \
  ${FOLDER}/filter.bam
samtools sort -@ 3 -o ${FOLDER}/filter_sort.bam \
  ${FOLDER}/filter.bam
```


### Step 5

Merge remapped and kept reads not on heterozygous snps.

``` bash
samtools merge -@ 3 -o ${FOLDER}/merge.bam  \
 ${FOLDER}/filter_sort.bam \
 ${FOLDER}/*.keep.bam
samtools sort -o ${FOLDER}/merge_sort.bam \
  ${FOLDER}/merge.bam
samtools index ${FOLDER}/merge_sort.bam
```

### Step 6

WASP own remove duplicates tool


``` bash
python WASP/mapping/rmdup_pe.py \
  ${FOLDER}/merge_sort.bam \
  ${FOLDER}/merge_rmdup.bam

samtools sort -@ 3 -o ${FOLDER}/merge_rmdup_sort.bam ${FOLDER}/merge_rmdup.bam
samtools index  ${FOLDER}/merge_rmdup_sort.bam
```

Then, BAMs are corrected for mapping bias of reference alleles.

## Allelic imbalance

BAMs from `WASP` then fed `{AllelicImbalance}`, see `README.md`.

``` r
reads_254 <- impBamGAL(
  UserDir = "SNPs/",
  files = c(
    "D15_merge_rmdup_sort.bam",
    "D30_merge_rmdup_sort.bam",
    "D50_merge_rmdup_sort.bam",
    "smNPC_merge_rmdup_sort.bam"
  ),
  searchArea = searchArea_254,
  verbose = TRUE
)
```