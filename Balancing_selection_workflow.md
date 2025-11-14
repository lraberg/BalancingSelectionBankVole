# Balancing selection workflow 


## Get callable sites from bank vole resequencing data

Here we will use previously mapped bank vole whole-genome Illumina resequencing from 31 indviduals mapped to the reference genome GCF_902806735.1 (Nandakumar et al 2025, https://doi.org/10.1093/molbev/msaf016).

To facilitate downstream analyses we first identify callable sites based on the median coverage of each sample in a filtered vcf file, which are obtained using `vcftools` 0.1.16.
```
samples="P4722_101 P4725_101 P4725_102 P4725_103 P4725_104 P4725_105 P4725_106 P4725_107 P4725_108 P4725_109 P4725_110 P4725_111 P4725_112 P4725_113 P4725_114 P4725_115 P4725_116 P4725_117 P4725_118 P4725_119 P4725_120 P4725_121 P4725_122 P4725_123 P4725_124 P4725_125 P4725_126 P4725_127 P4725_128 P4725_129 P4725_130"


#For autosomal SNPs
for sample in $samples
do
median=$(zcat freebayes.bv_chromium.filt1.decomposed.auto.vcf.gz | vcftools --vcf - --site-depth --stdout  --indv $sample | sed '1d' | cut -f3 | Rscript -e 'input <- read.delim(file("stdin"));cat(median(input[,1]),"\n")')
echo -e "$sample\t$median"
done >> median_coverage.vcftools.txt

#For X-linked SNPs 
for sample in $samples
do
median=$(zcat freebayes.bv_chromium.filt1.decomposed.x.vcf.gz | vcftools --vcf - --site-depth --stdout  --indv $sample | sed '1d' | cut -f3 | Rscript -e 'input <- read.delim(file("stdin"));cat(median(input[,1]),"\n")')
echo -e "$sample\t$median"
done > median_coverage.x.vcftools.txt
```

Use `samtools` 1.19 to get coverage for each sample at each position in the genome and extract callable intervals where the coverage of each sample should be within 1/3 and twice the median coverage. In the next step, intersect the individual intervals and remove annotated repeats using `bedops`and `bedtools` 2.31. 

```
mkdir bam_files_callable_sites

cat median_coverage.vcftools.txt | while read sample cov
do 
export cov
samtools depth --threads 5 -b autosomal_scaffolds.bed -Q1 mapped_data/$sample*.bam | perl -lane 'if($F[2]>($ENV{cov}/3) && $F[2]<(2*$ENV{cov})){$,="\t";print $F[0],$F[1]-1,$F[1]}' | bedtools merge -i - > bam_files_callable_sites/$sample.autosomal.bed
done 

cat median_coverage.x.vcftools.txt | while read sample cov
do
export cov 
samtools depth --threads 5 -b sex_linked_scaffolds.bed -Q1 mapped_data/$sample*.bam | perl -lane 'if($F[2]>($ENV{cov}/3) && $F[2]<(2*$ENV{cov})){$,="\t";print $F[0],$F[1]-1,$F[1]}' | bedtools merge -i - > bam_files_callable_sites/$sample.sex_linked.bed
done 

#Intersect files with bedops 2.4.39
bedops --intersect bam_files_callable_sites/*.autosomal.bed > bv_reseq_chromium_callable_intervals.autosomal.bed
bedops --intersect bam_files_callable_sites/*.sex_linked.bed > bv_reseq_chromium_callable_intervals.sex_linked.bed

#Remove annotated repeats 
bedtools subtract -a bv_reseq_chromium_callable_intervals.autosomal.bed -b repeatmasker/Bank_vole1_10x_genomic.mod.fasta.bed > bv_reseq_chromium_callable_intervals.autosomal.no_rep.bed
bedtools subtract -a bv_reseq_chromium_callable_intervals.sex_linked.bed -b repeatmasker/Bank_vole1_10x_genomic.mod.fasta.bed > bv_reseq_chromium_callable_intervals.sex_linked.no_rep.bed

#Combine the two files:
cat bv_reseq_chromium_callable_intervals.autosomal.no_rep.bed bv_reseq_chromium_callable_intervals.sex_linked.no_rep.bed | sort -k1,1 -k2,2n > bv_reseq_chromium_callable_intervals.all.no_rep.bed
```
Filter SNPs based on the callable intervals by using `bcftools` 1.19.

```
bcftools view freebayes.bv_chromium.filt1.decomposed.filt.snps.rep.all.vcf.gz --targets-file bv_reseq_chromium_callable_intervals.all.no_rep.bed | bgzip -c > freebayes.bv_chromium.filt1.decomposed.filt.snps.rep.all.2.vcf.gz
```



## Call substitions using grey-sided vole data

Map grey-side vole HiFi reads to the bank vole reference genome using `minimap2` 2.22 and create a sorted bam file using `samtools`. 
```
minimap2 -t17 -a -x map-hifi Bank_vole1_10x_genomic.mod.fasta gs_vole_hifi_reads.fastq.gz | samtools view -bh - | samtools sort - > gs_vole_hifi.bank_vole1_10x_genomic.mod.fasta.sorted.bam

samtools index gs_vole_hifi.bank_vole1_10x_genomic.mod.fasta.sorted.bam
```

Get coverage for the alignments using `samtools` and do it separately for autosomal and sex-linked scaffolds. 

```
samtools depth -aa gs_vole_hifi.bank_vole1_10x_genomic.mod.fasta.sorted.bam --min-MQ 1 --threads 19 -b autosomal_scaffolds.bed | gzip -c > gs_vole_hifi.bank_vole1_10x_genomic.mod.fasta.sorted.auto.cov.gz

samtools depth -aa gs_vole_hifi.bank_vole1_10x_genomic.mod.fasta.sorted.bam --min-MQ 1 --threads 19 -b sex_linked_scaffolds.bed | gzip -c > gs_vole_hifi.bank_vole1_10x_genomic.mod.fasta.sorted.sex_linked.cov.gz
```

Calculate the median of non-zero coverage positions

```
#Autosomal non-zero pos
zcat gs_vole_hifi.bank_vole1_10x_genomic.mod.fasta.sorted.auto.cov.gz | perl -lane 'if($F[2]>0){print $F[2]}' | R --vanilla --slave -e 'input_data <- read.table(file("stdin"));median(input_data[,1]);'
#28

#Sex-linked non-zero pos
zcat gs_vole_hifi.bank_vole1_10x_genomic.mod.fasta.sorted.sex_linked.cov.gz | perl -lane 'if($F[2]>0){print $F[2]}' | R --vanilla --slave -e 'input_data <- read.table(file("stdin"));median(input_data[,1]);'
#15
```

Get bed intervals that are within 1/3 and 1.5 of the median coverage 

```
#Autosomal scaffolds -> 28x; 28/3=9.333 =>9, 28*1.5=42
zcat gs_vole_hifi.bank_vole1_10x_genomic.mod.fasta.sorted.auto.cov.gz | perl -lane 'if($F[2]<42 && $F[2]>=9){$,="\t";print $F[0],$F[1]-1,$F[1]}' | bedtools merge -i - > gs_vole_hifi.bank_vole1_10x_genomic.mod.fasta.sorted.auto.callable.bed

#sex-linked scaffolds -> 15x; 15/3=5, 15*1.5=22.5 => 23
zcat gs_vole_hifi.bank_vole1_10x_genomic.mod.fasta.sorted.sex_linked.cov.gz | perl -lane 'if($F[2]<23 && $F[2]>=5){$,="\t";print $F[0],$F[1]-1,$F[1]}' | bedtools merge -i - > gs_vole_hifi.bank_vole1_10x_genomic.mod.fasta.sorted.sex_linked.callable.bed

```

Filter these intervals to only overlap with callable positions in the resquenced bank voles

```
bedtools intersect -a gs_vole_hifi.bank_vole1_10x_genomic.mod.fasta.sorted.auto.callable.bed -b bv_reseq_chromium_callable_intervals.autosomal.bed > gs_vole_hifi.bank_vole1_10x_genomic.mod.fasta.sorted.auto.callable.filt.bed

bedtools intersect -a gs_vole_hifi.bank_vole1_10x_genomic.mod.fasta.sorted.sex_linked.callable.bed -b bv_reseq_chromium_callable_intervals.sex_linked.bed > gs_vole_hifi.bank_vole1_10x_genomic.mod.fasta.sorted.sex_linked.callable.filt.bed


#Combine the files
cat gs_vole_hifi.bank_vole1_10x_genomic.mod.fasta.sorted.auto.callable.filt.bed gs_vole_hifi.bank_vole1_10x_genomic.mod.fasta.sorted.sex_linked.callable.filt.bed | sort -k1,1 -k2,2n > gs_vole_hifi.bank_vole1_10x_genomic.mod.fasta.sorted.all.callable.filt.bed
```

Call variants in the grey-sided vole alignments using `bcftools` and the callable intervals.
 
```
#First divide callable intervals into scaffold-specific files 

mkdir callable_interval_gs_hifi

cat gs_vole_hifi.bank_vole1_10x_genomic.mod.fasta.sorted.all.callable.filt.bed | cut -f1 | sort | uniq > gs_vole_hifi.bank_vole1_10x_genomic.mod.fasta.sorted.all.callable.filt.scaffolds.txt

cat gs_vole_hifi.bank_vole1_10x_genomic.mod.fasta.sorted.all.callable.filt.scaffolds.txt | while read scaffold
do
grep "$scaffold\b" gs_vole_hifi.bank_vole1_10x_genomic.mod.fasta.sorted.all.callable.filt.bed > callable_interval_gs_hifi/$scaffold.bed
done 

#Divide the scaffolds into batches 

cd /proj/snic2020-16-64/nobackup/max/bv_tmp

cat /proj/uppstore2017199/b2016119_nobackup/max/new_genome/Bank_vole1_10x_genomic.mod.fasta.fai  | sort -k2,2nr | sed -n '1,17p' | cut -f1 > scaffolds.variant_calling.batch1.txt
cat /proj/uppstore2017199/b2016119_nobackup/max/new_genome/Bank_vole1_10x_genomic.mod.fasta.fai  | sort -k2,2nr | sed -n '18,55p' | cut -f1 > scaffolds.variant_calling.batch2.txt
cat /proj/uppstore2017199/b2016119_nobackup/max/new_genome/Bank_vole1_10x_genomic.mod.fasta.fai  | sort -k2,2nr | sed -n '56,$p' | cut -f1 > scaffolds.variant_calling.batch3.txt


#Prepare a folder to contain output vcf files 
mkdir vcf_files_gs_vole_hifi

#Run separately for each batch - here exemplified by batch 1 
cat scaffolds.variant_calling.batch1.txt | while read scaffold
do
bcftools mpileup gs_vole_hifi.bank_vole1_10x_genomic.mod.fasta.sorted.bam --fasta-ref Bank_vole1_10x_genomic.mod.fasta --regions-file callable_interval_gs_hifi/$scaffold.bed --config pacbio-ccs --annotate INFO/AD --threads 18 | bcftools call -mv -Ov | bgzip -c > $scaffold.vcf.gz
tabix -p vcf $scaffold.vcf.gz
done

#Combine the files and remove empty files first

files=$(find vcf_files_gs_vole_hifi/ -size 28c | sort)
for file in $files; do rm $file; done
for file in $files; do rm $file.tbi; done
```

To obtain substitutions we will only keep variants with sufficiently high quality (Q>30), those that are homozygous for the alternate allele and that do not overlap the variants called in the bank vole resequencing data

First, we need to filter the bank vole resequencing variants once more to also take into account the callable positions in the grey-side vole

```
bcftools view freebayes.bv_chromium.filt1.decomposed.filt.snps.rep.all.2.vcf.gz --targets-file gs_vole_hifi.bank_vole1_10x_genomic.mod.fasta.sorted.all.callable.filt.bed | bgzip -c > freebayes.bv_chromium.filt1.decomposed.filt.snps.rep.all.3.vcf.gz


#Convert into a txt file 
zcat freebayes.bv_chromium.filt1.decomposed.filt.snps.rep.all.3.vcf.gz | grep -v "#" | perl -lane 'print $F[0],"\t",$F[1]' > freebayes.bv_chromium.filt1.decomposed.filt.snps.rep.all.3.pos.txt
```

Perform the filtering of the grey-sided vole variants 
```
vcf-concat vcf_files_gs_vole_hifi/*.vcf.gz | bcftools view - --types snps --min-ac 2 --max-alleles 2 --include 'QUAL>30' --targets-file ^freebayes.bv_chromium.filt1.decomposed.filt.snps.rep.all.3.pos.txt | bgzip -c > gs_vole.substitutions.vcf.gz
```

Convert into the betascan format 

```
zcat gs_vole.substitutions.vcf.gz | perl -lane 'next if $F[0]=~m/^#/;print "$F[0]\t$F[1]\t62\t62"' > gs_vole.substitutions.betascan_input.txt
```

## Polarize bank vole alleles using grey-sided vole data

Use `bcftools` to get genotypes of the grey-sided vole for SNP positions in the bank vole.

```
bcftools mpileup gs_vole_hifi.bank_vole1_10x_genomic.mod.fasta.sorted.bam --fasta-ref Bank_vole1_10x_genomic.mod.fasta --config pacbio-ccs --annotate INFO/AD --threads 18 -T freebayes.bv_chromium.filt1.decomposed.filt.snps.rep.all.3.pos.txt | bcftools call -m -Ov | bgzip -c > gs_vole_hifi.bank_vole1_10x_genomic.mod.fasta.sorted.reseq_pos_genotypes.vcf.gz
tabix -p vcf  gs_vole_hifi.bank_vole1_10x_genomic.mod.fasta.sorted.reseq_pos_genotypes.vcf.gz
```

Filter the raw data to contain only homozygous SNPs (all except AC=1), which can be used to polarize the bank vole alleles

```
vcftools --gzvcf gs_vole_hifi.bank_vole1_10x_genomic.mod.fasta.sorted.reseq_pos_genotypes.vcf.gz --max-missing 1  --remove-indels --recode --recode-INFO-all --stdout | vcffilter -f "! ( AC = 1 )" | bgzip -c > gs_vole_hifi.bank_vole1_10x_genomic.mod.fasta.sorted.reseq_pos_genotypes.filt.vcf.gz          
```

Get a list of which allele is derived or ancestral for each position 
```

#Get a list of which allele is derived or ancestral for each position 
zcat gs_vole_hifi.bank_vole1_10x_genomic.mod.fasta.sorted.reseq_pos_genotypes.filt.vcf.gz | perl -lane 'next if $F[0]=~/^#/;if($F[4] eq "."){$allele="REF"}else{$allele=$F[4]};print $F[0],"\t",$F[1],"\t",$allele' > gs_vole_hifi.bank_vole1_10x_genomic.mod.fasta.sorted.reseq_pos_genotypes.filt.ancestral_derived.info.txt
```

Polarize the alleles - ref will be ancestral and alternate will be derived

```
~/polarize_alleles_vcf.2.pl --ref_species_vcf freebayes.bv_chromium.filt1.decomposed.filt.snps.rep.all.3.vcf.gz --outgroup_info gs_vole_hifi.bank_vole1_10x_genomic.mod.fasta.sorted.reseq_pos_genotypes.filt.ancestral_derived.info.txt | bgzip -c > freebayes.bv_chromium.filt1.decomposed.filt.snps.rep.all.3.pol.vcf.gz
```

Convert the polarized SNP data into the input format required for betascan by using `vcftools` and combine them with the substitutions.

```
vcftools --gzvcf freebayes.bv_chromium.filt1.decomposed.filt.snps.rep.all.3.pol.vcf.gz --counts --stdout | sed '1d' | perl -lane '$F[5]=~/:([0-9]+)/;print $F[0],"\t",$F[1],"\t",$1,"\t",$F[3]' > freebayes.bv_chromium.filt1.decomposed.filt.snps.rep.all.3.pol.beta_input.txt

cat gs_vole.substitutions.betascan_input.txt freebayes.bv_chromium.filt1.decomposed.filt.snps.rep.all.3.pol.beta_input.txt | sort -k1,1 -k2,2n  > freebayes.bv_chromium.filt1.decomposed.filt.snps.rep.all.3.pol.beta_input.with_subs.txt
```

## Estimate divergence time 


Use `ballet` 1.0 to estimate the divergence time between the bank vole and the grey-side vole using the polarized variants and the substitutions. The columns in the betascan input files have to be rearranged slightly.

```
echo -e "position\tx\tn" > freebayes.bv_chromium.filt1.decomposed.filt.snps.rep.all.3.pol.with_subs.ballet.txt

cat freebayes.bv_chromium.filt1.decomposed.filt.snps.rep.all.3.pol.beta_input.with_subs.txt | perl -lane 'print $F[1],"\t",$F[3]-$F[2],"\t",$F[3]' >> freebayes.bv_chromium.filt1.decomposed.filt.snps.rep.all.3.pol.with_subs.ballet.txt


#The total number of sites can be calculated from the callable sites 
cat gs_vole_hifi.bank_vole1_10x_genomic.mod.fasta.sorted.all.callable.filt.bed | awk '{print $3-$2}' | paste -s -d + | bc
#1937204323

~/ballet_v1.0/BALLET -inter_coal_time freebayes.bv_chromium.filt1.decomposed.filt.snps.rep.all.3.pol.with_subs.ballet.txt 1937204323 0.0017 ballet.bv_gsv.divergence

cat ballet.bv_gsv.divergence
#23.172995
```


## Betascan

Prepare the input data by dividing the input data into scaffold-specific files

```
mkdir betascan_input 

scaffolds=$(cat freebayes.bv_chromium.filt1.decomposed.filt.snps.rep.all.3.pol.beta_input.with_subs.txt | cut -f1 | sort | uniq)

for scaffold in $scaffolds
do
grep "$scaffold\b" freebayes.bv_chromium.filt1.decomposed.filt.snps.rep.all.3.pol.beta_input.with_subs.txt | cut -f2-4  > betascan_input/$scaffold.txt
done 
```

Run betascan 

```
mkdir betascan_output_2kb_std

scaffolds=$(ls betascan_input | sed 's/.txt//') 

for scaffold in $scaffolds
do
python ~/betascan_20230116/BetaScan/BetaScan.py -std -B2 -w 2000 -DivTime 23.2 -theta 0.0017 -m 0.15 -i betascan_input/$scaffold.txt > betascan_output_2kb_std/$scaffold.betascan.txt
done 

#Combine the files into a single file and ignoring empty files
prefixes=$(find betascan_output_2kb_std/ -size +16c | cut -f2 -d / | cut -f1-2 -d .) 

for prefix in $prefixes
do
export prefix 
cat betascan_output_2kb_std/$prefix.betascan.txt | sed '1d' | perl -lane 'print "$ENV{prefix}\t$F[0]\t$F[1]\t$F[2]"'
done > betascan2.std.m015.w2000.bv_chromium.txt

```

Calculate quantiles for autosomal and sex-linked scaffolds separately

```
#Convert into a bed file 
cat betascan2.std.m015.w2000.bv_chromium.txt | perl -lane 'print $F[0],"\t",$F[1]-1,"\t",$F[1],"\t",$F[2],"\t",$F[3]' > betascan2.std.m015.w2000.bv_chromium.bed

#Use bedtools v2.31.0 to intersect the file with bed files containing previously identified autosomal and sex-linked scaffolds

bedtools intersect -a betascan2.std.m015.w2000.bv_chromium.bed -b autosomal_scaffolds.bed > betascan2.std.m015.w2000.bv_chromium.autosomal.bed
bedtools intersect -a betascan2.std.m015.w2000.bv_chromium.bed -b sex_linked_scaffolds.bed > betascan2.std.m015.w2000.bv_chromium.sex_linked.bed


#In R
input=read.delim("betascan2.std.m015.w2000.bv_chromium.autosomal.bed",header=F)  
quantile_function=ecdf(input[,5])  
quantiles=sapply(input[,5],FUN=quantile_function)
input=cbind(input,quantiles)

write.table(input,file="betascan2.std.m015.w2000.bv_chromium.autosomal.quantiles.bed",row.names=F,col.names=F,quote=F,sep="\t")

input=read.delim("betascan2.std.m015.w2000.bv_chromium.sex_linked.bed",header=F)  
quantile_function=ecdf(input[,5])  
quantiles=sapply(input[,5],FUN=quantile_function)
input=cbind(input,quantiles)

write.table(input,file="betascan2.std.m015.w2000.bv_chromium.sex_linked.quantiles.bed",row.names=F,col.names=F,quote=F,sep="\t")

#Combine the files
cat betascan2.std.m015.w2000.bv_chromium.autosomal.quantiles.bed betascan2.std.m015.w2000.bv_chromium.sex_linked.quantiles.bed | sort -k1,1 -k2,2n > betascan2.std.m015.w2000.bv_chromium.quantiles.bed
```