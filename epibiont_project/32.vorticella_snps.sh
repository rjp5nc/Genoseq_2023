#!/usr/bin/env bash
#
#SBATCH -J busco_vort
#SBATCH --ntasks-per-node=16
#SBATCH -N 1
#SBATCH -t 10:00:00
#SBATCH --mem 100G
#SBATCH -o /scratch/rjp5nc/err/busco_vort.%A_%a.out
#SBATCH -e /scratch/rjp5nc/err/busco_vort.%A_%a.err
#SBATCH -p standard
#SBATCH --account berglandlab_standard
#SBATCH --mail-type=END
#SBATCH --mail-user=rjp5nc@virginia.edu

cd /scratch/rjp5nc/vorticella
module load bcftools

ls persample/Rockpool4_*.bam > persample/bams.txt
awk '{print $1"\t1\t10000000"}' vort_bin/vort_bin2_ids.txt > vort_bin/vort_bin2_regions.tsv

bcftools mpileup -f megahit_out2/final.contigs.fa -R vort_bin/vort_bin2_regions.tsv \
  -b persample/bams.txt -a AD,DP -q 20 -Q 20 --threads 16 \
  | bcftools call -mv --ploidy 1 --threads 16 -Oz -o vort_bin/vort_persample_snps.vcf.gz
bcftools index vort_bin/vort_persample_snps.vcf.gz

# Number of SNPs and SNP density
n=$(bcftools view -H -i 'QUAL>=30' vort_bin/vort_persample_snps.vcf.gz | wc -l)
echo "SNPs: $n  (per 10 kb: $(awk -v n=$n 'BEGIN{printf "%.2f", n/1000}'))"



cd /scratch/rjp5nc/vorticella
module load bcftools

# 1. SNP count and density
bins=$(awk '{s+=$2} END{print s}' <(module load seqkit; seqkit fx2tab -n -l vort_bin/vort_bin2.fa | awk '{print $1"\t"$NF}'))
n=$(bcftools view -H -i 'QUAL>=30' vort_bin/vort_persample_snps.vcf.gz | wc -l)
echo "Bin size: $bins bp   SNPs (QUAL>=30): $n   per 10 kb: $(awk -v n=$n -v b=$bins 'BEGIN{printf "%.2f", 1e4*n/b}')"

# 2. Genotype matrix: high-quality SNPs called in most samples
bcftools view -i 'QUAL>=30 && F_MISSING<0.3' -m2 -M2 -v snps vort_bin/vort_persample_snps.vcf.gz \
  | bcftools query -H -f '%CHROM\t%POS[\t%GT]\n' > vort_bin/snp_genotypes.tsv
echo "SNPs used: $(($(wc -l < vort_bin/snp_genotypes.tsv) - 1))"

# 3. Pairwise differences between samples (fraction of shared sites with different alleles)
awk -F'\t' 'NR==1 { for (i=3;i<=NF;i++) { n=$i; sub(/^.*\//,"",n); sub(/\.bam.*$/,"",n); sub(/:GT$/,"",n); name[i]=n }; nc=NF; next }
  { for (i=3;i<=nc;i++) for (j=i+1;j<=nc;j++)
      if ($i!="." && $j!=".") { tot[i,j]++; if ($i!=$j) dif[i,j]++ } }
  END { for (i=3;i<=nc;i++) for (j=i+1;j<=nc;j++) if (tot[i,j]>0)
          printf "%s\t%s\t%.3f\t%d\n", name[i], name[j], dif[i,j]/tot[i,j], tot[i,j] }' \
  vort_bin/snp_genotypes.tsv > vort_bin/pairwise_diff.tsv

# Distribution of pairwise differences
awk -F'\t' '{b=int($3*10)/10; n[b]++} END {for (k in n) print k"\t"n[k]}' vort_bin/pairwise_diff.tsv | sort -n


cd /scratch/rjp5nc/vorticella
awk -F'\t' 'NR==1 || ($4<35 && $3>100 && ($5=="mitochondrion" || $9 ~ /Tetrahymena|Paramecium|Ichthyophthirius|Oxytricha|Stylonychia|Euplotes/))' \
  mito_v2/mito_candidates.tsv | sort -t$'\t' -k3,3gr | column -t -s$'\t'