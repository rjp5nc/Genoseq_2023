#!/usr/bin/env bash
#
#SBATCH -J map_contigs_v2
#SBATCH --ntasks-per-node=40
#SBATCH -N 1
#SBATCH -t 24:00:00
#SBATCH --mem 60G
#SBATCH -o /scratch/rjp5nc/err/map_contigs_v2.%A_%a.out
#SBATCH -e /scratch/rjp5nc/err/map_contigs_v2.%A_%a.err
#SBATCH -p standard
#SBATCH --account berglandlab_standard
#SBATCH --mail-type=END
#SBATCH --mail-user=rjp5nc@virginia.edu

set -euo pipefail
module load bowtie2
module load samtools

threads=40
wd=/scratch/rjp5nc/vorticella
asm=$wd/megahit_out2/final.contigs.fa
idxdir=$wd/contigs_v2_idx
idx=$idxdir/contigs_v2
out=$wd/coverage_v2

mkdir -p "$idxdir" "$out"
cd "$wd"

# 1. Build index of the assembly (skipped if it exists)
if [ ! -e "${idx}.1.bt2" ] && [ ! -e "${idx}.1.bt2l" ]; then
  bowtie2-build --threads "$threads" "$asm" "$idx"
fi

# 2. Map, keep only aligned reads, coordinate-sort
bowtie2 -x "$idx" -1 nonDaphnia2_R1.fq.gz -2 nonDaphnia2_R2.fq.gz \
        -p "$threads" --no-unal 2> "$out"/mapping.log \
  | samtools sort -@ 8 -m 2G -T "$out"/sorttmp -o "$out"/contigs_v2.sorted.bam -

# 3. Index BAM
samtools index -@ 8 "$out"/contigs_v2.sorted.bam

# 4. Summaries
samtools flagstat -@ 8 "$out"/contigs_v2.sorted.bam > "$out"/flagstat.txt
samtools coverage "$out"/contigs_v2.sorted.bam > "$out"/per_contig_coverage.tsv

cat "$out"/mapping.log


cd /scratch/rjp5nc/vorticella
awk 'NR>1 {print $1"\t"$7}' coverage_v2/per_contig_coverage.tsv > coverage_v2/meandepth.tsv


cd /scratch/rjp5nc/vorticella
awk 'BEGIN{OFS="\t"; print "contig","length","avg_depth"}
     NR>1 {print $1, $3, $7}' coverage_v2/per_contig_coverage.tsv \
  > coverage_v2/contig_length_depth.tsv

head coverage_v2/contig_length_depth.tsv


cd /scratch/rjp5nc/vorticella

# IDs of telomere-ended low-GC contigs
seqkit fx2tab analysis_v2/lowGC_1kb.fa | awk '{s=$NF; h=substr(s,1,30); t=substr(s,length(s)-29)}
  h ~ /(CCCCAA){3}/ || t ~ /(TTGGGG){3}/ {print $1}' > analysis_v2/telo_ids.txt

# Depth summary: telomere contigs vs. all low-GC vs. mid-GC
summ () { awk 'NR==FNR{k[$1]=1; next} ($1 in k){print $3}' "$1" coverage_v2/contig_length_depth.tsv \
  | sort -g | awk -v n="$2" '{a[NR]=$1} END {printf "%-12s n=%-6d Q1=%.1f median=%.1f Q3=%.1f\n", n, NR, a[int(NR*0.25)+1], a[int(NR/2)+1], a[int(NR*0.75)+1]}'; }
summ analysis_v2/telo_ids.txt   "telomere"
summ analysis_v2/lowGC_ids.txt  "lowGC<35%"
summ analysis_v2/midGC_ids.txt  "midGC40-50"


module load seqkit
seqkit fx2tab -n -i -g megahit_out2/final.contigs.fa > coverage_v2/gc.tsv
awk 'BEGIN{OFS="\t"} NR==FNR {gc[$1]=$2; next}
     FNR==1 {print $0, "gc"; next}
     {print $0, gc[$1]}' coverage_v2/gc.tsv coverage_v2/contig_length_depth.tsv \
  > coverage_v2/contig_length_depth_gc.tsv

cd /scratch/rjp5nc/vorticella
awk 'NR>1 && $2>=1000 {
       g=int($4/5)*5
       d=($3<5)?"<5":($3<10)?"5-10":($3<20)?"10-20":($3<40)?"20-40":($3<80)?"40-80":($3<200)?"80-200":">200"
       n[g","d]+=$2/1000; G[g]=1; D[d]=1 }
     END {
       split("<5 5-10 10-20 20-40 40-80 80-200 >200", o, " ")
       printf "GC%%\\depth"; for (i=1;i<=7;i++) printf "\t%s", o[i]; print ""
       for (g=15; g<=80; g+=5) if (g in G) { printf "%d-%d", g, g+5
         for (i=1;i<=7;i++) printf "\t%.0f", n[g","o[i]]; print "" } }' \
  coverage_v2/contig_length_depth_gc.tsv


