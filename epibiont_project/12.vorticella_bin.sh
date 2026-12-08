cd /scratch/rjp5nc/vorticella
module load seqkit
mkdir -p vort_bin

# Tiara class per contig
awk -F'\t' 'NR>1 {split($1,a," "); print a[1]"\t"$2}' mito_v2/tiara.txt > vort_bin/tiara_class.tsv

# Kraken domain/phylum per contig (if available)
if [ -s kraken_contigs_v2/contig_table.tsv ]; then
  awk -F'\t' 'NR>1 {print $1"\t"$6"\t"$7}' kraken_contigs_v2/contig_table.tsv > vort_bin/kraken_class.tsv
else
  : > vort_bin/kraken_class.tsv
  echo "No Kraken contig table - skipping that filter"
fi

awk -F'\t' '
  FILENAME==ARGV[1] { tia[$1]=$2; next }
  FILENAME==ARGV[2] { kd[$1]=$2; kp[$1]=$3; next }
  FNR==1 { next }
  {
    id=$1; len=$2; dep=$3; gc=$4
    if (len < 1000 || gc >= 38 || dep < 14 || dep > 250) next
    if (tia[id]=="bacteria" || tia[id]=="archaea" || tia[id]=="prokarya") next
    if (kd[id]=="Bacteria" || kd[id]=="Archaea" || kd[id]=="Viruses") next
    if (kd[id]=="Eukaryota" && kp[id]=="Chordata") next
    print id
  }' vort_bin/tiara_class.tsv vort_bin/kraken_class.tsv coverage_v2/contig_length_depth_gc.tsv \
  > vort_bin/vort_bin_ids.txt

seqkit grep -f vort_bin/vort_bin_ids.txt megahit_out2/final.contigs.fa > vort_bin/vort_bin.fa
seqkit stats -a vort_bin/vort_bin.fa

# Sanity checks: telomere contigs captured, and what was filtered out
echo "Telomere contigs in bin: $(grep -c -F -w -f analysis_v2/telo_ids.txt vort_bin/vort_bin_ids.txt) of $(wc -l < analysis_v2/telo_ids.txt)"




