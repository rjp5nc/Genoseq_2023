cd /scratch/rjp5nc/vorticella
module load seqkit

awk -F'\t' '
  FILENAME==ARGV[1] { kd[$1]=$2; kp[$1]=$3; next }
  FNR==1 { next }
  { id=$1; len=$2; dep=$3; gc=$4
    if (len < 1000 || gc >= 38 || dep < 14 || dep > 250) next
    if (kd[id]=="Bacteria" || kd[id]=="Archaea" || kd[id]=="Viruses") next
    if (kd[id]=="Eukaryota" && kp[id]=="Chordata") next
    print id }' vort_bin/kraken_class.tsv coverage_v2/contig_length_depth_gc.tsv \
  > vort_bin/vort_bin2_ids.txt

seqkit grep -f vort_bin/vort_bin2_ids.txt megahit_out2/final.contigs.fa > vort_bin/vort_bin2.fa
seqkit stats -a vort_bin/vort_bin.fa vort_bin/vort_bin2.fa
echo "Telomere contigs in bin2: $(grep -c -F -w -f analysis_v2/telo_ids.txt vort_bin/vort_bin2_ids.txt) of $(wc -l < analysis_v2/telo_ids.txt)"