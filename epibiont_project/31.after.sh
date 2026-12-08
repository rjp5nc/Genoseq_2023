cd /scratch/rjp5nc/vorticella/persample
for f in *.idxstats; do
  s=${f%.idxstats}
  total=$(head -1 "$s".log | awk '{print $1*2}')
  vort=$(awk 'NR==FNR{k[$1]=1; next} ($1 in k){s+=$3} END{print s+0}' \
    ../vort_bin/vort_bin2_ids.txt "$f")
  echo -e "$s\t$total\t$vort"
done | awk 'BEGIN{OFS="\t"; print "sample","total_reads","vort_reads","vort_pct"}
  {print $1, $2, $3, sprintf("%.3f", 100*$3/$2)}' | sort -t$'\t' -k3,3nr > vort_load_by_sample.tsv
column -t vort_load_by_sample.tsv