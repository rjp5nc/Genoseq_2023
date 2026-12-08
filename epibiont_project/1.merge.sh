#!/usr/bin/env bash
#
#SBATCH -J move # A single job name for the array
#SBATCH --ntasks-per-node=10 # one core
#SBATCH -N 1 # on one node
#SBATCH -t 0-48:00  ### 48 hours
#SBATCH --mem 60G
#SBATCH -o /scratch/rjp5nc/err/merge.%A_%a.out # Standard output
#SBATCH -e /scratch/rjp5nc/err/merge.%A_%a.err # Standard error
#SBATCH -p standard
#SBATCH --account berglandlab

#!/bin/bash
set -euo pipefail
shopt -s nullglob

cd /scratch/rjp5nc/rawdata/mysamples
out=/scratch/rjp5nc/vorticella
mkdir -p "$out"

r1=(); r2=()
for row in D E F; do
  for col in {1..12}; do
    files=(Rockpool4_${row}${col}/*_1.fq.gz)
    if [ ${#files[@]} -eq 0 ]; then
      echo "WARNING: no files for Rockpool4_${row}${col}" >&2
    fi
    for f in "${files[@]}"; do
      mate="${f%_1.fq.gz}_2.fq.gz"
      if [ ! -e "$mate" ]; then
        echo "ERROR: missing mate for $f" >&2; exit 1
      fi
      r1+=("$f"); r2+=("$mate")
    done
  done
done

echo "Merging ${#r1[@]} file pairs"
printf '%s\n' "${r1[@]}" > "$out/merged_R1_filelist.txt"

cat "${r1[@]}" > "$out/Rockpool4_D1-F12_R1.fq.gz"
cat "${r2[@]}" > "$out/Rockpool4_D1-F12_R2.fq.gz"
echo "Done"