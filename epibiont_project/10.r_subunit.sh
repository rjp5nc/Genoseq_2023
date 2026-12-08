module load miniforge
source activate mito
conda install -y -c bioconda -c conda-forge barrnap vsearch bedtools seqkit


cd /scratch/rjp5nc/silvaDB
f=SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz
for url in \
  https://www.arb-silva.de/fileadmin/silva_databases/release_138.2/Exports/$f \
  https://ftp.arb-silva.de/release_138.2/Exports/$f \
  https://www.arb-silva.de/fileadmin/silva_databases/release_138_2/Exports/$f
do
  echo "Trying $url"
  wget -q --show-progress "$url" -O "$f" && break
  rm -f "$f"
done
ls -lh "$f"


seqkit seq --rna2dna SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz -o silva_ssu_nr99_dna.fa.gz