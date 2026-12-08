ijob -A berglandlab_standard -c10 -p standard --mem=40G


 load miniforge
conda create -y -n mitofinder -c bioconda -c conda-forge mitofinder
source activate mitofinder
mitofinder --version
mitofinder -h | head -40



mkdir -p /scratch/rjp5nc/vorticella/mitofinder && cd /scratch/rjp5nc/vorticella/mitofinder

# Tetrahymena thermophila and Paramecium tetraurelia mitochondria
wget -O tet_par.gb \
  "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_003029,NC_001324&rettype=gbwithparts&retmode=text"

# Other complete oligohymenophorean ciliate mitogenomes (e.g. Uronema, Ichthyophthirius), found by search
ids=$(wget -qO- "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=nuccore&retmax=20&term=Oligohymenophorea[orgn]+AND+mitochondrion[filter]+AND+complete+genome[title]" \
  | grep -o "<Id>[0-9]*</Id>" | sed 's/<[^>]*>//g' | paste -sd,)
echo "Found IDs: $ids"
wget -O oligo_extra.gb \
  "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=${ids}&rettype=gbwithparts&retmode=text"

cat tet_par.gb oligo_extra.gb > ciliate_mito_refs.gb
grep "^DEFINITION" ciliate_mito_refs.gb



cd /scratch/rjp5nc/vorticella/mitofinder

awk 'BEGIN{RS="\n//\n"; ORS="\n//\n"}
     { if (match($0, /ACCESSION   [^ \n]+/)) acc=substr($0, RSTART+12, RLENGTH-12); else acc=NR
       if ($0 ~ /UNVERIFIED/) next
       if (!seen[acc]++) print }' ciliate_mito_refs.gb > ciliate_mito_refs_clean.gb

grep -c "^LOCUS" ciliate_mito_refs.gb ciliate_mito_refs_clean.gb
grep "^DEFINITION" ciliate_mito_refs_clean.gb


module load seqkit

cd /scratch/rjp5nc/vorticella/mitofinder
module load seqkit

seqkit seq -i ../megahit_out2/final.contigs.fa > megahit_all.fa
seqkit stats megahit_all.fa

# Lookup: contig -> depth (multi) and length
grep ">" ../megahit_out2/final.contigs.fa | sed 's/>//; s/ flag=[^ ]*//; s/ multi=/\t/; s/ len=/\t/' > megahit_depth.tsv
head -3 megahit_depth.tsv