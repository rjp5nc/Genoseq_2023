~/miniconda3/bin/conda create -y -n phyloflash -c bioconda -c conda-forge phyloflash
~/miniconda3/envs/phyloflash/bin/phyloFlash.pl -check_env


export PATH=/home/rjp5nc/miniconda3/envs/phyloflash/bin:$PATH
phyloFlash.pl -check_env


mkdir -p /scratch/rjp5nc/phyloflash_db && cd /scratch/rjp5nc/phyloflash_db

# List the exact filenames in the record
curl -s https://zenodo.org/api/records/10047346 | grep -o '"key": *"[^"]*"'