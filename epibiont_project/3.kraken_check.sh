


mkdir -p /scratch/rjp5nc/krakenDB/pluspf16
cd /scratch/rjp5nc/krakenDB/pluspf16
wget https://genome-idx.s3.amazonaws.com/kraken/k2_pluspf_16gb_20240112.tar.gz
tar -xzf k2_pluspf_16gb_20240112.tar.gz
rm k2_pluspf_16gb_20240112.tar.gz
ls   # should show hash.k2d, opts.k2d, taxo.k2d


