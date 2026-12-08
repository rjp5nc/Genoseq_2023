BUSCO="apptainer exec -B /scratch $CONTAINERDIR/busco-6.1.0.sif busco"

$BUSCO --help | grep -i -E "metaeuk|miniprot|augustus|translation"
$BUSCO --list-datasets | grep -i -E "alveolata|eukaryota"

mkdir -p /scratch/rjp5nc/buscoDB
$BUSCO --download_path /scratch/rjp5nc/buscoDB --download alveolata_odb12
$BUSCO --download_path /scratch/rjp5nc/buscoDB --download eukaryota_odb12
ls /scratch/rjp5nc/buscoDB/lineages/