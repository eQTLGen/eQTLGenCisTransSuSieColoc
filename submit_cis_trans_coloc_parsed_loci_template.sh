#!/bin/bash

#SBATCH --time=24:00:00
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=6G
#SBATCH --mail-type=BEGIN
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL
#SBATCH --job-name="cis-trans coloc"

# Here load needed system tools (Java 1.8 is required, one of singularity or anaconda - python 2.7 are needed,
# depending on the method for dependancy management)

module load Java/11.0.16

set -f

nextflow_path=[path to folder containing Nextflow executable]

parsed_loci=[parsed LBF loci from fine-mapping, one output of main.nf]
overlap_file=[file with cis-trans overlaps, one output of main.nf]
ref=[variant reference file: 1000G-30x_index.parquet]
gtf=[ENSEMBL GTF e.g.Homo_sapiens.GRCh38.106.gtf.gz]
ld=[empirical LD panel]
output_folder=[output folder]

NXF_VER=23.04.4 ${nextflow_path}/nextflow run coloc_on_parsed_data.nf \
--parsed_loci ${parsed_loci} \
--overlap_file ${overlap_file} \
--allele_info ${ref} \
--ld_reference ${ld} \
--gtf ${gtf} \
--coloc_threshold 0.8 \
--full_output false \
--OutputDir ${output_folder} \
-profile slurm,singularity \
-resume 
