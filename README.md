# Pipeline for running coloc analyses between cis- and trans-eQTLs

This pipeline uses fine-mapped eQTLs from eQTLGen phase 2 project and runs colocalisation analysis between each cis- and trans-eQTL locus that overlaps. It makes use of the fine-mapping results, therefore analyses up to 10 independent signals per every cis- and trans-locus.

## Usage information

### Requirements for the system

- Have access to HPC with multiple cores.
- Have Bash >=3.2 installed.
- Have Java >=11 installed.
- Have Slurm scheduler managing the jobs in the HPC.
- HPC has Singularity installed and running.
  
### Setup of the pipeline

You can either clone it by using git (if available in HPC):
git clone https://github.com/eQTLGen/eQTLGenEqtlGwasColoc.git
Or just download this from the github download link and unzip.

### Running the pipeline

There are two Nextflow scripts for running the analysis:

`main.nf` uses as input the compressed .tar file that contains individual fine-mapped loci from eQTLGen fine-mapping pipeline, and runs the full colocalisation analysis. 

`coloc_on_parsed_data.nf` uses as input already unzipped and parsed loci, as well as file with cis-trans locus overlaps. These are output by `main.nf`. The purpose of this script is to save time and resources when locus parsing and overlap has already been previously done.

### Required inputs

`--finemapped_signals` tar archive with fine-mapping output files.
`--ld_reference` eQTLGen LD reference.
`--allele_info` Parquet file with alleles and SNP positions for eQTL dataset.
`--gtf` ENSEMBL GTF file for gene annotation.


`--parsed_loci` Folder with parsed and fine-mapped cis- and trans- loci.
`--overlap_file` File with cis-trans overlaps.

### Optional inputs

`--coloc_threshold`           COLOC PP4 threshold to declare colocalisation. Defaults to 0.8.
`--full_output`               Whether to output all coloc results, including those which show no colocalisation (true/false). Defaults to false.
`--OutputDir`                 Output directory. Defaults to "results".

### Outputs

Table with results of the cis-trans colocalisation results (posterior probabilities from colocalisation test PP0, PP1, PP2, PP3, PP4). It also reports the LD R2 between the lead variants of colocalising signals and both cis- and trans-effects (beta, se(beta)) of those lead variants.

## Acknowledgements

Coloc method and package is the work of Chris Wallace and colleagues.

web page: 

https://chr1swallace.github.io/coloc/

publications: 

Wallace, C. Statistical Testing of Shared Genetic Control for Potentially Related Traits. Genetic Epidemiology 37, 802–813 (2013).

Giambartolomei, C. et al. Bayesian Test for Colocalisation between Pairs of Genetic Association Studies Using Summary Statistics. PLoS Genetics 10, e1004383 (2014).

Wallace, C. A more accurate method for colocalisation analysis allowing for multiple causal variants. PLOS Genetics 17, e1009440 (2021).

Nextflow is the work of Di Tomasso and colleagues.

web page:

https://www.nextflow.io/

publications:

Di Tommaso, P. et al. Nextflow enables reproducible computational workflows. Nature Biotechnology 35, 316–319 (2017).


