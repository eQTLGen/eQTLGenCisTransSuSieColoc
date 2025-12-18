#!/usr/bin/env nextflow

/*
 * enables modules
 */
nextflow.enable.dsl = 2


def helpmessage() {

log.info"""

CisTransSuSieColoc v${workflow.manifest.version}"
===========================================================
Pipeline for running fast cis-trans colocalisation analyses on the fine-mapped cis- and trans-eQTLs.

Usage:

nextflow run main.nf 
--finemapped_signals \
--ld_reference \
--allele_info \
--gtf \
--OutputDir

Mandatory arguments:
--finemapped_signals        tar archive with fine-mapping output files.
--ld_reference              eQTLGen LD reference.
--allele_info               Parquet file with alleles and SNP positions for eQTL dataset.
--gtf                       GTF file for gene annotation.

Optional arguments:
--coloc_threshold           COLOC PP4 threshold to declare colocalisation. Defaults to 0.8.
--full_output               Whether to output all coloc results, including those which show no colocalisation (true/false). Defaults to false.
--OutputDir                 Output directory. Defaults to "results".
""".stripIndent()

}

if (params.help){
    helpmessage()
    exit 0
}

// Default parameters
params.OutputDir = 'results'
params.coloc_threshold = 0.8
params.full_output = false

//Show parameter values
log.info """===============================================================
eQTLGen cis-trans fine-mapped coloc pipeline v${workflow.manifest.version}"
==========================================================================="""
def summary = [:]
summary['Pipeline Version']                         = workflow.manifest.version
summary['Current user']                             = "$USER"
summary['Current home']                             = "$HOME"
summary['Current path']                             = "$PWD"
summary['Working dir']                              = workflow.workDir
summary['Script dir']                               = workflow.projectDir
summary['Config Profile']                           = workflow.profile
summary['Container Engine']                         = workflow.containerEngine
if(workflow.containerEngine) summary['Container']   = workflow.container
summary['Output directory']                         = params.OutputDir
summary['Fine-mapped files']                        = params.finemapped_signals
summary['LD reference']                             = params.ld_reference
summary['Allele info file']                         = params.allele_info
summary['GTF file']                                 = params.gtf
summary['COLOC PP4 threshold']                      = params.coloc_threshold
summary['COLOC full output']                        = params.full_output
// import modules
include { UNTAR; PARSELOCI; MAKEANNOTATIONTABLE; COLOCLBF; PARSEGENENAMES; Untar; ParseLoci; MakeAnnotationTable; ColocLbf; ParseGeneNames} from './modules/CisTransMr.nf'

log.info summary.collect { k,v -> "${k.padRight(21)}: $v" }.join("\n")
log.info "======================================================="

// Define argument channels
finemapped_ch = Channel.fromPath(params.finemapped_signals)
allele_ch = Channel.fromPath(params.allele_info)
gtf_ch = Channel.fromPath(params.gtf)
ld_ch = Channel.fromPath(params.ld_reference, type: 'dir')
coloc_pp4_ch = Channel.value(params.coloc_threshold)
full_output_ch = Channel.value(params.full_output)

workflow {

        UNTAR(finemapped_ch)

        parse_loci_input_ch = UNTAR.out.flatten().combine(allele_ch).combine(gtf_ch)

        PARSELOCI(parse_loci_input_ch)

        loci_ch = PARSELOCI.out[0].flatten()
        log_ch  = PARSELOCI.out[1].flatten()

        log_ch.collectFile(name: 'combined_analysis.log', keepHeader: true, skip: 1).set { final_log_ch }

        loci_ch = loci_ch.map { file ->
        def name = file.getName() 
        tuple(name, file)
        }
 
       MAKEANNOTATIONTABLE(final_log_ch)
        
       MAKEANNOTATIONTABLE.out
         .splitCsv(header: true, sep: '\t')
         .map { row ->
             def cis_gene = row.cis_gene
             def cis_file = row.cis_file
             def trans_file = row.trans_file
             return [cis_file, trans_file, cis_gene]
         }
         .set { gene_file_tuples_ch }

        gene_file_tuples_ch
        .combine(loci_ch, by: 0)
        .map { row ->
            def (cis_name, trans_name, gene, cis_path) = row
            tuple(trans_name, gene, cis_name, cis_path)
        }
        .combine(loci_ch, by: 0)
                .map { row ->
            def (trans_name, gene, cis_name, cis_path, trans_path) = row
            tuple(gene, cis_path, trans_path)
        }
        .unique()
        .groupTuple()
        .map { row ->
        def (gene, cis_path, trans_path) = row
            def unique_cis = cis_path*.toString().unique().collect { file(it) }
            def unique_trans = trans_path*.toString().unique().collect { file(it) }
            tuple(gene, unique_cis, unique_trans)
        }
        .collate(5)
        .map { batch ->
        def genes      = batch.collect { it[0] }
        def cis_paths  = batch.collect { it[1] }
        def trans_paths = batch.collect { it[2] }

        tuple(cis_paths, trans_paths)
        }
        .map { cis_list, trans_list ->
        def flat_cis = cis_list.flatten().unique()
        def flat_trans = trans_list.flatten().unique()
        return [flat_cis, flat_trans]
        }
        .set { gene_file_tuples_ch2 }
    
        PARSEGENENAMES(gtf_ch)

        coloc_input_ch = MAKEANNOTATIONTABLE.out.combine(coloc_pp4_ch).combine(full_output_ch).combine(PARSEGENENAMES.out).combine(allele_ch).combine(ld_ch).combine(gene_file_tuples_ch2)

        COLOCLBF(coloc_input_ch)
        annotate_input_ch = COLOCLBF.out.flatten().filter { it.name.endsWith('_coloc_results.txt') }.collectFile(name: 'CisTransColocSusieResults.txt', keepHeader: true, sort: true, storeDir: "${params.OutputDir}")

    }


workflow.onComplete {
    println ( workflow.success ? "Pipeline finished!" : "Something crashed...debug!" )
}
