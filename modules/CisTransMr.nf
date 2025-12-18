#!/bin/bash nextflow

process Untar {
    scratch '$TMPDIR'

    input:
        path(tar_archive)

    output:
        path("finemapped.result.*")

    script:
    """
    tar -xf ${tar_archive}
    """
}

process ParseLoci {
    scratch '$TMPDIR'

      publishDir "${params.OutputDir}/parsed_loci/", mode: 'copy', overwrite: true, pattern: "ENSG*txt.gz"

    input:
        tuple path(raw_file), path(ref), path(gtf)

    output:
       path("ENSG*txt.gz")
       path("*_AnnotationFile.txt")

    script:
        """
        ParseLoci.R \
        --input_file ${raw_file} \
        --reference ${ref} \
        --gtf ${gtf}
        """
}

process MakeAnnotationTable {
    scratch '$TMPDIR'
    
    publishDir "${params.OutputDir}", mode: 'copy', overwrite: true, pattern: "CisTransOverlaps.txt"

    input:
        path(ensg)

    output:
        path("CisTransOverlaps.txt")

    script:
    """
    ConstructAndAnnotateTable.R
    """

}

process ParseGeneNames {
    scratch '$TMPDIR'

    tag "${gene}"
    input:
        path(gtf)
    output:
        path("GeneNames.txt")

    shell:
        """
        ParseGeneNames.R \
        --gtf ${gtf} 
        """
}

process ColocLbf {
    scratch '$TMPDIR'

    tag "${gene}"
    input:
        tuple path(overlapfile), val(coloc_th), val(full_output), path(gene_names), path(ref), path(ld), path(cis_paths), path(trans_paths)
    output:
        path("*_coloc_results.txt")

    shell:
        """
        Coloc_LBF_lean.R \
        --overlap_file CisTransOverlaps.txt \
        --ld_folder ${ld} \
        --coloc_threshold ${coloc_th} \
        --gene_names ${gene_names} \
        --reference ${ref} \
        --full_results ${full_output}
        """
}


workflow UNTAR {
    take:
        data

    main:
        untar_ch = Untar(data)
        
    emit:
        untar_ch

}

workflow PARSELOCI {
    take:
        data

    main:
        ParseLoci_output_ch = ParseLoci(data)

    emit:
        loci_ch = ParseLoci.out[0]
        log_ch  = ParseLoci.out[1]
}

workflow PARSEGENENAMES {
    take:
        data

    main:
        ParseLoci_output_ch = ParseGeneNames(data)

    emit:
        ParseLoci_output_ch
}


workflow MAKEANNOTATIONTABLE {
    take:
        data

    main:
        MakeAnnotationTable_output_ch = MakeAnnotationTable(data)

    emit:
        MakeAnnotationTable_output_ch
}

workflow COLOCLBF {
    take:
        data

    main:
        ColocLbf_output_ch = ColocLbf(data)

    emit:
        ColocLbf_output_ch
}
