process POSTVEP {
    tag "$meta.id"
    label 'process_medium'

    container "${params.singularity_dir}/bioinfotools_2.0.0.sif"

    input:
    tuple val(meta), path(vep_tsv), path(roh_automap)
    path dbNSFP_gene
    path omim
    path regiondict
    path domino
    path tissue_expression
    val maf
    path genefilter
    path glowgenes
    val assembly
    path projectDir

    output:
    tuple val(meta), path("*.SNV.INDEL.annotated.tsv"), emit: pvm_tsv

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
	def omim_field = omim ? "--omim ${omim}" : ''
    def genefilter_field = genefilter ? "--genefilter ${genefilter}" : ''
	def glowgenes_field = glowgenes ? "--glowgenes ${glowgenes}" : ''
    def automap = roh_automap ? "--automap '${roh_automap}'" : ''

    """

    Rscript ${projectDir}/bin/post-VEP_modification_tblab.R \\
    --input ${vep_tsv} \\
    --output ${prefix}.${assembly}.SNV.INDEL.annotated.tsv \\
    --dbNSFPgene ${dbNSFP_gene} \\
    --regiondict ${regiondict} \\
    --domino ${domino} \\
    --expression ${tissue_expression} \\
    --maf ${maf} \\
    ${automap} \\
    ${omim_field} \\
    ${genefilter_field} \\
    ${glowgenes_field}
    
    """
}
