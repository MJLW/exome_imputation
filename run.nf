

def interpolateReferenceFile(Map reference, def chr) {
    assert reference.dir != null : "Missing dir in ${reference}"
    assert reference.prefix != null : "Missing prefix in ${reference}"
    assert reference.postfix != null : "Missing postfix in ${reference}"

    return "${reference.dir}/${reference.prefix}${chr}${reference.postfix}"
}


process PrepareReference {
    tag "chr${chr}"
    publishDir "${params.output_dir}/reference/chr${chr}", mode: "link"

    input:
    tuple val(chr)

    output:
    tuple val(chr), path("1000G.chr${chr}*")

    script:
    def vcf = interpolateReferenceFile(params.interpolated_refs.reference_vcfs, chr)
    def map = interpolateReferenceFile(params.interpolated_refs.genetic_maps, chr)
    """
        export TMPDIR=/ifs/temp/
        module load bioinf/bcftools

        # Filter to SNPs
        bcftools norm -m -any ${vcf} -Ou --threads ${task.cpus} | bcftools annotate --rename-chrs ${params.append_chr_map} | bcftools view -m 2 -M 2 -v snps --threads ${task.cpus} -Ob -o 1000G.bcf
        bcftools index 1000G.chr.bcf

        # Remove genotypes to speed up read access while chunking
        bcftools view -G -Oz -o 1000G.sites.bcf 1000G.bcf
        bcftools index 1000G.sites.bcf

        # Chunk reference
        ${params.bins.glimpse.chunk} --input 1000G.sites.bcf --region chr${chr} --output chunks.txt --maps ${map}

        # Create binary reference panel from chunks
        while IFS="" read -r LINE || [ -n "\$LINE" ];
        do
            printf -v ID "%02d" \$(echo \$LINE | cut -d" " -f1)
            IRG=\$(echo \$LINE | cut -d" " -f3)
            ORG=\$(echo \$LINE | cut -d" " -f4)

            ${params.bins.glimpse.split_reference} --threads ${task.cpus} --reference 1000G.bcf --map ${map} --input-region \$IRG --output-region \$ORG --output 1000G.chr${chr}
        done < chunks.txt
    """
}


process PhaseChunk {
    tag "${trio_id}.${relationship}.chr${chr}.chunk${chunk}"
    publishDir "${params.output_dir}/phased/${trio_id}.${relationship}.chr${chr}", mode: "link"

    input:
    tuple val(chr), val(chunk), path(reference), val(trio_id), val(relationship), path(cram), path(crai)

    output:
    tuple val(chr), val(trio_id), val(relationship), path("chunk${chunk}.bcf"), path("chunk${chunk}.bcf.csi")

    script:
    """
        export TMPDIR=/ifs/temp/
        module load bioinf/bcftools

        ${params.bins.glimpse.phase} -F ${params.fasta_grch37} --bam-file ${cram} --reference ${reference} --output chunk${chunk}.bcf
        bcftools index chunk${chunk}.bcf
    """
}

process LigateChunks {
    tag "${trio_id}.${relationship}.chr${chr}"
    publishDir "${params.output_dir}/ligated/${trio_id}.${relationship}", mode: "link"


    input:
    tuple val(chr), val(trio_id), val(relationship), path(bcfs), path(bcf_csis)

    output:
    tuple val(chr), val(trio_id), val(relationship), path("chr${chr}.bcf"), path("chr${chr}.bcf.csi")

    script:
    """
        export TMPDIR=/ifs/temp/
        module load bioinf/bcftools

        # Depends on file name from previous step
        ls -v chunk*.bcf > bcfs.txt

        ${params.bins.glimpse.ligate} --input bcfs.txt --output chr${chr}.bcf --threads ${task.cpus}
        bcftools index chr${chr}.bcf
    """
}

workflow {
    counter = 0
    Channel.of(1..22) | PrepareReference | transpose | map { chr, reference -> tuple(chr, counter++, reference) } | set { references }

    trio_dirs = Channel.fromPath("${params.input_dir}/rumc_trio_*/", type: "dir").take(3)
    relationships = Channel.of("proband", "mother", "father")
    trio_crams = trio_dirs.combine(relationships).map { trio_dir, relationship ->
        def trio_id = trio_dir.getName()
        def cram = file("${trio_dir}/${trio_id}.cram")
        def cram_crai = file("${trio_dir}/${trio_id}.cram.crai")
        tuple(trio_id, relationship, vcf, vcf_csi, cram, cram_crai)
    }

    references.combine(trio_crams) | PhaseChunk | groupTuple(by: [0, 2, 3]) | LigateChunks | set { ligated_chrs }
}
