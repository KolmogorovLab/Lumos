#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

/*
 * Align reads using minimap2, sort BAM using samtools, and create BAM index
 */
process alignMinimap2 {

    container 'docker://quay.io/jmonlong/minimap2_samtools:v2.24_v1.16.1'
    cpus 28
    memory '128 GB'
    time '24.h'

    input:
        path ref
        path reads, stageAs: "input_reads/*"
    output:
        path 'aligned.bam', emit: bam
        path 'aligned.bam.bai', emit: bam_idx
          
    script:
        // ONT wants a shorter seed; the map-hifi preset sets its own.
        def mm2Preset = params.platform == 'pacbio' ? 'map-hifi' : 'map-ont -k 17'
        """  
        samtools cat input_reads/* | \
          samtools fastq -TMm,Ml,MM,ML - | \
          minimap2 -ax ${mm2Preset} -t ${task.cpus} -K 1G -y --eqx ${ref} - | \
          samtools sort -@4 -m 4G > aligned.bam
        samtools index -@8 aligned.bam
        """
}   


process fastaIndex {
  tag "${reference?.name}"
  container 'docker://quay.io/jmonlong/minimap2_samtools:v2.24_v1.16.1'
  cpus 1
  memory '4G'
  executor 'local'

  input:
    path reference
  output:
    path "${reference}.fai", emit: ref_idx
  script:
  """
  samtools faidx ${reference}
  """
}
    
process callClair3 {
    container 'docker://hkubal/clair3:v2.0.6'
    cpus 28
    memory '128 G'
    time '24.h'

    input:
        path alignedBam
        path indexedBai
        path reference
        path referenceIdx

    output:
        path 'clair3_output/merge_output.vcf.gz', emit: vcf

    
    script:
        // Clair3 calls PacBio HiFi 'hifi'. Models ship in the image under
        // /opt/models; params.clair3_model overrides the platform default.
        // Note: v2 cannot read v1 TensorFlow models, including ONT's Rerio ones.
        def clair3Platform = params.platform == 'pacbio' ? 'hifi' : 'ont'
        def clair3Model = params.clair3_model ?: (params.platform == 'pacbio'
            ? '/opt/models/hifi_revio'
            : '/opt/models/r1041_e82_400bps_sup_v520')
        """
        /opt/bin/run_clair3.sh \
            --bam_fn=${alignedBam} \
            --ref_fn=${reference} \
            --threads=${task.cpus} \
            --platform="${clair3Platform}" \
            --model_path=${clair3Model} \
            --sample_name=${params.genome_name} \
            --output="clair3_output"
        """
}

process phaseLongphase {

    container 'docker://mkolmogo/longphase:1.7.3'
    cpus 10
    memory '64 G'
    time '4.h'

    input:
        path alignedBam
        path indexedBai
        path reference
        path referenceIdx
        path vcf

    output:
        path 'longphase.vcf.gz', emit: phasedVcf

    
    script:
        def longphaseFlag = params.platform == 'pacbio' ? '--pb' : '--ont'
        """
        longphase phase -s ${vcf} -b ${alignedBam} -r ${reference} -t ${task.cpus} -o longphase ${longphaseFlag}
        bgzip longphase.vcf
        """
}

process haplotagWhatshap {
    container 'docker://mkolmogo/whatshap:2.3'
    cpus 8
    memory '64 G'
    time '10.h'

    input:
        path reference
        path referenceIdx
        path phasedVcf
        path alignedBam, stageAs: "input.bam"
        path indexedBai, stageAs: "input.bam.bai"

    output:
        path 'haplotagged.bam', emit: bam
        path 'haplotagged.bam.bai', emit: bam_idx

    script:
        """
        tabix ${phasedVcf}
        whatshap haplotag --reference ${reference} ${phasedVcf} ${alignedBam} -o 'haplotagged.bam' --ignore-read-groups \
            --tag-supplementary --skip-missing-contigs --output-threads 4
        samtools index -@8 haplotagged.bam
        """
}

def MODKIT_DOCKER = 'docker://mkolmogo/modkit:0.4.1'

process modkitDMR{
        container MODKIT_DOCKER
        cpus 28
        memory '64 G'
        time '10.h'

        input:
            path hp1Bed
		    path hp1BedIdx
		    path hp2Bed
		    path hp2BedIdx
            path reference
            path referenceIdx
            path cpgbed

        output:
                path 'dmr_hp1_vs_hp2.bed.gz', emit:dmrHp1Hp2
        script:
            """
            modkit dmr pair -a ${hp1Bed} -b ${hp2Bed} -o ./dmr_hp1_vs_hp2.bed -r ${cpgbed} --ref ${reference} --base C --threads ${task.cpus}
            bgzip dmr_hp1_vs_hp2.bed
            """
}

process modkitStats{
        container MODKIT_DOCKER
        cpus 28
        memory '64 G'
        time '10.h'

        input:
            path methylBed
		    path methylBedIdx
            path cpgbed

        output:
        	path "${methylBed.simpleName}.stats.tsv", emit: stats

        script:
            // PacBio basecallers call only 5mC, so asking for 'h' there yields
            // zero-filled columns that look like a real "no 5hmC" measurement.
            def modCodes = params.mod_codes ?: (params.platform == 'pacbio' ? 'm' : 'h,m')
            """
            modkit stats ${methylBed} --regions ${cpgbed} -o ./${methylBed.simpleName}.stats.tsv --mod-codes "${modCodes}" --threads ${task.cpus}
            """
}

process modkitPileupByHaplotype{
        container MODKIT_DOCKER
        cpus 28
        memory '64 G'
        time '10.h'

        input:
            path tumorBam
            path tumorBamIdx
            path reference
            path referenceIdx
		    path cpgbed

	    output:
            path 'methyl_hp1.bed.gz', emit:methylHp1
            path 'methyl_hp2.bed.gz', emit:methylHp2
            path 'methyl_hp1.bed.gz.tbi', emit:methylHp1Idx
            path 'methyl_hp2.bed.gz.tbi', emit:methylHp2Idx
            path 'methyl_hp1_cpg_islands.bed.gz', emit:methylHp1CpgIslands
            path 'methyl_hp2_cpg_islands.bed.gz', emit:methylHp2CpgIslands

        script:
            """
            modkit pileup ${tumorBam} . -t ${task.cpus} --combine-strands --cpg --ref ${reference} --no-filtering --partition-tag HP --prefix methyl_hp
            mv methyl_hp_1.bed methyl_hp1.bed
            mv methyl_hp_2.bed methyl_hp2.bed
            bgzip methyl_hp1.bed
            tabix -p bed methyl_hp1.bed.gz
            bgzip methyl_hp2.bed
            tabix -p bed methyl_hp2.bed.gz
            bedtools intersect -a methyl_hp1.bed.gz -b ${cpgbed} -wa -wb | bgzip > methyl_hp1_cpg_islands.bed.gz
            bedtools intersect -a methyl_hp2.bed.gz -b ${cpgbed} -wa -wb | bgzip > methyl_hp2_cpg_islands.bed.gz
            """
}


process modkitPileupTotal{
        container MODKIT_DOCKER
        cpus 28
        memory '64 G'
        time '10.h'

        input:
            path tumorBam
            path tumorBamIdx
            path reference
            path referenceIdx
		    path cpgbed

	    output:
            path 'methyl_total.bed.gz', emit:methylTotal
            path 'methyl_total.bed.gz.tbi', emit:methylTotalIdx
            path 'methyl_total_cpg_islands.bed.gz', emit:methylTotalCpgIslands

        script:
            """
            modkit pileup ${tumorBam} methyl_total.bed -t ${task.cpus} --combine-strands --cpg --ref ${reference} --no-filtering
            bgzip methyl_total.bed
            tabix -p bed methyl_total.bed.gz
            bedtools intersect -a methyl_total.bed.gz -b ${cpgbed} -wa -wb | bgzip > methyl_total_cpg_islands.bed.gz
            """
}

def SEVERUS_DOCKER = 'docker://mkolmogo/severus:1.8-033ccb3'

process severusTumorOnly {
    container SEVERUS_DOCKER
    cpus 28
    memory '128 G'
    time '8.h'

    input:
        path tumorBam
        path tumorBamIdx
        path phasedVcf
        path vntrBed
        path panelOfNormals

    output:
        path 'severus_out/*', arity: '3..*', emit: severusFullOutput
        path 'severus_out/somatic_SVs/severus_somatic.vcf', emit: severusSomaticVcf

    script:
        """
        tabix ${phasedVcf}
        severus --target-bam ${tumorBam} --out-dir severus_out -t ${task.cpus} --phasing-vcf ${phasedVcf} \
            --vntr-bed ${vntrBed} --PON ${panelOfNormals} --output-read-ids --min-reference-flank 0 --single-bp --resolve-overlaps --max-unmapped-seq 7000 --between-junction-ins 
        """
}

process severusTumorNormal {
    container SEVERUS_DOCKER
    cpus 28
    memory '128 G'
    time '8.h'

    input:
        path tumorBam, stageAs: "tumor.bam"
        path tumorBamIdx, stageAs: "tumor.bam.bai"
        path normalBam, stageAs: "normal.bam"
        path normalBamIdx, stageAs: "normal.bam.bai"
        path phasedVcf
        path vntrBed

    output:
        path 'severus_out/*', arity: '3..*', emit: severusFullOutput
        path 'severus_out/somatic_SVs/severus_somatic.vcf', emit: severusSomaticVcf

    script:
        """
        tabix ${phasedVcf}
        severus --target-bam ${tumorBam} --control-bam ${normalBam} --out-dir severus_out -t ${task.cpus} --phasing-vcf ${phasedVcf} \
            --vntr-bed ${vntrBed} --output-read-ids --min-reference-flank 0 --single-bp --resolve-overlaps --max-unmapped-seq 7000 --between-junction-ins 
        """
}

def WAKHAN_DOCKER = 'docker://mkolmogo/wakhan:0.5.0-bfd10f7'
def WAKHAN_BIN = 50000

process wakhanHapcorrect {
    container WAKHAN_DOCKER
    cpus 16
    memory '64 G'
    time '14.h'

    input:
        path tumorBam, stageAs: "tumor.bam"
        path tumorBamIdx, stageAs: "tumor.bam.bai"
        path reference
        path tumorSmallPhasedVcf

    output:
        path 'wakhan_hapcorrect/*', arity: '3..*', emit: wakhanHPOutput
        path 'wakhan_hapcorrect/phasing_output/rephased.vcf.gz', emit: rephasedVcf

    script:
        """
        tabix ${tumorSmallPhasedVcf}
        wakhan hapcorrect --threads ${task.cpus} --reference ${reference} --target-bam ${tumorBam} --tumor-phased-vcf ${tumorSmallPhasedVcf} \
          --genome-name ${params.genome_name} --out-dir-plots wakhan_hapcorrect --bin-size ${WAKHAN_BIN}  --phaseblocks-enable \
          --contigs ${params.contigs} --copynumbers-subclonal-enable
        """
}

process wakhanCNA {
    container WAKHAN_DOCKER
    cpus 16
    memory '64 G'
    time '14.h'

    input:
        path tumorBam, stageAs: "tumor.bam"
        path tumorBamIdx, stageAs: "tumor.bam.bai"
        path reference
        path tumorSmallPhasedVcf
        path severusSomaticVcf
	    path hapcorrect_out, stageAs: "hapcorrect_input/*"

    output:
        path "wakhan_cna", emit: wakhanOutput

    script:
        """
        tabix ${tumorSmallPhasedVcf}
        cp -rL hapcorrect_input wakhan_cna
        wakhan cna --threads ${task.cpus} --reference ${reference} --target-bam ${tumorBam} --tumor-phased-vcf ${tumorSmallPhasedVcf} \
          --genome-name ${params.genome_name} --use-sv-haplotypes --out-dir-plots wakhan_cna --bin-size ${WAKHAN_BIN}  --breakpoints ${severusSomaticVcf} --phaseblocks-enable \
          --contigs ${params.contigs} --copynumbers-subclonal-enable
	"""
}

process wakhanHapcorrectTN {
    container WAKHAN_DOCKER
    cpus 16
    memory '64 G'
    time '14.h'

    input:
        path tumorBam, stageAs: "tumor.bam"
        path tumorBamIdx, stageAs: "tumor.bam.bai"
        path reference
        path tumorSmallPhasedVcf

    output:
        path 'wakhan_hapcorrect/*', arity: '3..*', emit: wakhanHPOutput
        path 'wakhan_hapcorrect/phasing_output/rephased.vcf.gz', emit: rephasedVcf

    script:
        """
        tabix ${tumorSmallPhasedVcf}
        wakhan hapcorrect --threads ${task.cpus} --reference ${reference} --target-bam ${tumorBam} --normal-phased-vcf ${tumorSmallPhasedVcf} \
          --genome-name ${params.genome_name} --out-dir-plots wakhan_hapcorrect --bin-size ${WAKHAN_BIN}  --phaseblocks-enable \
          --contigs ${params.contigs} --copynumbers-subclonal-enable
        """
}

process wakhanCNATN {
    container WAKHAN_DOCKER
    cpus 16
    memory '64 G'
    time '14.h'

    input:
        path tumorBam, stageAs: "tumor.bam"
        path tumorBamIdx, stageAs: "tumor.bam.bai"
        path reference
        path tumorSmallPhasedVcf
        path severusSomaticVcf
        path hapcorrect_out, stageAs: "hapcorrect_input/*"

    output:
        path "wakhan_cna", emit: wakhanOutput

    script:
        """
        tabix ${tumorSmallPhasedVcf}
        cp -rL hapcorrect_input wakhan_cna
        wakhan cna --threads ${task.cpus} --reference ${reference} --target-bam ${tumorBam} --normal-phased-vcf ${tumorSmallPhasedVcf} \
          --use-sv-haplotypes --genome-name ${params.genome_name} --out-dir-plots wakhan_cna --bin-size ${WAKHAN_BIN}  --breakpoints ${severusSomaticVcf} --phaseblocks-enable \
          --contigs ${params.contigs} --copynumbers-subclonal-enable
	"""
}

def DEEPSOMATIC_DOCKER = 'docker://google/deepsomatic:1.9.0'

//Assigns each somatic SNV to a haplotype by counting HP-tagged reads over it,
//rewriting GT/PS and adding HP_ALT, HP_COV and PHASE_STATUS. Runs in the
//whatshap image because it needs pysam, which whatshap already depends on.
//
//Fed DeepSomatic's full ds.merged.vcf.gz: --drop-non-pass does the PASS
//filtering itself, so no step upstream has to, and swapping the DeepSomatic
//runner cannot break it. The sample column is read from the VCF, which carries
//exactly one; the script errors rather than guess if that ever changes.
process phaseSomatic {
    container 'docker://mkolmogo/whatshap:2.3'
    cpus 16
    memory '32 G'
    time '8.h'

    input:
        path somaticVcf
        path haplotaggedBam, stageAs: "haplotagged.bam"
        path haplotaggedBai, stageAs: "haplotagged.bam.bai"

    output:
        path 'ds.somatic_pass.phased.vcf.gz', emit: phasedSomaticVcf

    script:
        """
        phase_somatic_mutations.py ${somaticVcf} haplotagged.bam \
            --drop-non-pass \
            --out-vcf ds.somatic_pass.phased.vcf.gz \
            -t ${task.cpus}
        """
}


process deepsomaticTumorOnly {
    def genomeName = params.genome_name
    def outDir = "deepsomatic_out"

    container DEEPSOMATIC_DOCKER
    cpus 56
    memory '240 G'
    time '48.h'
    clusterOptions '--exclusive'

    input:
        path tumorBam, stageAs: "tumor.bam"
        path tumorBamIdx, stageAs: "tumor.bam.bai"
        path reference
        path referenceIdx
    
    output:
        path 'deepsomatic_out/ds.merged.vcf.gz', emit: deepsomaticOutput

    script:
        """
        ds_parallel_tumor_only.sh ${tumorBam} ${reference} ${outDir} ${genomeName} ${params.platform}
        """
}

process deepsomaticTumorNormal {
    container DEEPSOMATIC_DOCKER
    cpus 56
    memory '240 G'
    time '48.h'
    clusterOptions '--exclusive'

    def genomeName = params.genome_name
    def outDir = "deepsomatic_out"

    input:
        path tumorBam, stageAs: "tumor.bam"
        path tumorBamIdx, stageAs: "tumor.bam.bai"
        path normalBam, stageAs: "normal.bam"
        path normalBamIdx, stageAs: "normal.bam.bai"
        path reference
        path referenceIdx

 
   output:
        path 'deepsomatic_out/ds.merged.vcf.gz', emit: deepsomaticOutput

    script:
        """
        ds_parallel_tumor_normal.sh ${tumorBam} ${normalBam} ${reference} ${outDir} ${genomeName}-T ${genomeName}-N ${params.platform}
        """
}
