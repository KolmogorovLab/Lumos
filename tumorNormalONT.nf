#!/usr/bin/env nextflow
nextflow.enable.dsl     = 2
//nextflow.preview.output = true   //uncomment for for 25.04.2


include { callClair3; phaseLongphase; phaseSomatic; severusTumorNormal; wakhanCNATN; wakhanHapcorrectTN; modkitDMR; modkitPileupTotal; modkitPileupByHaplotype; deepsomaticTumorNormal } from "./processes/processes.nf"
include { alignMinimap2 as alignTumor } from "./processes/processes.nf"
include { alignMinimap2 as alignNormal } from "./processes/processes.nf"
include { fastaIndex as fastaIndex } from "./processes/processes.nf"
include { haplotagWhatshap as haplotagNormal } from "./processes/processes.nf"
include { haplotagWhatshap as haplotagTumor } from "./processes/processes.nf"
include { modkitStats as modkitStatsHP1   } from "./processes/processes.nf"
include { modkitStats as modkitStatsHP2   } from "./processes/processes.nf"
include { modkitStats as modkitStatsTotal } from "./processes/processes.nf"




// ---------- default user params ----------
params.reads_tumor    = null
params.reads_normal   = null   
params.reference      = null
params.vntr           = null
params.clair3_model   = null   // override the image's bundled model
params.cpgs           = null

params.genome_name    = 'Sample'      // names Wakhan output and the DeepSomatic samples

params.skip           = null         // comma-separated stages to skip: dmr, snv.
                                           // SV and CNA always run.

params.contigs        = 'chr1-22,chrX' // Wakhan --contigs
params.platform       = null          // REQUIRED: ont | pacbio
params.mod_codes      = null          // modkit mod codes; unset = the platform's
                                      // defaults, ont 'h,m' and pacbio 'm'

params.aligned_input = 'false'        // 'true' | 'false'
params.aligned_tumor  = null
params.aligned_normal = null     
params.aligned_tumor_bai  = null
params.aligned_normal_bai = null     


//SV and CNA always run; dmr and snv can be skipped individually.
def SKIPPABLE = ['dmr','snv'] as Set
def SKIP = (params.skip ?: '').toString().toLowerCase()
             .split(',').collect{ it.trim() }.findAll{ it } as Set
if (SKIP - SKIPPABLE)
  error "--skip: unknown stage(s) ${(SKIP - SKIPPABLE).join(', ')}; " +
        "skippable: ${SKIPPABLE.join(', ')}"

def RUN_DMR = !('dmr' in SKIP)
def RUN_SNV = !('snv' in SKIP)

// ---------- subworkflow with alignment toggle + modes ----------
workflow tumorNormalOntWorkflow {

  take:
    readsT               // (Tumor sample, fastq) tuples (used only if alignment == 'true')
    readsN               // (Normal sample, fastq) tuples (used only if alignment == 'true')
    alignedTumor       // BAM (used only if alignment == 'false')
    alignedTumorBai       // BAI (used only if alignment == 'false')
    alignedNormal       // BAM (used only if alignment == 'false')
    alignedNormalBai       // BAI (used only if alignment == 'false')
    reference           // fasta
    vntrAnnotation
    cpgs

  main:

    if (!(params.platform in ['ont','pacbio']))
      error "--platform must be 'ont' or 'pacbio', got '${params.platform}'"

    // Unify BAM/BAI/REF_IDX depending on alignment mode
    def alignTrue = params.aligned_input.toString().toLowerCase() == 'false'

    // The .fai is never read by name, but downstream tools need it staged
    // next to the reference, so index it once for both alignment modes.
    fastaIndex(reference)
    def refIdxCh = fastaIndex.out.ref_idx

    // Defaults
    def bamCh
    def baiCh
    def NbamCh
    def NbaiCh

    if (alignTrue) {
      // Align from reads
      alignTumor(reference, readsT.collect())
      bamCh    = alignTumor.out.bam
      baiCh    = alignTumor.out.bam_idx
	  
      alignNormal(reference, readsN.collect())
      NbamCh    = alignNormal.out.bam
      NbaiCh    = alignNormal.out.bam_idx
    }
    else {
      // Use pre-aligned BAM/BAI
      bamCh    = alignedTumor
      baiCh    = alignedTumorBai
      NbamCh    = alignedNormal
      NbaiCh    = alignedNormalBai
    }

    // 2) Clair3 (requires BAM/BAI/REF/REF_IDX)
    callClair3(
      NbamCh,
      NbaiCh,
      reference,
      refIdxCh
    )

    // 3) Longphase (requires BAM/BAI/REF/REF_IDX + VCF)
    phaseLongphase(
      NbamCh,
      NbaiCh,
      reference,
      refIdxCh,
      callClair3.out.vcf
    )

    // 4) Wakhan hap-correct
    wakhanHapcorrectTN(
      bamCh,
      baiCh,
      reference,
      phaseLongphase.out.phasedVcf
    )

    // 5) Whatshap haplotag
    haplotagNormal(
      reference,
      refIdxCh,
      wakhanHapcorrectTN.out.rephasedVcf,
      NbamCh,
      NbaiCh
    )
    haplotagTumor(
      reference,
      refIdxCh,
      wakhanHapcorrectTN.out.rephasedVcf,
      bamCh,
      baiCh
    )

    // Prepare default (maybe-empty) channels for conditional steps
    def severusSomaticVcfCh = Channel.empty()
    def severusFullOutputCh = Channel.empty()
    def wakhanDataOutputCh = Channel.empty()
    def wakhanFullOutputCh  = Channel.empty()
    // Every methylation file lands in methylation/, so they travel as one channel
    def methylationCh = Channel.empty()
    def deepSomCh = Channel.empty()

    // 6) Severus + 7) Wakhan CNA. Always run.
    severusTumorNormal(
      haplotagTumor.out.bam,
      haplotagTumor.out.bam_idx,
      haplotagNormal.out.bam,
      haplotagNormal.out.bam_idx,
      wakhanHapcorrectTN.out.rephasedVcf,
      vntrAnnotation
    )

    // keep the 6th input from wakhanHapcorrect
    wakhanCNATN(
      bamCh,
      baiCh,
      reference,
      wakhanHapcorrectTN.out.rephasedVcf,
      severusTumorNormal.out.severusSomaticVcf,
      wakhanHapcorrectTN.out.wakhanHPOutput
    )

    severusSomaticVcfCh = severusTumorNormal.out.severusSomaticVcf
    severusFullOutputCh = severusTumorNormal.out.severusFullOutput
    wakhanFullOutputCh  = wakhanCNATN.out.wakhanOutput
    wakhanDataOutputCh = wakhanHapcorrectTN.out.wakhanHPOutput

    // 8) Modkit pileups, DMR and stats (skip with --skip dmr)
    if (RUN_DMR) {
      modkitPileupByHaplotype(
      haplotagTumor.out.bam,
      haplotagTumor.out.bam_idx,
        reference,
        refIdxCh,
	cpgs
      )

      modkitPileupTotal(
      haplotagTumor.out.bam,
      haplotagTumor.out.bam_idx,
        reference,
        refIdxCh,
	cpgs
      )

      modkitDMR(
        modkitPileupByHaplotype.out.methylHp1,
        modkitPileupByHaplotype.out.methylHp1Idx,
        modkitPileupByHaplotype.out.methylHp2,
        modkitPileupByHaplotype.out.methylHp2Idx,
        reference,
        refIdxCh,
        cpgs
      )

      modkitStatsHP1(
        modkitPileupByHaplotype.out.methylHp1,
        modkitPileupByHaplotype.out.methylHp1Idx,
        cpgs
      )

      modkitStatsHP2(
        modkitPileupByHaplotype.out.methylHp2,
        modkitPileupByHaplotype.out.methylHp2Idx,
        cpgs
      )

      modkitStatsTotal(
        modkitPileupTotal.out.methylTotal,
        modkitPileupTotal.out.methylTotalIdx,
        cpgs
      )

      // The authoritative list of what gets published to methylation/
      methylationCh = modkitPileupByHaplotype.out.methylHp1
        .mix(modkitPileupByHaplotype.out.methylHp2,
             modkitPileupByHaplotype.out.methylHp1CpgIslands,
             modkitPileupByHaplotype.out.methylHp2CpgIslands,
             modkitPileupTotal.out.methylTotal,
             modkitPileupTotal.out.methylTotalCpgIslands,
             modkitDMR.out.dmrHp1Hp2,
             modkitStatsHP1.out.stats,
             modkitStatsHP2.out.stats,
             modkitStatsTotal.out.stats)
    }

    // 9) DeepSomatic (skip with --skip snv)
    if (RUN_SNV) {
      deepsomaticTumorNormal(
        bamCh,
        baiCh,
        NbamCh,
        NbaiCh,
        reference,
        refIdxCh
      )

      // Haplotype-assign the somatic SNVs, on the tumour haplotagging.
      // Takes the full ds.merged.vcf.gz: the script's --drop-non-pass does
      // the PASS filtering itself.
      phaseSomatic(
        deepsomaticTumorNormal.out.deepsomaticOutput,
        haplotagTumor.out.bam,
        haplotagTumor.out.bam_idx
      )

      // Both land in deepsomatic/, so they travel as one channel
      deepSomCh = deepsomaticTumorNormal.out.deepsomaticOutput
        .mix(phaseSomatic.out.phasedSomaticVcf)
    }

  emit:
    // phasing / hap-correction / haplotag
    phasedVcf              = phaseLongphase.out.phasedVcf
    rephasedVcf            = wakhanHapcorrectTN.out.rephasedVcf
    haplotaggedBam         = haplotagTumor.out.bam
    haplotaggedBamidx      = haplotagTumor.out.bam_idx
    haplotaggedBamN        = haplotagNormal.out.bam
    haplotaggedBamidxN     = haplotagNormal.out.bam_idx

    // SV/CNA
    severusFullOutput      = severusFullOutputCh
    wakhanFullOutput       = wakhanFullOutputCh
    wakhanDataOutput       = wakhanDataOutputCh

    // DeepSomatic
    deepsomaticOutput      = deepSomCh

    // Methylation
    methylationOut         = methylationCh
}

// ---------- entry workflow (publish/output) ----------
workflow {

  main:
    // Arg checks depend on alignment mode
    def missing = []
    if (!params.reference)    missing << '--reference'
    if (!params.vntr)         missing << '--vntr'
    if (!params.platform)     missing << '--platform (ont or pacbio)'
    if (RUN_DMR && !params.cpgs) missing << '--cpgs (required unless --skip dmr)'

    def alignTrue = params.aligned_input.toString().toLowerCase() == 'false'
    if (alignTrue) {
      if (!params.reads_tumor) missing << '--reads_tumor'
	  if (!params.reads_normal) missing << '--reads_normal'
	  
    } else {
      if (!params.aligned_tumor) missing << '--aligned_tumor'
      if (!params.aligned_tumor_bai) missing << '--aligned_tumor_bai'
      if (!params.aligned_normal) missing << '--aligned_normal'
      if (!params.aligned_normal_bai) missing << '--aligned_normal_bai'
    }
    if (missing) error "Missing required arguments: ${missing.join(', ')}"

    log.info "Skipped: ${params.skip ?: 'none'} | Pre-aligned input: ${params.aligned_input}"
    //Logged here, not with .view on the channels: .view prints as items flow
    //through, so those lines landed scattered through the run instead of up top.
    if (alignTrue) {
      log.info "Tumor reads: ${params.reads_tumor}"
      log.info "Normal reads: ${params.reads_normal}"
    } else {
      log.info "Tumor BAM: ${params.aligned_tumor}"
      log.info "Tumor BAI: ${params.aligned_tumor_bai}"
      log.info "Normal BAM: ${params.aligned_normal}"
      log.info "Normal BAI: ${params.aligned_normal_bai}"
    }

    // Provenance: what code, what settings, what containers. Written on
    // completion so a published result can always be traced back to a run.
    workflow.onComplete = {
      def stamp = new java.util.Date().format('yyyyMMdd_HHmmss')
      file("pipeline.manifest.${stamp}.json").text = groovy.json.JsonOutput.prettyPrint(
        groovy.json.JsonOutput.toJson([
          pipeline: [ repository : workflow.repository,
                      revision   : workflow.revision,
                      commitId   : workflow.commitId,
                      scriptId   : workflow.scriptId,
                      nextflow   : workflow.nextflow.version.toString() ],
          run     : [ runName    : workflow.runName,
                      sessionId  : workflow.sessionId.toString(),
                      start      : workflow.start.toString(),
                      complete   : workflow.complete.toString(),
                      duration   : workflow.duration.toString(),
                      success    : workflow.success,
                      resumed    : workflow.resume,
                      exitStatus : workflow.exitStatus,
                      commandLine: workflow.commandLine,
                      launchDir  : workflow.launchDir.toString(),
                      workDir    : workflow.workDir.toString() ],
          params  : params
        ]))
      log.info "Run manifest: pipeline.manifest.${stamp}.json"
    }

    
    // Build channels for whichever path we use
    readsT_ch = alignTrue
       ? Channel.fromPath(params.reads_tumor.split(" ").toList(), checkIfExists: true)
       : Channel.empty()
	
    readsN_ch = alignTrue
       ? Channel.fromPath(params.reads_normal.split(" ").toList(), checkIfExists: true)
       : Channel.empty()
    
    pre_bam_ch = !alignTrue ? Channel.fromPath(params.aligned_tumor, checkIfExists:true) : Channel.empty()
    pre_bai_ch = !alignTrue ? Channel.fromPath(params.aligned_tumor_bai, checkIfExists:true) : Channel.empty()
    pre_bamN_ch = !alignTrue ? Channel.fromPath(params.aligned_normal, checkIfExists:true) : Channel.empty()
    pre_baiN_ch = !alignTrue ? Channel.fromPath(params.aligned_normal_bai, checkIfExists:true) : Channel.empty()


    ref_ch    = Channel.fromPath(params.reference,    checkIfExists:true)
    vntr_ch   = Channel.fromPath(params.vntr,         checkIfExists:true)
    cpgs_ch   = params.cpgs ? Channel.fromPath(params.cpgs, checkIfExists:true)
                            : Channel.empty()

    out = tumorNormalOntWorkflow(
      readsT_ch, readsN_ch, pre_bam_ch, pre_bai_ch, pre_bamN_ch, pre_baiN_ch, ref_ch, vntr_ch, cpgs_ch
    )

    publish:
        phasedVcf              = out.phasedVcf
        rephasedVcf            = out.rephasedVcf
        haplotaggedBam         = out.haplotaggedBam
        haplotaggedBamidx      = out.haplotaggedBamidx
        haplotaggedBamN        = out.haplotaggedBamN
        haplotaggedBamidxN     = out.haplotaggedBamidxN
        severusFullOutput      = out.severusFullOutput
        wakhanFullOutput       = out.wakhanFullOutput
        wakhanDataOutput       = out.wakhanDataOutput
        deepsomaticOutput      = out.deepsomaticOutput
        methylationOut         = out.methylationOut
	
}
  output {
    phasedVcf              { path 'phased_vcf'   }
    rephasedVcf            { path 'rephased_vcf' }
    haplotaggedBam         { path 'haplotagged_bam/tumor' }
    haplotaggedBamidx      { path 'haplotagged_bam/tumor' }
    haplotaggedBamN        { path 'haplotagged_bam/normal' }
    haplotaggedBamidxN     { path 'haplotagged_bam/normal' }
    severusFullOutput      { path 'severus' }
    wakhanFullOutput       { path 'wakhan'  }
    wakhanDataOutput       { path 'wakhan'  }
    deepsomaticOutput      { path 'deepsomatic' }
    methylationOut         { path 'methylation' }
  }


