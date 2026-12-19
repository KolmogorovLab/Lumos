#!/usr/bin/env nextflow
nextflow.enable.dsl     = 2
//nextflow.preview.output = true   //uncomment for for 25.04.2


include { alignMinimap2; callClair3; phaseLongphase; deepsomaticTumorOnly; phaseSomatic;
          modkitDMR; modkitPileupByHaplotype; modkitPileupTotal;
          severusTumorOnly; haplotagWhatshap; wakhanCNA; wakhanHapcorrect } from "./processes/processes.nf"
include { modkitStats as modkitStatsHP1   } from "./processes/processes.nf"
include { modkitStats as modkitStatsHP2   } from "./processes/processes.nf"
include { modkitStats as modkitStatsTotal } from "./processes/processes.nf"
include { fastaIndex as fastaIndex } from "./processes/processes.nf"


// ---------- default user params ----------
params.reads_tumor = null
params.reference = null
params.vntr = null
params.sv_pon = null
params.clair3_model = null   // override the image's bundled model
params.cpgs = null

params.genome_name = 'Sample'   // names Wakhan output and the DeepSomatic samples

params.skip = null         // comma-separated stages to skip: dmr, snv.
                                 // SV and CNA always run.

params.contigs   = 'chr1-22,chrX'   // Wakhan --contigs
params.platform  = null     // REQUIRED: ont | pacbio
params.mod_codes = null     // modkit mod codes; unset = the platform's
                            // defaults, ont 'h,m' and pacbio 'm'

params.aligned_input = 'false'        // 'true' | 'false'
params.aligned_tumor = null
params.aligned_tumor_bai = null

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
workflow tumorOnlyOntWorkflow {

  take:
    reads_tumor               // (sample, fastq) tuples (used only if alignment == 'true')
    reference           // fasta
    alignedTumor       // BAM (used only if alignment == 'false')
    alignedTumorBai       // BAI (used only if alignment == 'false')
    vntrAnnotation
    svPanelOfNormals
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

    if (alignTrue) {
      // Align from reads
      alignMinimap2(reference, reads_tumor.collect())
      bamCh    = alignMinimap2.out.bam
      baiCh    = alignMinimap2.out.bam_idx
    }
    else {
      // Use pre-aligned BAM/BAI
      bamCh    = alignedTumor
      baiCh    = alignedTumorBai
    }

    // 2) Clair3 (requires BAM/BAI/REF/REF_IDX)
    callClair3(
      bamCh,
      baiCh,
      reference,
      refIdxCh
    )

    // 3) Longphase (requires BAM/BAI/REF/REF_IDX + VCF)
    phaseLongphase(
      bamCh,
      baiCh,
      reference,
      refIdxCh,
      callClair3.out.vcf
    )

    // 4) Wakhan hap-correct
    wakhanHapcorrect(
      bamCh,
      baiCh,
      reference,
      phaseLongphase.out.phasedVcf
    )

    // 5) Whatshap haplotag
    haplotagWhatshap(
      reference,
      refIdxCh,
      wakhanHapcorrect.out.rephasedVcf,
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
    severusTumorOnly(
      haplotagWhatshap.out.bam,
      haplotagWhatshap.out.bam_idx,
      wakhanHapcorrect.out.rephasedVcf,
      vntrAnnotation,
      svPanelOfNormals
    )

    // keep the 6th input from wakhanHapcorrect
    wakhanCNA(
      bamCh,
      baiCh,
      reference,
      wakhanHapcorrect.out.rephasedVcf,
      severusTumorOnly.out.severusSomaticVcf,
      wakhanHapcorrect.out.wakhanHPOutput
    )

    severusSomaticVcfCh = severusTumorOnly.out.severusSomaticVcf
    severusFullOutputCh = severusTumorOnly.out.severusFullOutput
    wakhanFullOutputCh  = wakhanCNA.out.wakhanOutput
    wakhanDataOutputCh = wakhanHapcorrect.out.wakhanHPOutput

    // 8) Modkit pileups, DMR and stats (skip with --skip dmr)
    if (RUN_DMR) {
      modkitPileupByHaplotype(
      haplotagWhatshap.out.bam,
      haplotagWhatshap.out.bam_idx,
        reference,
        refIdxCh,
	cpgs
      )

      modkitPileupTotal(
      haplotagWhatshap.out.bam,
      haplotagWhatshap.out.bam_idx,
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
      deepsomaticTumorOnly(
        bamCh,
        baiCh,
        reference,
        refIdxCh
      )

      // Haplotype-assign the somatic SNVs. Takes the full ds.merged.vcf.gz:
      // the script's --drop-non-pass does the PASS filtering itself.
      phaseSomatic(
        deepsomaticTumorOnly.out.deepsomaticOutput,
        haplotagWhatshap.out.bam,
        haplotagWhatshap.out.bam_idx
      )

      // Both land in deepsomatic/, so they travel as one channel
      deepSomCh = deepsomaticTumorOnly.out.deepsomaticOutput
        .mix(phaseSomatic.out.phasedSomaticVcf)
    }

  emit:
    // phasing / hap-correction / haplotag
    phasedVcf              = phaseLongphase.out.phasedVcf
    rephasedVcf            = wakhanHapcorrect.out.rephasedVcf
    haplotaggedBam         = haplotagWhatshap.out.bam
    haplotaggedBamidx      = haplotagWhatshap.out.bam_idx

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
    if (!params.sv_pon)       missing << '--sv_pon'
    if (!params.platform)     missing << '--platform (ont or pacbio)'
    if (RUN_DMR && !params.cpgs) missing << '--cpgs (required unless --skip dmr)'

    def alignTrue = params.aligned_input.toString().toLowerCase() == 'false'
    if (alignTrue) {
      if (!params.reads_tumor) missing << '--reads_tumor'
    } else {
      if (!params.aligned_tumor) missing << '--aligned_tumor'
      if (!params.aligned_tumor_bai) missing << '--aligned_tumor_bai'
    }
    if (missing) error "Missing required arguments: ${missing.join(', ')}"

    log.info "Skipped: ${params.skip ?: 'none'} | Pre-aligned input: ${params.aligned_input}"
    //Logged here, not with .view on the channels: .view prints as items flow
    //through, so those lines landed scattered through the run instead of up top.
    if (alignTrue) {
      log.info "Input reads: ${params.reads_tumor}"
    } else {
      log.info "Tumor BAM: ${params.aligned_tumor}"
      log.info "Tumor BAI: ${params.aligned_tumor_bai}"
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
    reads_ch = alignTrue
       ? Channel.fromPath(params.reads_tumor.split(" ").toList(), checkIfExists: true)
       : Channel.empty()
    
    pre_bam_ch = !alignTrue ? Channel.fromPath(params.aligned_tumor, checkIfExists:true) : Channel.empty()
    pre_bai_ch = !alignTrue ? Channel.fromPath(params.aligned_tumor_bai, checkIfExists:true) : Channel.empty()

    ref_ch    = Channel.fromPath(params.reference,    checkIfExists:true)
    vntr_ch   = Channel.fromPath(params.vntr,         checkIfExists:true)
    svpon_ch  = Channel.fromPath(params.sv_pon,       checkIfExists:true)
    cpgs_ch   = params.cpgs ? Channel.fromPath(params.cpgs, checkIfExists:true)
                            : Channel.empty()

    out = tumorOnlyOntWorkflow(
      reads_ch, ref_ch, pre_bam_ch, pre_bai_ch, vntr_ch, svpon_ch, cpgs_ch
    )

    publish:
        phasedVcf              = out.phasedVcf
        rephasedVcf            = out.rephasedVcf
        haplotaggedBam         = out.haplotaggedBam
        haplotaggedBamidx      = out.haplotaggedBamidx
        severusFullOutput      = out.severusFullOutput
        wakhanFullOutput       = out.wakhanFullOutput
        wakhanDataOutput       = out.wakhanDataOutput
        deepsomaticOutput      = out.deepsomaticOutput
        methylationOut         = out.methylationOut
	
}
  output {
    phasedVcf              { path 'phased_vcf'   }
    rephasedVcf            { path 'rephased_vcf' }
    haplotaggedBam         { path 'haplotagged_bam' }
    haplotaggedBamidx      { path 'haplotagged_bam' }
    severusFullOutput      { path 'severus' }
    wakhanFullOutput       { path 'wakhan'  }
    wakhanDataOutput       { path 'wakhan'  }
    deepsomaticOutput      { path 'deepsomatic' }
    methylationOut         { path 'methylation' }
  }


