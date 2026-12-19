# Lumos: Long-Read Somatic Variant Calling

This Nextflow (v25.10.0) workflow implements a full long-read somatic variant analysis pipeline.  
It supports tumor–normal and tumor-only configurations, running on [Biowulf](https://hpc.nih.gov/) (Slurm scheduler).  

Both ONT and PacBio HiFi are supported from this branch, selected with
`--platform` (the `hifi` branch is superseded).

Currently, the pipeline includes the following steps:

- **Alignment** with minimap2  
- **Small variant calling** with Clair3  
- **Phasing** with longphase  
- **Somatic SV calling** with Severus  
- **Copy-number analysis (CNA)** with Wakhan  
- **Somatic SNV calling** with DeepSomatic  
- **Methylation analysis** with modkit  

---

## 🚀 Quickstart

### Tumor–Normal Run

```bash
module load nextflow/25.10.0
nextflow run tumorNormalONT.nf   --platform ont   --reads_tumor tumor.bam   --reads_normal normal.bam   --reference hg38.fasta   --vntr vntr.bed     --cpgs cpgs.bed
```

### Tumor-Only Run

```bash
module load nextflow/25.10.0
nextflow run tumorOnlyONT.nf   --platform ont   --reads_tumor tumor.bam   --reference hg38.fasta   --vntr vntr.bed   --sv_pon PoN_1000G_hg38.tsv.gz     --cpgs cpgs.bed
```

### PacBio HiFi

Add `--platform pacbio` to either command. Everything else is unchanged; the
file names still say `ONT` but both platforms run from these entry points.

```bash
nextflow run tumorOnlyONT.nf   --platform pacbio   --reads_tumor tumor.bam   --reference hg38.fasta   --vntr vntr.bed   --sv_pon PoN_1000G_hg38.tsv.gz     --cpgs cpgs.bed
```

> **Tip:** Always run inside an interactive session or with `sbatch` — **not** on the Biowulf head node.  

---

## 📥 Required Inputs

### Tumor–Normal Only

```
--reads_normal  Path to normal reads (unaligned bam)
--reads_tumor   Path to tumor reads (unaligned bam)
```

### Tumor-Only Only

```
--reads_tumor   Path to tumor reads (unaligned bam)
--sv_pon        Panel of Normals file (e.g. ./annot/PoN_1000G_hg38_extended.tsv.gz)
```

### For both modes

```
--reference     Reference FASTA  
--vntr          BED file of tandem repeats (must be ordered)(e.g. ./annot/human_GRCh38_no_alt_analysis_set.trf.bed)
--platform      Sequencing platform: `ont` or `pacbio`. No default - it selects
                the aligner preset, variant-caller models and modification codes,
                so a wrong value silently produces wrong results rather than an error.
--cpgs          CpG island BED file, required unless --skip dmr (e.g. ./annot/hg38_cpg_cleaned.bed)
```

### Pre-existing bam alignment, use:
```
--aligned_input true --aligned_tumor BAM --aligned_tumor_bai BAI [--aligned_normal BAM --aligned_normal_bai BAI]
```

instead of `--reads_normal` / `--reads_tumor`

---

## ⚙️ Optional Parameters

```
--skip         dmr          Skip methylation pileups, DMR and stats
               snv          Skip somatic SNV calling with DeepSomatic
               dmr,snv      Skip both
                            Default: nothing skipped. Alignment, small-variant
                            calling, phasing, haplotagging, SV and CNA always
                            run and cannot be skipped.
--genome_name  Sample       Sample name written into Clair3, Wakhan and
                            DeepSomatic output (default: Sample)
--contigs      chr1-22,chrX Contigs passed to Wakhan
--mod_codes                 modkit modification codes. Unset uses the
                            platform default: 'h,m' for ont, 'm' for pacbio,
                            since PacBio basecallers do not call 5hmC.
--clair3_model              Override the Clair3 model. Unset uses the model
                            bundled in the Clair3 image:
                            /opt/models/r1041_e82_400bps_sup_v520 for ont
                            (R10.4.1 E8.2, Dorado sup), /opt/models/hifi_revio
                            for pacbio.
```

`--platform` selects the minimap2 preset (`map-ont -k 17` / `map-hifi`), the
Clair3 platform, the longphase mode (`--ont` / `--pb`), the DeepSomatic
checkpoint and its variant-calling thresholds, and the modkit modification
codes.

> The cancer gene list used for Wakhan's plot annotation ships inside the
> Wakhan container (`mkolmogo/wakhan:0.5.0-bfd10f7`); the former `--cosmic`
> parameter has been removed.


---

## 📤 Outputs

Published under `lumos_out/` by default (change with `-output-dir XXX`, note the
single dash).

```
lumos_out/
├── phased_vcf/        Clair3 germline calls, phased by longphase
├── rephased_vcf/      Wakhan hapcorrect output, phase-corrected against coverage
├── haplotagged_bam/   Tumour BAM with HP tags from WhatsHap
│                      (tumour-normal splits this into tumor/ and normal/)
├── severus/           Somatic SV calls
├── wakhan/            Copy-number profiles, plots and per-chromosome data
├── deepsomatic/       Somatic SNV/indel calls (see below)
└── methylation/       See below
```

### DeepSomatic files

| File | What it is |
|---|---|
| `ds.merged.vcf.gz` | Every DeepSomatic record, ~12M per sample, of which ~90k are PASS |
| `ds.somatic_pass.phased.vcf.gz` | PASS records only, with each somatic SNV assigned to a haplotype |

The phased VCF is produced by `bin/phase_somatic_mutations.py`, which counts
HP-tagged reads over each site in the haplotagged BAM and adds `HP_ALT`,
`HP_COV` and `PHASE_STATUS` to INFO, rewriting `GT`/`PS` in the sample column
(`HP1` -> `1|0`, `HP2` -> `0|1`, `BOTH` -> `1|1`; anything else is left
unphased). It reads `ds.merged.vcf.gz` directly and does its own PASS filtering
via `--drop-non-pass`, so no filtering step sits between the two.

Indels are copied through unphased: ALT-read counting is only done for SNVs.

Skipped together with DeepSomatic under `--skip snv`.

### Methylation files

modkit is run three ways over the haplotagged BAM: once per haplotype and once
over all reads. Each pileup is also intersected with the CpG island BED.

| File | Contents |
|---|---|
| `methyl_hp1.bed.gz`, `methyl_hp2.bed.gz` | Per-CpG-site bedMethyl, one haplotype each. Genome-wide, ~400 MB per sample. |
| `methyl_total.bed.gz` | The same, pooled over all reads regardless of haplotype. |
| `methyl_hp1_cpg_islands.bed.gz`, `methyl_hp2_cpg_islands.bed.gz` | The per-haplotype pileups restricted to CpG islands and annotated with the island each site falls in. ~20 MB. |
| `methyl_total_cpg_islands.bed.gz` | The same for the pooled pileup. |
| `dmr_hp1_vs_hp2.bed.gz` | `modkit dmr pair`, HP1 against HP2, aggregated per CpG island. |
| `methyl_*.stats.tsv` | `modkit stats` per island, with `count`/`percent` columns **per modification code**. |

Two things worth knowing when reading these:

- **Modification codes are separate rows.** bedMethyl carries one row per site
  *per code* (`h` = 5hmC, `m` = 5mC on ONT). So 5mC-only fractions are
  computable, but a naive per-site read double-counts. The `.stats.tsv` files
  and columns 11–12 of `dmr_*.bed.gz` give the codes separately; the single
  fraction columns 13–14 of the DMR file are **5mC + 5hmC combined**.
- **The `_cpg_islands` files keep all bedMethyl columns**, with the four island
  columns appended by `bedtools intersect -wa -wb`. They are a *row* subset
  (islands only), not a column subset.
- **`.tbi` indexes are not published.** The genome-wide files are not randomly
  accessible as published; re-index locally with `tabix -p bed` if needed.

### Run reports

Written to the launch directory, timestamped so a `-resume` does not overwrite
the record of the original run:

```
pipeline.timeline.<stamp>.html   Per-task execution timeline
pipeline.report.<stamp>.html     Resource usage summary
pipeline.trace.<stamp>.txt       Per-task trace, including the container that
                                 ran and both requested and used resources
pipeline.manifest.<stamp>.json   Pipeline commit, full parameter set, command
                                 line and run metadata
```

The manifest is the file to keep alongside results: it records `commitId`, every
parameter, and whether the run was resumed.

---

## ⚠️ Notes & Caveats

- **Input reads:** Must be in unmapped BAM format.  
  - Multiple files can be passed as a space-separated string wrapped in single quotes:  
    `--reads_tumor 'BAM1 BAM2'`  
  - Wildcards are supported:  
    `--reads_tumor 'BAM_DIR/*bam'`
- **Multiple runs:** Each Nextflow run must be launched from a unique working directory.  
  Nextflow creates a `work/` folder and `.nextflow.log` inside the run directory.
- **Resuming after failure:** Use the `-resume` flag (note single dash).  
  The workflow will attempt to reuse existing results.  
  Resume must be launched from the *same* working directory.  
- **Output directory change** By default, final outputs will be available in `lumos_out` directory.
  You can change it by adding `-output-dir XXX` argument (note single dash)
- **Nextflow version** Note that the workflow has been tested with Nextflow v25.10.0,
  and may not run with other versions due to recent syntax changes.

---

## 🛠️ Debugging & Development Tips

- To run locally, comment out  
  ```groovy
  process.executor = 'slurm'
  ```  
  in `nextflow.config`.
- Job status looks like:  
  ```
  [11/4852c3] tumorOnlyOntWorkflow:alignMinimap2 (1) [ 0%] 0 of 1
  ```
  Outputs are in the corresponding working directory under `work/11/4852c3...`.
- Useful files inside a job’s work directory:
  - `.command.sh` → exact command executed  
  - `.command.out` → stdout  
  - `.command.err` → stderr  
- Each process runs inside a Singularity/Docker container.  
  Custom container build scripts are available in the `docker/` folder.  

---

## 📚 Learning Resources

- New to Nextflow? Start with the excellent tutorial:  
  👉 https://training.nextflow.io/
  

**Notes**
- **Tumor-only:** omit `--reads_normal`; provide `--sv_pon` for Severus.
- **Skipping stages:** SV (**Severus**) and CNA (**Wakhan**) always run, as do
  alignment, **Clair3**, phasing and haplotagging. `--skip dmr` drops the modkit
  stages; `--skip snv` drops **DeepSomatic**; `--skip dmr,snv` drops both. An
  unrecognised value is an error rather than a silent no-op.
- **Consistency:** tumor and normal BAMs are haplotagged by the same method to ensure consistent phasing.
