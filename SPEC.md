# ICONICC → Nextflow Port: Technical Spec

Status: design/planning notes, no code written yet. Written to hand off into a fresh
coding session. Everything below was verified against the actual WDL source, the actual
R scripts, and the actual nf-core/sarek source (not just docs) unless explicitly flagged
as unverified.

## 1. Background

ICONICC ("HapCNA" — the actual Cromwell workflow name) is a tumor/normal paired WGS
pipeline doing germline joint-genotyping followed by a bespoke haplotype-based allelic
copy-number (CNV) analysis. Current implementation:

- Repo: `break-through-cancer/btc-wdl-pipelines`, branch `iconicc`
- Main workflow: `ICONICC_paired.3.wdl` (workflow name `HapCNA`)
- Task libraries: `ICON_Tasks.2.wdl` (16 tasks), `JointGeno_Tasks.1.wdl` (19 tasks)
- Cirro wiring: `cirro/{process-form.json, process-input.json, preprocess.py,
  process-compute.config, process-output.json}` on the same branch
- Runs on Cromwell/AWS via Cirro, in project `BTC-GBM-Production`
  (`e4f45b6a-e2b0-4ddb-a1d5-b276c414af05`)

Trigger for this spec: a real run (`ab0cbb5c-9961-4345-882b-77e663808970`, "ICONICC test
on P3 S1.L2 recalibrated crams") failed with
`java.nio.file.ProviderNotFoundException: Provider "s3" not found` inside
`HaplotypeCaller`/`CollectReadCounts` — root cause was Cromwell's AWS backend silently
skipping localization for files that live in the execution's own scratch bucket
(`CramToBamTask`'s output), then GATK trying to read the resulting `s3://...` path
directly, which vanilla GATK 4.2.0.0 can't do (no S3 NIO provider, only GCS). That
investigation is what prompted evaluating a Nextflow port instead of patching the WDL.

## 2. Architecture Decision: Two Pipelines, Not One

**Pipeline A — unchanged, already exists.** `sarek_align`
(`process-nf-core-sarek-align-3-2` in Cirro's `nf-core/sarek_align/3.2/`) runs nf-core/sarek
through alignment/BQSR. Stays exactly as-is; not part of this port. Its
`preprocessing/recalibrated/<sample>/<sample>.recal.cram` (+`.crai`) output is this port's
input. Reason to keep it separate: the recalibrated CRAM has independent reuse value
outside ICONICC (other analyses want it too), so it earns its own Cirro process.

**Pipeline B — new, this port.** Bundles three logical stages into one Nextflow pipeline,
because none of their intermediate artifacts (a per-sample GVCF, a per-pair joint VCF)
have standalone reuse value outside this one analysis — there's no reason to force a user
to manually chain three separate Cirro dataset launches for what is really one workflow:

1. Per-sample germline calling (Parabricks HaplotypeCaller, GPU) — replaces
   `CramToBamTask` + `HaplotypeCaller` + `MergeVCFs` + `GenerateSampleMapFile` from
   `ICON_Tasks.2.wdl`.
2. Joint genotyping + VQSR (reuse sarek's `BAM_JOINT_CALLING_GERMLINE_GATK` subworkflow
   directly, imported as a subworkflow — NOT via sarek's top-level `tools`/`joint_germline`
   CLI params, see §5) — replaces all 19 tasks in `JointGeno_Tasks.1.wdl`.
3. The bespoke CNV/allelic-analysis core — hand-ported from `ICON_Tasks.2.wdl`'s
   remaining 12 tasks, see §4.

Even though these three stages are bundled behind one Cirro launch, **write them as two
internal Nextflow subworkflows** (calling+joint-genotyping, and CNV) rather than one flat
script — this keeps the CNV logic independently testable (feed it a known-good VCF
without re-running GPU calling) and lets `-resume` skip the expensive front end if only
the CNV/R tail needs a fix.

Mixed GPU (stage 1) + CPU (stages 2-3) processes in one Nextflow pipeline is normal and
already has precedent in this org: see `btc-wdl-pipelines`'s sibling repo
`Cirro-pipelines` branch `feature/sarek-parabricks-gpu`, commit `7da9376`, which added
`accelerator` overrides to `sarek_align`/`sarek_call_variants`'s
`process-compute.config` to force GPU requests unconditionally (Cirro can't pass
`-profile gpu` conditionally per run).

## 3. Cirro-facing scope for v1: keep it minimal

Confirmed with the dev: the *current* ICONICC Cirro form only exposes `input_type`,
`participant_id`, `tumor_sample_id`/`normal_sample_id`, the BAM/BAI file pickers, and
`sample_sex`. None of the GATK/VQSR internals below are user-adjustable today, and most
optional WDL params are never touched. **Do not build a richer configuration UI for v1.**
Reproduce the current fixed behavior behind an equally thin form; pin everything else in
code (compute-config `ext.args` overrides), not exposed params. Contamination filtering
(`-contamination`, defaults to `0` in the WDL, never exposed via Cirro, no known issues)
is explicitly out of scope — don't try to replicate it.

## 4. The CNV Core — what actually gets hand-ported

From `ICON_Tasks.2.wdl`, these 12 tasks are ICONICC-unique and have no sarek/nf-core
equivalent. This is the real porting work:

`PreprocessIntervals`, `CollectReadCounts` (×2, tumor+normal), `Filter`, `iter_isec`,
`hetvarFilter`, `eagle_phasing`, `index`, `query`, `ac_calc_agg`/`ac_calc_noagg`,
`tangent_XY`, `segment`.

### 4.1 The actual science (verified against the real R scripts, not just the WDL)

Pulled and read the live scripts from `s3://btc-refdata/iconicc/`:
`reference-genome-AC_calc_20231228.R` (`ac_rscript`), `20250409_wdlTangent.R`
(`tangent_rscript`), `20250318_wdlSegment.R` (`segment_rscript`).

This is a genuine haplotype-based allelic copy-number method (matches the workflow's own
name, "HapCNA"), not boilerplate GATK usage:

- **Genotype/phasing comes from the *normal*; allele depth comes from the *tumor*,
  recombined at the same coordinates.** In `ac_calc.R`:
  ```r
  read_data(phased_GT_directory, normal_prefix, ".phasedGT.%s.1.txt", ...)   # NORMAL
  read_data(allelic_depths_directory, tumor_prefix,  ".AD.%s.txt", ...)      # TUMOR
  ```
  `eagle_phasing` phases germline-heterozygous sites (against the normal) using the
  1000G reference panel; `ac_calc.R` then measures allelic imbalance in the *tumor's*
  reads at those same phased positions.
- **Depth-based copy ratio (`tangent_XY`) normalizes the tumor against an external
  panel of normals (PoN)**, not this patient's own matched normal — `tangent.R` only
  takes `--pon` and `--tumor_cts`; the patient's own normal never enters the depth-ratio
  calculation at all. Two different data sources for two different signals, deliberately
  kept separate.

### 4.2 Known bug to fix during the port, not blindly replicate

`hetvarFilter`'s bcftools expression uses **positional** VCF-column indexing:
`GT[1]="het" & FORMAT/AD[1:0]>=5 & FORMAT/AD[1:1]>=5` (task comment: "assumes the first
sample is germline"). This only works because `GenerateSampleMapFile` happens to write
`[normal, tumor]` in that order today, and GATK's GenomicsDB/joint-genotyping sample
order is not a guaranteed contract. `ac_calc.R` itself is robust (matches samples **by
name** via `tumor_prefix`/`normal_prefix`), so only this one upstream selection step is
fragile.

**Fix in the port**: immediately after the joint-calling stage hands off its VCF, run
`bcftools view -s normal_sample_id,tumor_sample_id` — this both subsets to this patient's
pair (see §5, sarek's joint-calling is cohort-wide, not pairwise) and pins the column
order `hetvarFilter` needs, in one step. Do this before any other CNV-half processing.

**Verified against two real Cirro runs**: the joint VCF's actual `#CHROM` sample columns
are not the bare `normal_sample_id`/`tumor_sample_id`. `parabricks_bqsr` embeds each
CRAM's read group as `SM:${patient}_${sample}`, which GenomicsDBImport/GenotypeGVCFs carry
straight through — but the `patient` value used at alignment time is a separate, earlier
input than whatever Cirro's own project metadata later records as that sample's patient,
and the two are not guaranteed to agree (one real run embedded `<patient>_<sample>`;
another, where the alignment samplesheet's `patient` column was left blank, embedded
`<sample>_<sample>`). Rather than reconstruct the embedded name from samplesheet metadata,
`SUBSET_PAIR_VCF` resolves it from the VCF itself — exact match, or a `_<id>` suffix —
and hard-errors on anything but exactly one match per side.

**Follow-up, confirmed shipped (2026-10-23)**: `SUBSET_PAIR_VCF` landed as planned, emitting
`[normal, tumor]` column order via `bcftools view -s`. But `HETVAR_FILTER` itself was never
updated off its original `GT[1]`/`FORMAT/AD[1:*]` indexing — which, against `[normal,
tumor]` order, means index 1 is the *tumor* sample, not the normal one. The exact fragility
this section called out, reintroduced one step later. Caught by comparing a completed WDL
run against an NF run on the same input/samplesheet: chr10 (a classic GBM LOH chromosome)
showed a 9.6x gap in post-`HETVAR_FILTER` het-site counts between the two pipelines, traced
stage-by-stage back from `segment.R`'s output through `HaplotypeCaller` (identical calls),
VQSR/`Filter` (identical), and `ITER_ISEC` (comparable) to isolate `HETVAR_FILTER` as the
actual divergence point — filtering on tumor heterozygosity discards exactly the
germline-het, tumor-LOH sites allelic-ratio CNV detection depends on. Fixed by having
`HETVAR_FILTER` resolve the normal sample's column position from each VCF's own header at
runtime (`bcftools query -l`, matched by the same resolved name `SUBSET_PAIR_VCF` exports),
rather than trusting any particular column order to hold.

## 5. Joint genotyping — reuse sarek's subworkflow directly, not the top-level pipeline

`nf-core/sarek`'s `subworkflows/local/bam_joint_calling_germline_gatk/main.nf`
(`BAM_JOINT_CALLING_GERMLINE_GATK`) is structurally identical to
`JointGeno_Tasks.1.wdl`: `GenomicsDBImport → GenotypeGVCFs → BCFTOOLS_SORT/merge →
VariantRecalibrator(SNP+INDEL) → ApplyVQSR(SNP then INDEL, chained)`. Import it directly
as a subworkflow.

**Do not go through sarek's packaged `sarek_call_variants` Cirro process / top-level
`tools`+`joint_germline` params for this**, for two reasons:
1. Its `tools=parabricks_haplotypecaller` path has **no `joint_germline` branch wired up
   at all** in `BAM_VARIANT_CALLING_GERMLINE_ALL` (verified in source) — selecting
   Parabricks there silently gives you two independent per-sample VCFs, never the joint
   VCF this pipeline needs.
2. Sarek's joint-germline mode genotypes the **whole cohort together**, not
   pairwise-per-patient like ICONICC does today. Feed it just the one patient's two
   samples per pipeline run to match today's execution granularity (don't batch across
   patients).

**Correct wiring for this port**: call `PARABRICKS_HAPLOTYPECALLER` (from
`nf-core/modules`, `ext.args` including `--gvcf`) directly per sample, feeding it
`sarek_align`'s `recal.cram` — Parabricks' `--in-bam` accepts CRAM directly per NVIDIA's
own docs ("takes an aligned BAM/CRAM file"), so no `CramToBamTask` equivalent is needed
at all. Feed both resulting GVCFs into `BAM_JOINT_CALLING_GERMLINE_GATK` imported
directly.

Reference resource files needed for VQSR — already known-good S3 paths, reuse as-is
(from the current `cirro/process-input.json`):
```
ref_fasta / ref_fasta_index / ref_dict     s3://broad-references/hg38/v0/Homo_sapiens_assembly38.*
dbsnp_vcf(+idx)                             s3://broad-references/hg38/v0/Homo_sapiens_assembly38.dbsnp138.vcf(.idx)
hapmap_resource_vcf(+idx)                   s3://broad-references/hg38/v0/hapmap_3.3.hg38.vcf.gz(.tbi)
omni_resource_vcf(+idx)                     s3://broad-references/hg38/v0/1000G_omni2.5.hg38.vcf.gz(.tbi)
one_thousand_genomes_resource_vcf(+idx)     s3://broad-references/hg38/v0/1000G_phase1.snps.high_confidence.hg38.vcf.gz(.tbi)
mills_resource_vcf(+idx)                    s3://broad-references/hg38/v0/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz(.tbi)
axiomPoly_resource_vcf(+idx)                s3://broad-references/hg38/v0/Axiom_Exome_Plus.genotypes.all_populations.poly.hg38.vcf.gz(.tbi)
```

### 5.1 GATK/VQSR fixed-value overrides needed (per §3, pin these in code, don't expose)

ICONICC's actual defaults (`ICONICC_paired.3.wdl` input block) vs sarek's hardcoded
`conf/modules/joint_germline.config` values:

| Param | ICONICC default | Sarek hardcoded | Action |
|---|---|---|---|
| SNP truth-sensitivity filter level | `99.7` | `99.9` | Override via `ext.args` on `GATK4_APPLYVQSR_SNP` |
| INDEL truth-sensitivity filter level | `99.0` | `99.9` | Override via `ext.args` on `GATK4_APPLYVQSR_INDEL` |
| SNP VQSR annotations | `QD, MQRankSum, ReadPosRankSum, FS, MQ, SOR, DP` (7) | `QD, MQ, MQRankSum, ReadPosRankSum, FS, SOR` (missing `DP`) | Override `ext.args` on `VARIANTRECALIBRATOR_SNP` to add `-an DP` |
| INDEL VQSR annotations | `FS, ReadPosRankSum, MQRankSum, QD, SOR, DP` | same 6, different order | No action — sets match |
| `ExcessHet` hard-filter (54.69) | present (`HardFilterAndMakeSitesOnlyVcf`) | step doesn't exist in sarek | No equivalent at all — decide whether to add a standalone `VariantFiltration` step or drop it (needs a call: is 54.69 a deliberately-tuned value or an inherited Broad-template default nobody revisited?) |
| `use_gnarly_genotyper` | defaults `false` | N/A, not implemented in sarek | Moot at ICONICC's actual default |
| `use_allele_specific_annotations` | defaults `false` | N/A, sarek's VQSR args are fixed non-AS | Moot at ICONICC's actual default |
| Tranche value lists | explicit custom lists | none passed, GATK tool built-in default applies | **Now verified** (§12.3): use ICONICC's exact literal lists, not sarek's tool-default behavior |

Override mechanism: `process { withName: 'VARIANTRECALIBRATOR_SNP' { ext.args = '...' } }`
in this pipeline's own compute config — same override pattern already proven for the
Parabricks GPU work (commit `7da9376` above).

**Resolved (confirmed with the dev)**: `99.7`/`99.0`/the `DP` annotation/`54.69` were
deliberately tuned for this assay, not inherited defaults. Replicate all of them exactly —
override `ext.args` on `VARIANTRECALIBRATOR_SNP`/`_INDEL` and `GATK4_APPLYVQSR_SNP`/`_INDEL`
as specified above, and add the `ExcessHet` hard filter (see below) rather than dropping it.

**`ExcessHet` hard filter — resolved**: add it as a standalone step. Sarek's
`BAM_JOINT_CALLING_GERMLINE_GATK` has no equivalent, so insert a `GATK4_VARIANTFILTRATION`
process (filter expression `ExcessHet > 54.69`, matching `HardFilterAndMakeSitesOnlyVcf`)
between `GenotypeGVCFs`/merge and `VariantRecalibrator`, in the same place the WDL runs it.

### 5.2 HaplotypeCaller: Parabricks vs GATK4 — verified against the full NVIDIA option reference

Full options pulled directly from
`https://docs.nvidia.com/clara/parabricks/tool-reference/tools/haplotypecaller`
(rendered page, not the doc-search summaries, which were unreliable/inconsistent across
several attempts — always re-verify against the live page if this matters later).

| ICONICC flag | Parabricks equivalent | Verdict |
|---|---|---|
| `-ERC GVCF` (`make_gvcf`) | `--gvcf` | Matches |
| `-GQB 10 -GQB 20 ... -GQB 90` | `-GQB` / `--gvcf-gq-bands` — "Exclusive upper bounds for reference confidence GQ bands... in increasing order" | Matches exactly, same flag name |
| `-G StandardAnnotation -G StandardHCAnnotation -G AS_StandardAnnotation` | `-G` / `--annotation-group` — "supported annotation groups are StandardAnnotation, StandardHCAnnotation, and AS_StandardAnnotation" | **Matches exactly**, same three group names |
| `-bamout` (`make_bamout`, defaults `false`) | `--htvc-bam-output` | Matches (different name, same function); moot anyway since default is off |
| `-contamination` | Not present anywhere in the full ~40-flag reference | No equivalent — explicitly out of scope per §3 |

Net: 4 of 5 match directly; the one gap is the one already agreed to not worry about.

**Known accuracy caveat** (NVIDIA's own "Source of Mismatches" docs, quoted in full):
Parabricks is *concordant*, not bit-identical, with GATK4, for four specific reasons —
separate RNG streams (parallelism), Java `Math.log10()` vs C++ `cmath` `log10` giving
different haplotype-penalty scores (can select different haplotypes, not just round
differently), AVX/SIMD floating-point differences vs GPU kernels, and (in Parabricks'
favor) deterministic hash-iteration order vs GATK's Java `HashMap` non-determinism. Worth
knowing before claiming bit-for-bit reproducibility with historical WDL runs.

## 6. Data-flow contract (the actual interface boundary)

Traced directly from `ICONICC_paired.3.wdl` lines 655-660 — this is the *entire*
dependency surface between joint-genotyping and the CNV half:
```
File output_vcf_file       = select_first([FinalGatherVcf.output_vcf, ApplyRecalibration.recalibrated_vcf])
File output_vcf_index_file = select_first([FinalGatherVcf.output_vcf_index, ApplyRecalibration.recalibrated_vcf_index])
```
Consumed purely via `bcftools filter`/`bcftools isec` downstream.

Full input set for the new pipeline (Pipeline B, §2):
```
from sarek_align:   <normal_sample>.recal.cram + .crai
                     <tumor_sample>.recal.cram + .crai
generated in-pipeline: joint-genotyped, VQSR-filtered VCF + .tbi (§5)
static, unchanged:  tumor_sample_id, normal_sample_id, participant_id, sample_sex,
                     ref_dir1000G      s3://btc-refdata/iconicc/reference-genome-1000G.tar
                     geneticMap        s3://btc-refdata/iconicc/reference-genome-genetic_map_hg38_withX.txt.gz
                     haplotype_database s3://btc-refdata/iconicc/Homo_sapiens_assembly38.haplotype_database.txt
                     pon               s3://btc-refdata/iconicc/BTC_pon.rds
                     ref_clinical      s3://btc-refdata/iconicc/reference_clinical.txt
                     cohort_clinical   s3://btc-refdata/iconicc/btc_clinical.txt
                     ac_rscript        s3://btc-refdata/iconicc/reference-genome-AC_calc_20231228.R
                     tangent_rscript   s3://btc-refdata/iconicc/20250409_wdlTangent.R
                     segment_rscript   s3://btc-refdata/iconicc/20250318_wdlSegment.R
```

Final outputs (from `ICONICC_paired.3.wdl`'s own `output{}` block, carry over unchanged):
`read_depth`, `seg_file`, `ac_cts`, `segment_plots`, `segment_cts`.

**Post-Phase-3 addition, beyond WDL parity**: each sample's indexed germline GVCF (from
`INDEX_GVCF`) is also published. The original WDL never published per-sample GVCFs at
all, so this isn't restoring prior behavior — it's a deliberate new output, since
`PARABRICKS_HAPLOTYPECALLER` already runs in standard `--gvcf` mode (same GQ confidence
bands and GATK annotation groups any GATK joint-genotyping pipeline expects) and the
GVCF was otherwise only ever a discarded intermediate. Published from `INDEX_GVCF`, not
`PARABRICKS_HAPLOTYPECALLER` directly, since `INDEX_GVCF` re-emits the GVCF alongside its
own freshly-built `.tbi` — publishing from the earlier process too would copy the
identical file into `results/` twice under two different directory names.

## 7. Container/version notes — resolved

- Existing WDL mixes GATK **4.2.0.0** (`CramToBamTask` only, via `gitc_docker`) and
  **4.2.6.1** (everywhere else). `CramToBamTask` itself is moot (replaced by Parabricks,
  §5.2). **Resolved**: standardize the CNV-half's own `gatk`-based tasks
  (`PreprocessIntervals`, `CollectReadCounts`) on **GATK 4.2.6.1**, matching the majority
  of existing tasks — one pinned version across the whole CNV half.
- CNV R tasks currently run on `wchukwu/r-docker:latest` — an **unpinned tag**.
  **Resolved**: build a fresh, versioned Dockerfile for the port rather than reverse-pinning
  the existing image. Identify the actual R packages the three scripts (`ac_calc.R`,
  `tangent.R`, `segment.R`) import, pin explicit versions (CRAN/Bioconductor snapshot or
  renv lockfile), and build+tag it as part of this repo rather than depending on an
  external, unversioned image.

## 8. Things explicitly deferred / not needed for v1

- Fingerprinting (`SelectFingerprintSiteVariants`, `CrossCheckFingerprint`,
  `GatherPicardMetrics`, `GetFingerprintingIntervalIndices`) and Picard variant-calling
  metrics (`CollectVariantCallingMetrics`, `GatherVariantCallingMetrics`) have **no sarek
  equivalent at all**. Nf-core/modules has ready-made wrappers for two related pieces if
  ever needed later — `gatk4/selectvariants` and `picard/collectvariantcallingmetrics`
  (both near-drop-in, confirmed against their actual `main.nf` source) — but there's no
  `accumulatevariantcallingmetrics`/gather equivalent; that one's a short custom process
  if ever needed. Not required unless sample-swap detection or these specific QC metrics
  turn out to be load-bearing for validation sign-off.
- `GnarlyGenotyper` and the scattered/model-based SNP VQSR path
  (`SNPsVariantRecalibratorCreateModel`, `GatherTranches`) — moot, ICONICC defaults both
  off (`use_gnarly_genotyper = false`).
- A full task-by-task mapping TSV (all 23 generic tasks from both WDL files → sarek
  module/subworkflow, with notes) already exists at
  `/Users/DLT/Downloads/iconicc_sarek_task_mapping.tsv` — reference it directly rather
  than re-deriving.

## 9. Rough sizing

Full 1:1 hand-port of both WDL files: large — ~34 tasks including several
mutually-exclusive branch-pairs (Gnarly vs GenotypeGVCFs, scattered-model vs classic SNP
VQSR, scattered vs solo fingerprinting) each needing separate implementation and
validation in Nextflow's channel-branching idioms.

This architecture (two pipelines, reuse sarek wherever possible): meaningfully smaller —
the ~19-task `JointGeno_Tasks.1.wdl` and 4 generic `ICON_Tasks.2.wdl` tasks are replaced
by importing existing, already-tested sarek modules/subworkflows. Actual new authoring is
concentrated in: the `PARABRICKS_HAPLOTYPECALLER` wiring (small), the VQSR `ext.args`
overrides from §5.1 (small, config-only), and the 12-task CNV core from §4 (the real
work — genuine science, not boilerplate, needs careful validation against existing WDL
run outputs before trusting it).

## 10. Suggested validation order

1. Stand up the CNV-half subworkflow (§4) first, in isolation, fed with an **existing**
   completed WDL run's `output_vcf_file`/CRAMs — de-risks the CNV port without also
   debugging a new GPU-calling front end at the same time.
2. Stand up calling+joint-genotyping (§5) separately, validate its output VCF against a
   known-good existing WDL joint VCF (sample presence/order via `bcftools query -l`,
   general concordance).
3. Wire the two together, confirm the `bcftools view -s normal,tumor` reorder step (§4.2)
   produces the same column order the CNV half expects.
4. Full end-to-end run against a real patient pair, compare final CNV segment/allelic-count
   outputs against the existing WDL pipeline's outputs for the same patient.

## 11. Samplesheet-based input & multi-pair support (post-Phase-1 revision)

Phase 1 shipped `main.nf` taking one tumor/normal pair via ten flat `--param` flags
(§ commit history, not this doc — see `docs/superpowers/plans/2026-09-17-cnv-core-subworkflow.md`).
This section replaces that with a samplesheet, adds support for multiple pairs per run, and
adds real compute dedup when the same normal is reused across several tumors (e.g. one
patient's PBMC germline vs. several tumor samples) — confirmed with the dev as a real
requirement, not just a metadata convenience.

### 11.1 Why sample-level, not pair-level

Modeled directly on nf-core/sarek's own samplesheet convention
(`assets/schema_input.json`, `assets/samplesheet.csv` in the vendored sarek source under
`reference/sarek/` — not part of this repo, pulled for reference during Phase 1). Sarek's
sheet is **one row per sample** (patient/sample/sex/status + file), not one row per pair —
pairing is derived downstream via a `.cross()` on `patient` between samples with
`status: 0` (normal) and `status: 1` (tumor) (`workflows/sarek.nf:360-375` in the vendored
copy). For a patient with one normal and N tumors, this produces exactly N pairs, each
naturally reusing the same normal — the comment in sarek's own source literally reads
`// Use cross to combine normal with all tumor samples, i.e. multi tumor samples from
recurrences`. This is the same scenario the dev asked about (one PBMC germline vs. several
tumors), so the pattern transfers directly rather than needing to be invented.

Pairing this way also isn't a new convention for this project specifically: the *original*
WDL pipeline's own Cirro `preprocess.py` (`reference/btc-wdl-pipelines/cirro/preprocess.py`,
`yield_single_inputs()`) already derived `participant_id = f"{tumor_sample_id}_vs_
{normal_sample_id}"` when auto-pairing multiple tumor/normal files from one dataset
selection. Sarek's `meta.id = "${tumor.sample}_vs_${normal.sample}"` is the identical
convention. Adopting it here converges on something that already existed in two independent
places, rather than introducing a third naming scheme.

**Validation**: mirror sarek's own guard — a patient with more than one `status: 0` row is
a hard error (`workflows/sarek.nf` calls this out explicitly: "has more than one sample with
normal status"). Supporting multiple normals per patient was not requested and would make
"which normal pairs with which tumor" ambiguous; out of scope. Also carry over the original
WDL Cirro `preprocess.py`'s own check (`yield_single_inputs()`): a tumor whose `sex` doesn't
match its patient's normal is a hard error, not a silent skip as the WDL version did — a
mismatch indicates a sample mix-up, and failing loudly is more appropriate for a
samplesheet a human curated directly than for a preprocessing script auto-pairing files.

### 11.2 Samplesheet schema

CSV, one row per sample:

```
patient,sample,sex,status,cram,crai
PT01,PT01_normal,female,0,s3://.../PT01_normal.recal.cram,s3://.../PT01_normal.recal.cram.crai
PT01,PT01_tumor_A,female,1,s3://.../PT01_tumor_A.recal.cram,s3://.../PT01_tumor_A.recal.cram.crai
PT01,PT01_tumor_B,female,1,s3://.../PT01_tumor_B.recal.cram,s3://.../PT01_tumor_B.recal.cram.crai
```

**Corrected** (`joint_vcf`/`joint_vcf_index` removed): a stale assumption carried over from an
earlier design, caught while reworking the Cirro launch mechanism (§13.2). `main.nf:133` shows
the pipeline computes `joint_vcf_ch` itself from `JOINT_GENOTYPING.out.joint_vcf` — nothing in
`validateSamplesheetRow` (`subworkflows/local/samplesheet_to_pairs/main.nf`) reads a `joint_vcf`
column, and neither `assets/samplesheet.csv` nor the README's schema table ever had one. The six
columns below are the actual, current contract.

- `patient`, `sample`, `sex` (`male`/`female`, matching the WDL's existing convention —
  not sarek's `XX`/`XY`, to avoid a needless translation layer downstream in the R scripts,
  which already expect `male`/`female`), `status` (`0`=normal, `1`=tumor): required on every
  row, sarek-identical semantics.
- `cram`/`crai`: required on every row, **or `bam`/`bai` as aliases** — exactly one pair, not
  both (`validateSamplesheetRow` in `subworkflows/local/samplesheet_to_pairs/main.nf` falls
  back to `row.bam`/`row.bai` when `row.cram`/`row.crai` is empty). The `sarek_align` output
  this pipeline has always consumed is CRAM (SPEC.md §1, §5); the `bam`/`bai` alias exists
  for the Cirro launch form (§13.2), whose auto-populate-from-folder feature only pairs a
  data file with its index for the literal column-name pairs `bam`/`bai` and `cram`/`crai` —
  a single column accepting either format broke that auto-pairing, confirmed against the real
  form. **Column names are a convention, not a format check** once a path reaches this far:
  the samplesheet parser only verifies the path is non-empty, and every consumer downstream
  (`GATK -I`/`--read-index`, Parabricks' `--in-bam`) detects BAM vs. CRAM from the file's
  own header, not its name or extension — confirmed directly in the code
  (`modules/local/collect_read_counts.nf`, `modules/nf-core/parabricks/haplotypecaller/main.nf`)
  and by an offline `nf-test` (`tests/subworkflows/samplesheet_to_pairs.nf.test`) exercising
  the `bam`/`bai` alias end-to-end through `SAMPLESHEET_TO_PAIRS`. **Not yet confirmed by an
  actual Cirro-launched run**: a live run was in flight using the single-column design at the
  time of this rewrite; the `bam`/`bai`-column-split form itself hasn't had its own live test.

Schema validation (**resolved**): hand-rolled Groovy inside the `SAMPLESHEET_TO_PAIRS`
subworkflow (`subworkflows/local/samplesheet_to_pairs/main.nf`), not a JSON-Schema file.
The sheet is read with plain `.splitCsv(header: true)` and each row passes through a
`validateSamplesheetRow()` helper that hard-errors, naming the offending row, on a missing
`patient`/`sample`/`cram`/`crai`, a `sex` outside `male`/`female`, or a `status` outside
`0`/`1`. The pair-level checks
(>1 normal per patient, a tumor with no matching normal, tumor/normal sex mismatch, and a
samplesheet yielding zero pairs at all) live in the same file. Sarek's
`assets/schema_input.json` + `nextflow_schema.json` + nf-schema route was considered and
deliberately not taken: this org's other Nextflow/Cirro pipelines are hand-rolled rather
than nf-core-template based, so matching that convention avoids introducing an nf-schema
dependency and a second place where the schema is defined. Neither
`assets/schema_input.json` nor `nextflow_schema.json` exists in this repo, by design.

### 11.3 Pairing and dedup architecture

`main.nf` (or a thin subworkflow it delegates to) does, in order:

1. Parse the samplesheet into a per-sample channel: `[meta(patient, sample, sex, status),
   cram, crai]`.
2. Feed **every** sample (both normal and tumor) through a new sample-level subworkflow —
   `subworkflows/local/sample_read_counts/` — running `PREPROCESS_INTERVALS` once globally
   (unchanged from Phase 1) and `COLLECT_READ_COUNTS` once per unique `(patient, sample)`.
   This is the actual dedup: a normal referenced by 3 tumor rows only gets its read counts
   computed once, because it only appears once in the sample-level channel.
3. Branch the sample-level channel by `status`, `.cross()` on `patient` (sarek's exact
   pattern, §11.1) to build one pair-level `meta` per tumor: `{participant_id:
   "${tumor.sample}_vs_${normal.sample}", normal_sample_id, tumor_sample_id, sample_sex,
   ...tuning fields}` — the same uniform per-participant `meta` shape `CNV_CORE` already
   expects (Phase 1 plan, Task 5's note), constructed once per pair instead of once per
   pipeline invocation.
4. Join each pair's `meta` to its **tumor's** already-computed read-counts (by
   `(patient, sample)`) — one `[pair_meta, tumor_counts]` tuple per pair. Only the tumor's
   counts are joined: `CNV_CORE` consumes no normal counts (see the `take:` note below), so
   the sample-level counts channel is filtered to `status == 1` before this join. The
   normal's counts are still computed in step 2 — once per normal, role-uniformly — and
   then simply go unconsumed; that cost is deliberate and documented in
   `subworkflows/local/sample_read_counts/main.nf`.
   The pair's `joint_vcf`/`joint_vcf_index` (from the tumor row) are *not* routed through
   this join — they go straight from the samplesheet into `CNV_CORE`, because the phasing
   chain (`SUBSET_PAIR_VCF` → … → `EAGLE_PHASING`) needs no counts data and must not be
   gated behind that pair's hours-long `COLLECT_READ_COUNTS`. The two sides rejoin inside
   `CNV_CORE` on `meta`, which matches by map equality regardless of which channel built it.
5. Call `CNV_CORE` with a **multi-item** channel (one item per pair) instead of Phase 1's
   single-item `Channel.of([meta, ...])`. Nothing inside `CNV_CORE` from `SUBSET_PAIR_VCF`
   onward needs to change — every module in it already keys on `meta` and Nextflow
   processes handle N-items-in-flight natively; Phase 1's per-task reviews already confirmed
   this wiring is correct in general, not just for exactly one item.

**`CNV_CORE`'s `take:` interface changes**: `tumor_cram_ch`/`normal_cram_ch` (raw CRAMs) are
replaced by a single `tumor_counts_ch` (pre-computed, already-deduplicated
`COLLECT_READ_COUNTS` output, `[meta, counts_file]`). There is deliberately **no**
`normal_counts_ch`: nothing from `SUBSET_PAIR_VCF` onward ever read the normal's counts —
already true in Phase 1, and WDL-faithful, since the WDL likewise runs `CollectReadCounts`
on the normal without feeding it into the allelic-CN step (§4) — so now that
`COLLECT_READ_COUNTS` runs role-uniformly over every sample there is no role-specific
plumbing left that would justify threading a dead channel through the interface. The final
`take:` is therefore `joint_vcf_ch, tumor_counts_ch, ref_dir_1000g, genetic_map, pon,
ref_clinical, cohort_clinical`. `ref_fasta_ch` is dropped from
`CNV_CORE`'s `take:` entirely — `PREPROCESS_INTERVALS` moves out with `COLLECT_READ_COUNTS`
into the new sample-level subworkflow, since both are sample/reference-scoped, not
pair-scoped. This is a breaking change to `CNV_CORE`'s external interface from Phase 1 —
expected and acceptable, since Phase 1 was explicitly a standalone validation harness
(§10 point 1), not a frozen contract.

**Single-pair case**: a two-row samplesheet (one normal, one tumor for one patient)
produces exactly one item through the cross in step 3 — identical behavior to Phase 1,
just expressed through a samplesheet instead of ten CLI flags.

## 12. Parabricks calling + joint genotyping (Phase 2)

Automates what §11.2 called transitional: the samplesheet's `joint_vcf`/`joint_vcf_index`
columns, supplied by hand until now, get computed by the pipeline instead. This closes
the gap between §5's design (already resolved: VQSR tuning values, the `ExcessHet` hard
filter, GATK 4.2.6.1, the Parabricks/GATK4 HaplotypeCaller flag mapping) and actual code.

### 12.1 Architecture

Two new subworkflows, mirroring the sample-scoped/pair-scoped split §11.3 already
established for `SAMPLE_READ_COUNTS`/`CNV_CORE`:

```
SAMPLESHEET_TO_PAIRS  (unchanged, minus joint_vcf/joint_vcf_index columns — see §12.4)
        │
        ├─→ samples ──→ SAMPLE_READ_COUNTS        (existing, unchanged)
        │
        └─→ samples ──→ SAMPLE_GERMLINE_CALLING   (new, sample-scoped, §12.2)
                              │
                              ▼
                         [meta(patient,sample,...), gvcf, gvcf_tbi]
                              │
        pairs ────────────────┤  join normal's GVCF + tumor's GVCF by (patient, sample)
                              ▼
                       JOINT_GENOTYPING            (new, pair-scoped, §12.3)
                              │
                              ▼
                       [pair_meta, vcf, tbi]  ──→ replaces joint_vcf_ch in main.nf
                                                        │
                                                        ▼
                                                    CNV_CORE (unchanged)
```

**Dedup shape** (confirmed with the dev): calling is the dedup point, joint genotyping is
not. `SAMPLE_GERMLINE_CALLING` gets dedup for free the same way `SAMPLE_READ_COUNTS` does
— `SAMPLESHEET_TO_PAIRS.out.samples` already has one row per unique sample, so a normal
referenced by 3 tumor rows is called once. `JOINT_GENOTYPING` stays pairwise per patient,
matching both the WDL's existing behavior and §5's "feed it just the one patient's two
samples per pipeline run" — a shared normal is joint-genotyped separately against each of
its tumors, never cohort-batched. `JOINT_GENOTYPING`'s input is therefore a join of
`SAMPLE_GERMLINE_CALLING`'s output against each pair's `normal_sample_id` and
`tumor_sample_id`, keyed on `[patient, sample]` — the same join pattern `main.nf` already
uses for `tumor_counts_ch` (§11.3 step 4), done for both roles and combined into one
`[normal_gvcf, normal_tbi, tumor_gvcf, tumor_tbi]` tuple per pair. A missing GVCF on either
side is a hard error (`failOnMismatch: true`), matching every other meta-keyed join in this
codebase.

### 12.2 `SAMPLE_GERMLINE_CALLING` (new, sample-scoped)

Runs `PARABRICKS_HAPLOTYPECALLER` (vendored from `nf-core/modules`, verbatim — container
`nvcr.io/nvidia/clara/clara-parabricks:4.7.1-1`, sarek's current default; no org precedent
to match, see decision log below) once per unique `(patient, sample)`, `ext.args` including
`--gvcf` per §5.2's flag mapping. Feeds it the sample's `recal.cram` directly — Parabricks
accepts CRAM as `--in-bam` per NVIDIA's own docs, so no `CramToBamTask` equivalent is
needed, exactly as §5 already specified. Restricts calling to the WDL's own
`unpadded_intervals_file` (see §12.5) rather than the true unrestricted whole genome, so
assembly-gap regions aren't wastefully processed — but does **not** split that file into
shards (see decision log: no interval scatter for v1). Output: `[meta(patient, sample,
sex, status), gvcf, gvcf_tbi]` — one GVCF per unique sample, `.tbi`-indexed via a
local `INDEX_GVCF` module (bcftools-based, `modules/local/index_gvcf.nf`) alongside
the Parabricks call, since `PARABRICKS_HAPLOTYPECALLER` itself emits `.g.vcf.gz`
without an index.

### 12.3 `JOINT_GENOTYPING` (new, pair-scoped)

Composes vendored nf-core modules directly — `GATK4_GENOMICSDBIMPORT`,
`GATK4_GENOTYPEGVCFS`, `GATK4_VARIANTFILTRATION`, `GATK4_VARIANTRECALIBRATOR`,
`GATK4_APPLYVQSR` — rather than importing sarek's `BAM_JOINT_CALLING_GERMLINE_GATK`
subworkflow as a black box (decision log below explains why). Chain, per pair:

```
SplitIntervals(calling_intervals)                      (§12.6: scattered 2026-10-22)
  → GenomicsDBImport(normal_gvcf, tumor_gvcf, shard) ┐  (one call per shard)
  → GenotypeGVCFs(shard)                             ┘  (one call per shard)
  → GatherGenotypedVcf                                  (bcftools concat + sort, per pair)
  → VariantFiltration  --filter-expression "ExcessHet > 54.69" --filter-name ExcessHet
  → MakeSitesOnlyVcf                                   (training input only, not the final VCF)
  → VariantRecalibrator(SNP, on sites-only)  ┐
  → VariantRecalibrator(INDEL, on sites-only)┘
  → ApplyVQSR(INDEL)  → ApplyVQSR(SNP, chained on INDEL's output)
  → [pair_meta, vcf, tbi]
```

Chain order verified directly against `ICONICC_paired.3.wdl`'s `ApplyRecalibration` task
(`JointGeno_Tasks.1.wdl:586-634`): **INDEL runs first, SNP second, chained on INDEL's
output** — the reverse of sarek's own `BAM_JOINT_CALLING_GERMLINE_GATK` comment ("Step 1:
ApplyVQSR to SNPs... Step 2: ...run ApplyVQSR_INDEL"), which this design initially copied
without independently re-checking against the WDL. Caught while pulling exact `ext.args`
values for the implementation plan — corrected here since each pass only tags its own
variant type's FILTER field and passes the other type through untouched, so the final
tags are equivalent either way, but WDL-order match is followed for exact parity with
what has actually been running in production.

Verified directly against `ICONICC_paired.3.wdl` (not inferred from sarek's subworkflow,
which doesn't do this): `ApplyRecalibration`'s actual input — and therefore the *final*
`output_vcf_file`/`output_vcf_index_file` that feeds the CNV half (§6) — is the
`ExcessHet`-filtered VCF with VQSR applied on top, not the raw `GenotypeGVCFs` output. The
`ExcessHet` filter is a soft `VariantFiltration` tag (matching the WDL's own
`HardFilterAndMakeSitesOnlyVcf` task — the FILTER column is annotated, not the record
dropped), and `MakeSitesOnlyVcf`'s output is used only as `VariantRecalibrator`'s training
input, per the WDL. `ext.args`/tranche overrides for `VariantRecalibrator`/`ApplyVQSR`
(SNP/INDEL) are exactly §5.1's already-resolved values — no new decision needed there.

`GenomicsDBImport`/`GenotypeGVCFs` are interval-scattered (§12.6, reversed 2026-10-22,
reusing `SAMPLE_READ_COUNTS`'s own `SPLIT_INTERVALS` pattern), with a local
`GATHER_GENOTYPED_VCF` module (bcftools concat + sort — not sarek's `BCFTOOLS_SORT`/
`MergeVcfs`, matching this repo's own small local-bcftools-module convention instead)
reassembling the per-shard VCFs into one genome-wide VCF immediately afterward.
`VariantFiltration` onward still runs once per pair over the whole genome, unscattered —
VQSR needs genome-wide site statistics.

**Exact `ext.args`/resource values** — read directly from `ICONICC_paired.3.wdl`'s own
input-block defaults (lines 56-59) and confirmed unoverridden in the production Cirro
config (`cirro/process-input.json` has no `*_tranche_values`/`*_annotation_values`/
`*_filter_level` keys at all, so the WDL's embedded defaults are what production actually
runs), resolving §5.1's "Tranche value lists... Not verified identical" row:

```
VARIANTRECALIBRATOR_SNP:
  -tranche 100.0 -tranche 99.95 -tranche 99.9 -tranche 99.8 -tranche 99.6 -tranche 99.5
  -tranche 99.4 -tranche 99.3 -tranche 99.0 -tranche 98.0 -tranche 97.0 -tranche 90.0
  -an QD -an MQRankSum -an ReadPosRankSum -an FS -an MQ -an SOR -an DP
  -mode SNP --max-gaussians 6 --trust-all-polymorphic
  resource labels (prior values are literal WDL constants, GATK expects a trailing ".0"):
    --resource:hapmap,known=false,training=true,truth=true,prior=15.0   hapmap_3.3.hg38.vcf.gz
    --resource:omni,known=false,training=true,truth=true,prior=12.0     1000G_omni2.5.hg38.vcf.gz
    --resource:1000G,known=false,training=true,truth=false,prior=10.0  1000G_phase1.snps.high_confidence.hg38.vcf.gz
    --resource:dbsnp,known=true,training=false,truth=false,prior=7.0   Homo_sapiens_assembly38.dbsnp138.vcf

VARIANTRECALIBRATOR_INDEL:
  -tranche 100.0 -tranche 99.95 -tranche 99.9 -tranche 99.5 -tranche 99.0 -tranche 97.0
  -tranche 96.0 -tranche 95.0 -tranche 94.0 -tranche 93.5 -tranche 93.0 -tranche 92.0
  -tranche 91.0 -tranche 90.0
  -an FS -an ReadPosRankSum -an MQRankSum -an QD -an SOR -an DP
  -mode INDEL --max-gaussians 4 --trust-all-polymorphic
  resource labels:
    --resource:mills,known=false,training=true,truth=true,prior=12.0    Mills_and_1000G_gold_standard.indels.hg38.vcf.gz
    --resource:axiomPoly,known=false,training=true,truth=false,prior=10.0 Axiom_Exome_Plus.genotypes.all_populations.poly.hg38.vcf.gz
    --resource:dbsnp,known=true,training=false,truth=false,prior=2.0    Homo_sapiens_assembly38.dbsnp138.vcf

APPLYVQSR_INDEL (first):  --truth-sensitivity-filter-level 99.0 -mode INDEL
APPLYVQSR_SNP   (second): --truth-sensitivity-filter-level 99.7 -mode SNP
```

`use_allele_specific_annotations` stays `false` (§5.1, already resolved) — the
`--use-allele-specific-annotations` flag is never passed, on either `VariantRecalibrator`
call. `max-gaussians` (6 for SNP, 4 for INDEL) and `--trust-all-polymorphic` are WDL
defaults carried over unconditionally — no decision needed, just literal reproduction.
Resource file basenames match §12.5's params, following sarek's own convention
(`conf/igenomes.config`) of hardcoding the label string with the reference file's literal
basename rather than deriving it from a `path` value at runtime.

### 12.4 Samplesheet schema change

`joint_vcf`/`joint_vcf_index` columns are removed entirely from the schema §11.2 defined —
exactly the outcome §11.2 already flagged as expected once this phase landed.
`validateSamplesheetRow()` drops the tumor-row check for those two columns. This is a
breaking schema change (any hand-written samplesheet from Phase 1.5 needs its two trailing
columns removed); acceptable since §11.2 called the schema unstable pending this phase and
there is no external consumer yet.

### 12.5 New reference inputs

New `params.*`, all resolved from the production Cirro config
(`reference/btc-wdl-pipelines/cirro/process-input.json`) rather than guessed:

```
calling_intervals                          s3://gatk-test-data/intervals/hg38.even.handcurated.20k.intervals
dbsnp_vcf(+idx)                             s3://broad-references/hg38/v0/Homo_sapiens_assembly38.dbsnp138.vcf(.idx)
hapmap_resource_vcf(+idx)                   s3://broad-references/hg38/v0/hapmap_3.3.hg38.vcf.gz(.tbi)
omni_resource_vcf(+idx)                     s3://broad-references/hg38/v0/1000G_omni2.5.hg38.vcf.gz(.tbi)
one_thousand_genomes_resource_vcf(+idx)     s3://broad-references/hg38/v0/1000G_phase1.snps.high_confidence.hg38.vcf.gz(.tbi)
mills_resource_vcf(+idx)                    s3://broad-references/hg38/v0/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz(.tbi)
axiomPoly_resource_vcf(+idx)                s3://broad-references/hg38/v0/Axiom_Exome_Plus.genotypes.all_populations.poly.hg38.vcf.gz(.tbi)
```

`calling_intervals` is the WDL's own `unpadded_intervals_file` — the un-scattered,
gap-excluding base interval list `SplitIntervalList` shards in the original WDL. Used
unsplit for both `PARABRICKS_HAPLOTYPECALLER` and `GATK4_GENOTYPEGVCFS` (§12.2/§12.3),
per the no-scatter decision below. The WDL's `eval_interval_list` and
`scattered_calling_intervals_list` are not needed: the former only feeds
`CollectVariantCallingMetrics`, already deferred (§8); the latter is a pre-split shard
manifest with no purpose once scatter is dropped.

### 12.6 Decision log

**Interval scatter — dropped for v1, then reinstated for `GenomicsDBImport`/`GenotypeGVCFs`
(2026-10-22).** The WDL scatters `HaplotypeCaller` and `GenotypeGVCFs`/VQSR across ~50
interval shards, a CPU-parallelism trick from the original Broad WGS-joint-calling template.
Parabricks HaplotypeCaller already processes the whole genome in one GPU job — the reason
for that scatter disappears on the calling side — and this pipeline runs one patient's two
samples per invocation, never a cohort, so joint-genotyping's scatter buys little either.
**Originally resolved (confirmed with the dev)**: run each stage as a single whole-genome job
per pair. This is why §12.3's chain had no `BCFTOOLS_SORT`/merge step and why
`JOINT_GENOTYPING` needed no `num_intervals` bookkeeping.

That assumption was made before any real Parabricks/GATK execution existed to check it
against (§12.7 listed this as an accepted gap at the time). A real Cirro run subsequently
showed `GATK4_GENOMICSDBIMPORT` (108 min) and `GATK4_GENOTYPEGVCFS` (138 min) running
serially for 246 minutes — about 40% of the entire pipeline's ~10.2-hour critical path — for
a single tumor/normal pair, directly contradicting "buys little." **Re-resolved**: scatter
just these two steps by interval, reusing `SAMPLE_READ_COUNTS`'s own `SPLIT_INTERVALS`/gather
pattern (`params.joint_genotyping_scatter_mode`/`_count`, `nextflow.config`) rather than
building new scatter infrastructure, with a new `GATHER_GENOTYPED_VCF` module (bcftools
concat + sort, matching this repo's other local bcftools modules) reassembling the per-shard
VCFs into one genome-wide VCF before `VARIANT_FILTRATION`. `VARIANT_FILTRATION` onward
(including both `GATK4_VARIANTRECALIBRATOR`/`GATK4_APPLYVQSR` calls) stays a single
whole-genome job per pair — VQSR's Gaussian mixture model needs genome-wide site statistics,
so it cannot be scattered the same way, and that part of the original no-scatter reasoning
still holds.

**Joint-genotyping integration — vendor sarek's modules, write our own orchestration, not
sarek's subworkflow.** Three approaches were weighed: (A) fork sarek's
`BAM_JOINT_CALLING_GERMLINE_GATK` subworkflow file and patch in `ExcessHet` — rejected,
because that subworkflow's wiring exists mainly to handle interval-scatter bookkeeping
(`meta.num_intervals`, `groupTuple(by: intervals)`) this port just decided to drop, so
forking it means immediately deleting half of what was forked. (B) hand-write the whole
GATK4 chain from raw processes, ignoring sarek entirely — rejected, throws away sarek's
already-tested module wiring (correct args, containers, output globs) for no reason, and
contradicts §2's explicit direction to reuse sarek rather than re-porting all 19
`JointGeno_Tasks.1.wdl` tasks by hand. **Resolved (C, confirmed with the dev)**: vendor the
individual nf-core modules unmodified into `modules/nf-core/`, and write a new, simple
local subworkflow (`JOINT_GENOTYPING`) that calls them in WDL order with our own no-scatter
wiring — reusing exactly the part of sarek worth reusing (the GATK tool wrappers) while
writing only the orchestration ourselves, which is now cheap with scatter out of scope.

**Parabricks version — sarek's current default.** No known org precedent to match (asked
directly); `nvcr.io/nvidia/clara/clara-parabricks:4.7.1-1` is what the vendored sarek
modules currently pin, and matching the modules we're vendoring is the safer default over
guessing at an org-wide standard that may not exist yet.

**GATK4 version for the joint-genotyping modules — pinned to 4.2.6.1 for now.** The
vendored nf-core modules default to whatever GATK4 version sarek currently ships, likely
newer than the WDL's 4.2.6.1. **Resolved (confirmed with the dev)**: override each
vendored GATK4 module's container to 4.2.6.1 via `nextflow.config`, matching the WDL
exactly and keeping one GATK version across the whole pipeline (consistent with §7's
CNV-half resolution). The dev flagged this as provisional — a candidate for an org-wide
GATK version bump later, revisited outside this port's scope.

**GPU-accelerated joint genotyping — deferred, not rejected; re-evaluated 2026-10-22,
still deferred.** Parabricks 4.7 has its own `genotypegvcf` tool (GPU-accelerated
`GenotypeGVCFs` equivalent), but it is not a drop-in swap for `GATK4_GENOTYPEGVCFS` alone:
a real NVIDIA forum report says `pbrun genotypegvcf` does not work against a workspace
built by GATK's own `GenomicsDBImport`, so using it would mean swapping the whole
`GATK4_GENOMICSDBIMPORT`→`GATK4_GENOTYPEGVCFS` chain for Parabricks' own
GenomicsDB-building tools (`creategenomicsdb`→`importgvcftodb`→`selectvariants`→
`genotypegvcf`), not just one container. Same GenomicsDB-workspace-merge coupling already
noted above for interval scatter.

Re-evaluated once the interval-scatter fix above shipped and actually targeted the
measured 246-minute cost directly: every NVIDIA benchmark for Parabricks' GPU tools (the
"30x WGS in 25 min," "25,000 genomes/year" figures) is for the single-sample germline
caller this pipeline already runs on GPU (`PARABRICKS_HAPLOTYPECALLER`) — none exist for
the joint-genotyping/population chain specifically, at any cohort size. Parabricks' own
docs consistently frame that chain around large cohorts (10s to 1000s of samples); this
pipeline's actual workload is one normal plus typically 1-2 tumor samples per run, a
scale where GATK's GenomicsDBImport/GenotypeGVCFs (what sarek and the Broad ecosystem
already use at this scale) is the standard choice, not a known bottleneck Parabricks is
documented to fix. The integration cost also didn't shrink: a new 4-tool chain to wire
and test, an unverified (not confirmed compatible or incompatible) risk that
`genotypegvcf`'s output matches what `VARIANTRECALIBRATOR_SNP`/`_INDEL` and
`APPLYVQSR_INDEL`/`_SNP` need — the one part of this chain that stays unscattered and is
load-bearing for final output correctness — and a second GPU-requiring stage added to a
pipeline whose GPU/CPU split is otherwise a deliberate architectural choice (`.cirro/
process-compute.config` scopes GPU scheduling to `PARABRICKS_HAPLOTYPECALLER` only,
§12.7). Stays deferred: worth revisiting only if this pipeline's usage pattern moves to
genuinely large cohorts, not a quick win at today's scale.

### 12.7 Testing & accepted gaps

Same posture as Phase 1/1.5: no real fixture data, write code only. Adds a third accepted
gap alongside the two already open (§10 point 1's fixture data, the unpushed R container):
no real Parabricks/NGC execution has been validated, since neither the dev's nor this
session's environment has GPU/NGC access. `PARABRICKS_HAPLOTYPECALLER`'s vendored module
already ships a `stub {}` block (verified by reading it directly), so `SAMPLE_GERMLINE_CALLING`'s
wiring gets tested via nf-test's `-stub-run` rather than a real GPU run. The GATK4 modules
in `JOINT_GENOTYPING` use public containers, so those may run for real in nf-test if
Docker/network access allows during implementation — verify empirically rather than assume
(this pipeline's own precedent: the CRLF/shebang bug and the `--clin` flag both turned out
differently than assumed until actually checked against the real thing).

## 13. Cirro wiring (Phase 3)

Deploys this pipeline as an actual Cirro process, matching how `sarek_align`/
`sarek_call_variants` are already deployed (both live in `CirroBio/Cirro-pipelines`,
inspected directly for real precedent rather than designed from scratch). `.cirro/` files
live in this same repo, not a separate one — confirmed with the dev during Phase 2's
wrap-up.

### 13.1 Upstream chain and parent process

Real pipeline chain, now confirmed end-to-end: `sarek_align` → `parabricks_bqsr`
(`break-through-cancer/parabricks-bqsr`, a separate repo, built independently of this
one) → this pipeline. `parabricks_bqsr` applies BQSR genome-wide (no interval
restriction, so unmapped reads still get recalibrated) and optionally quantizes quality
scores to replicate GATK `ApplyBQSR`'s `--static-quantized-quals`; its real, confirmed
output shape is `preprocessing/recalibrated/<sample>/<sample>.recal.cram(+.crai)` — a real
completed run was inspected directly via the Cirro Python SDK (project
`af54fa61-9e6c-4b87-9922-3c2c073aeaaa`, dataset `a89df334-e188-4b55-a50a-8d4ac3d6e08e`,
process `dlt-parabricks-bqsr`, status `COMPLETED`) to confirm this rather than assume it
from the spec alone.

**Resolved**: ICONICC-NF declares `parabricks_bqsr`'s alignment-entry process (the one
that accepts an already-aligned BAM/CRAM and emits the recalibrated+quantized CRAM above
— not its separate fastq-entry process, which handles alignment itself upstream of that)
as its sole Cirro parent process. `sarek_align` is not declared as a parent directly —
every real input to this pipeline has gone through BQSR+optional quantization first, so
there is no supported path that skips `parabricks_bqsr`.

### 13.2 Samplesheet assembly — `structuredInputs`, not `preprocess.py`

**Superseded.** The original design (below, kept for its own history) built the
samplesheet server-side from two Cirro-native sources — `ds.files` (the selected input
dataset's own file listing) and `ds.samplesheet` (Cirro's per-sample metadata table) —
joined by a hand-written `preprocess.py`. That mechanism depends on Cirro's own
file-to-sample association already having happened for the selected input dataset, which
turned out not to be reliable: it worked for `parabricks_bqsr`'s own flat output shape,
but broke — confirmed by two live, reproducible failures (`ValueError: No indexed
recalibrated CRAM/BAM found under preprocessing/recalibrated/<sample>/...`, `ds.files`
coming back empty) — the moment the input files sat under a nested
`preprocessing/recalibrated/<sample>/` layout staged any other way (tried both as a
`Files`/`custom_dataset` ingest type and as `ingest_aligned_bam`). Reading the installed
`cirro` SDK (`cirro/helpers/preprocess_dataset.py`) confirmed why: `ds.files` comes from
`config/files.csv`, which Cirro populates from its own internal sample/file association
at ingest time — not from a raw listing of what's actually in the dataset — so a
preprocess script has no way to work around an ingest type that doesn't associate files
to samples, regardless of how correct its own path-matching regex is.

**New design**: the launch form's `input` field becomes a `structuredInputs` samplesheet
table instead, with one row per sample, each file cell a picker over the whole project
(`format: file-path`) — there is no file-to-sample association to depend on at all,
Cirro's or otherwise, since the person picks the actual file directly.

**Eight columns on the form, not six**: `patient, sample, sex, status, bam, bai, cram, crai`
— `bam`/`bai` and `cram`/`crai` as two separate column pairs, not one generic pair
(`§11.2`'s Groovy-level alias accepts either). **Tried the single-pair version first** (one
`cram` cell with `pattern: \.(bam|cram)$`, one `crai` cell matching both index suffixes)
and reverted after testing the real form — but the real cause, confirmed across two
different real datasets, turned out to be unrelated to column naming or pattern design at
all: **Cirro's "populate from folder" auto-fill does not sort files into columns by
pattern in the first place.** It lists every file found in the picked folder as its own
row under the *first* file-type column declared in the schema, full stop — on one dataset
this put a `.bam.bai` under "Aligned BAM" as a spurious row instead of pairing it into
`crai`/`bai` on the same row as its `.bam`; on a second, unrelated dataset it put a GATK
BQSR `.table` file (not an alignment file at all) under the same "Aligned BAM" column.
Splitting into two literal pairs was a reasonable first hypothesis but doesn't fix this —
kept anyway since it's still the right schema for aliasing BAM/CRAM at the Groovy level,
just not a fix for the auto-fill behavior itself.

**The actual fix: `defaultSourceFile`.** Set to `"samplesheet.csv"` on the `structuredInputs`
entry, this tells Cirro's launch form that browsing to a dataset containing a file by that
exact name should read it directly as the table's rows, rather than scanning the folder's
files and guessing. This is a different code path from the broken auto-fill above — it
reads an already-correct CSV's literal values, no per-file role inference involved — so an
input dataset prepared with a `samplesheet.csv` alongside its BAM/CRAM files populates the
launch-form table correctly. **Confirmed live**: wrote a `samplesheet.csv` (paths relative
to the dataset's own `data/` root, e.g. `data/<sample>.bam`) onto a real test dataset and
browsing to it on the launch form populated both rows correctly — `patient`, `sample`,
`sex`, `status`, and the right `bam`/`bai` file per row, no manual correction needed.

This still leaves the `samplesheet.csv` itself as something someone has to assemble and
keep current by hand for each input dataset — the persistent, auto-accumulating project
Sheet envisioned in §15.4 (so nobody maintains that CSV manually) remains a separate, open
piece of work, not something `defaultSourceFile` does on its own.

This also retires the "two places, same rules" validation-duplication tradeoff the old
design accepted deliberately: `preprocess.py` re-implemented `SAMPLESHEET_TO_PAIRS`'s own
pairing hard-errors (duplicate normal, orphan tumor, sex mismatch) so a bad samplesheet
failed before Cirro launched compute. With no server-side script left to carry that copy,
those checks live in exactly one place again — the Groovy in `SAMPLESHEET_TO_PAIRS` — at
the cost of a bad samplesheet now failing after compute starts rather than before it, the
same tradeoff every other `select`-mode-without-a-preprocess-script pipeline already
makes.

**Switches `cirro.input_mode` from `select` to `browse`** (§13.4): the person picks files
directly in the form rather than choosing an input dataset first. This changes how
everyone launches the pipeline, not just this port's own test runs — confirmed
explicitly before making the change, not assumed to be a transparent swap.

`preprocess.py` and `test_preprocess.py` are deleted outright, along with the
`$.dataset.s3|/config/manifest.csv` mapping in `process-input.json` (replaced by
`$.structuredInputs.samplesheet.path`). `process-compute.config` and the other launch
parameters (`haplotypecaller_memory_gb`, `publish_*`, `*_scatter_*`) are unaffected.

**Original design, kept for history:**

Real precedent: `nf-core/sarek_call_variants`'s own `preprocess.py`
(`CirroBio/Cirro-pipelines`, `nf-core/sarek_call_variants/3/`) already solves this exact
problem for sarek's own `patient,sex,status,sample` samplesheet shape — read directly
rather than designed blind. Two Cirro-native building blocks it draws on:

- **`ds.files`**: the selected input dataset's own file listing, passed into
  `preprocess.py` as `ds.files["file"]`. Unlike the `sarek_call_variants` precedent, this
  pipeline does **not** rely on a committed `fileMappingRules` entry to do the indexed
  BAM/CRAM pairing — `fileMappingRules` lives in `process-definition.json`, which §13.5
  already establishes this repo deliberately does not commit. Instead, `preprocess.py`
  does its own file discovery: `alignment_pairs()` matches each path against a regex
  (`RECAL_FILE`, matching `preprocessing/recalibrated/<sample>/<file>.(bam|cram)$`) and
  keeps only samples that also have a same-named `.bai`/`.crai` alongside, dropping any
  sample missing its index.
- **`ds.samplesheet`**: Cirro's own per-sample metadata table, which the user fills in
  directly in Cirro's UI when registering samples, passed into `preprocess.py` as a plain
  DataFrame. `preprocess.py` calls `.set_index("sample")` on it itself, which only makes
  sense if `sample` arrives as an ordinary **column**, not an already-set index — so that
  is the shape this code assumes, not an index Cirro hands over pre-set. Already uses
  `patient`/`sex`/`status` as literal column names in the existing `sarek_call_variants`
  precedent — the exact three columns `SAMPLESHEET_TO_PAIRS` needs beyond `cram`/`crai`.
  **Verified against a real failed Cirro launch**: `sample` does arrive as an ordinary
  column as assumed, but the other column names are not reliable. The project's own
  declared common-metadata schema does define `patient` — but a sample whose metadata was
  carried over from a fastq-ingestion samplesheet instead exposes `patient_id`, and the
  first real launch failed on exactly that (`KeyError: 'patient'`). Separately, `sex` has
  been observed recorded as karyotype (`XX`/`XY`), not literal `male`/`female`.
  `preprocess.py` now accepts both column names (preferring `patient` when both are
  present) and maps `XX`/`XY` to `female`/`male` before validating.

`preprocess.py`'s job: join the two into `SAMPLESHEET_TO_PAIRS`'s exact CSV shape
(`patient,sample,sex,status,cram,crai`), write it out, and point `--input` at it via
`process-input.json`.

**Resolved (validation duplication — confirmed with the dev)**: `preprocess.py` also
re-implements `SAMPLESHEET_TO_PAIRS`'s own pairing hard-errors (duplicate normal, orphan
tumor, sex mismatch) so a bad samplesheet fails before Cirro launches compute, not after.
This is a deliberate two-places-same-rules tradeoff, not an oversight — accepted
explicitly in exchange for faster, cheaper failure. If the Groovy-side rules in
`SAMPLESHEET_TO_PAIRS` ever change, `preprocess.py`'s copy needs the same change; there is
no shared source of truth between the two.

### 13.3 GPU compute-config

Real, current precedent from `parabricks-bqsr`'s own `.cirro/alignment/process-compute.config`
(`break-through-cancer/parabricks-bqsr`, `fastq-entry` branch — read directly, not
inferred from the older `sarek_align`/§2 precedent, which turned out to describe a
different, instance-family-based mechanism this org has since moved away from):

```groovy
withName: 'PARABRICKS_HAPLOTYPECALLER' {
    accelerator = 1
    queue       = env('PW_ONDEMAND_JOB_QUEUE')
}
```

GPU sizing is a **queue selection**, not a compute-config instance-family choice — the
queue name is an environment variable Cirro injects, pointing at an AWS Batch job queue
tied to a GPU-capable Compute Environment the admin provisions separately, outside this
repo. `accelerator = 1` matches a single-GPU request, taken from the alignment-entry
config above (the directly analogous case — a single already-aligned sample through one
GPU-requiring Parabricks step). Worth noting rather than smoothing over: the sibling
repo's *other* config, for its fastq-entry process, sets no `accelerator` directive at all
for its own GPU-requiring processes (`PARABRICKS_FQ2BAM`/`_PART`/`MARKDUP`/`APPLYBQSR`) —
only `queue`. Read directly, not assumed; the two real configs genuinely disagree on
whether `accelerator` needs setting at all, and this spec does not resolve why. Start from
`accelerator = 1` here since it matches the more directly analogous precedent, verify it
actually schedules correctly once real Cirro access exists to test against, and treat the
value (and whether it's needed at all) as revisable — the dev already expects to tweak
this. No instance-family or vCPU-ceiling details belong in this repository's
`nextflow.config`/`process-compute.config` at all —
that is 100% the admin's queue-provisioning responsibility.

### 13.4 Form scope

Thin, per §2/§3's already-resolved "keep it minimal" directive: no GATK/VQSR internals
exposed (those are pinned in code via `nextflow.config` `ext.args`, already true since
Phase 2). **Updated for §13.2's `structuredInputs` redesign**: the form's primary input is
now the samplesheet table itself (`cirro.input_mode: browse`), not an input-dataset
selector — each row's `cram`/`crai` cells are their own file pickers over the whole
project, so there is no separate "pick a dataset first" step and no
`usesSampleSheet`/Cirro-dataset-selection-UI free-population to rely on. The other
launch-time parameters (`haplotypecaller_memory_gb`, `publish_*`, `*_scatter_*`) are
unchanged by this — still the only other fields on the form.

### 13.5 Repo layout additions

**Correction during plan-writing**: this section originally listed a committed
`process-definition.json`, modeled on the public nf-core forks (`sarek_align`/
`sarek_call_variants`), which do commit one. Checking `parabricks_bqsr`'s actual repo
tree directly (`break-through-cancer/parabricks-bqsr`, both the `fastq`/`alignment`
`.cirro/` subdirectories, full tree listing, not just the two directories first
inspected) shows zero `process-definition.json` anywhere — this org's real, current
convention for its own custom (non-nf-core-fork) pipelines is to register the process
directly in Cirro's admin UI (id, parent-process declaration, executor version, code
repository pointer), not as a version-controlled file. Only the files below are
committed, matching that real precedent exactly:

```
.cirro/
  process-form.json         -- thin form + structuredInputs samplesheet table, §13.2/§13.4
  process-compute.config    -- GPU queue wiring, §13.3
  process-input.json        -- --input mapped to $.structuredInputs.samplesheet.path
  process-output.json
```

(`preprocess.py`/`test_preprocess.py` removed — §13.2's superseded design used them to
assemble the samplesheet server-side; `structuredInputs` now has Cirro write it directly
from what the person picks on the form.)

The parent-process linkage itself (adding ICONICC-NF's registered process id to
`parabricks_bqsr`'s own `childProcessIds`) is consequently a manual, UI-side step in the
*other* repo's Cirro registration, not a file either repo commits — flagged explicitly
as a follow-up, not silently assumed to happen automatically.

### Decision log

- **Parent process**: `parabricks_bqsr`'s alignment-entry process only (not `sarek_align`
  directly, not `parabricks_bqsr`'s fastq-entry process) — every real input has gone
  through BQSR+optional quantization first, so no other parent is a supported path.
- **Validation duplication**: accepted deliberately — `preprocess.py` re-implements
  `SAMPLESHEET_TO_PAIRS`'s pairing checks for faster failure, at the cost of two
  same-rules places to maintain.
- **GPU wiring**: queue-based (`env('PW_ONDEMAND_JOB_QUEUE')` + `accelerator = 1`),
  matching `parabricks_bqsr`'s own real, current pattern — not the older
  instance-family-based approach §2 originally cited, which this org has since moved
  past. Accelerator count may be revisited later; not treated as final here.

## 14. Scatter-gather for read-counting and the CNV per-chromosome chain (real-world finding, post-Phase-3)

A real (non-toy) tumor/normal pair pushed `COLLECT_READ_COUNTS`'s single
whole-genome GATK call into an estimated tens-of-hours wall-clock, confirmed against
Broad's own official GATK CNV WDL pipeline and the original ICONICC WDL
(`ICON_Tasks.2.wdl`/`ICONICC_paired.3.wdl`) both doing the same one-call-per-sample,
no-scatter thing this pipeline already did — i.e. this is a genuine new enhancement
beyond any prior version of this pipeline, not catching up to a known pattern.

### 14.1 What's scattered, what isn't

- **`SAMPLE_READ_COUNTS`** (`COLLECT_READ_COUNTS`): scattered. Implemented in Phase 3.
- **`ITER_ISEC`/`EAGLE_PHASING`**: scattered, by the same `cnv_scatter_mode`/
  `cnv_scatter_count` chromosome groups (reused across both, so shard boundaries match —
  see `buildChrGroups()` in `subworkflows/local/cnv_core/main.nf`). `EAGLE_PHASING`
  (`cpus 16, memory 128 GB, disk 2000 GB`, run 23x sequentially per pair before this) was
  the highest-value target in this chain. `ITER_ISEC` needed a module change (its
  chromosome loop was hardcoded; now takes the shard's chromosome list as a `val` input).
  `EAGLE_PHASING` needed none — it already loops over whatever het VCFs it's handed and
  derives each chromosome from the filename, so scattering it is a pure channel-wiring
  change in `cnv_core/main.nf` (subset `HETVAR_FILTER`'s gathered output by filename
  before each shard).
- **`HETVAR_FILTER`/`INDEX_PHASED`**: deliberately NOT scattered. Real timing on a
  production tumor/normal pair's full 23-chromosome sequential loop: `ITER_ISEC` 63.7
  min, `HETVAR_FILTER` 3.8 min, `EAGLE_PHASING` 65.7 min, `INDEX_PHASED` 0.8 min — the two
  fast steps stay single-task, gathering `ITER_ISEC`'s/`EAGLE_PHASING`'s shard outputs
  back into one full-chromosome-set list first, since per-task scatter overhead would
  likely cost more than splitting ~4-minute (or ~1-minute) steps would save.
- **Joint-genotyping chain** (`GenomicsDBImport`/`GenotypeGVCFs`): scattered as of
  2026-10-22 — §12.6 documents the reversal of this section's original "not reopened
  here" call, once real timing data showed these two steps costing 246 minutes serially
  (~40% of the whole critical path) for a single pair. `VariantFiltration` onward is
  still a single whole-genome call per pair (VQSR needs genome-wide site statistics).
- **`PARABRICKS_HAPLOTYPECALLER`**: not a scatter candidate — already GPU-accelerated
  (parallel in hardware), and scattering it would add a GVCF-merge step upstream of the
  already-settled joint-genotyping decision for comparatively little gain.

### 14.2 Sharding modes — two, mutually exclusive, not a single fixed granularity

- **`groups`** (default): `SPLIT_INTERVALS` runs GATK's own `SplitIntervals
  --scatter-count N` against the *unrestricted* interval list (alt/decoy/unplaced
  contigs included, same as today's output — GATK's own size-balanced splitting
  algorithm already bundles the mass of small contigs sensibly with no special-casing
  needed). Bounds job count for cohort-scale runs: total jobs scale with
  `samples × N`, not `samples × every contig in the reference`.
- **`per_chromosome`**: one shard per `params.scatter_chromosomes` entry (hg38 default:
  chr1-22 + X — the same chromosome universe the phasing panel, `ref_dir_1000g`, is
  built around). Restricted to that list deliberately: alt/decoy/unplaced contigs don't
  have a sensible standalone per-chromosome identity, and nothing downstream
  (`TANGENT_XY`, `segment.R`) reads bins from non-primary contigs anyway. This is the
  only one of the two modes where output scope narrows relative to today's behavior,
  and it only does so when a run explicitly opts into this mode.
- Why not GATK's `CreateSequenceGroupingTSV` pattern (Broad's own WARP preprocessing
  convention) directly: it does the same size-balanced-not-type-separated grouping
  `SplitIntervals --scatter-count N` already gives for free, so there was nothing to
  gain by reimplementing it by hand.
- `params.scatter_chromosomes` is the reusable, species-overridable chromosome universe
  for both this and the CNV-chain scatter (`cnv_scatter_mode`/`cnv_scatter_count`) —
  overriding it is also most of what canine support needs for the hardcoded
  `{1..22} X` loops documented in `iconicc-nf-canine-expansion.md`.
- The CNV chain's `cnv_scatter_mode`/`cnv_scatter_count` follow the same two-mode naming
  convention but partition whole chromosome *names* directly, with no GATK call: there's
  no genomic interval to split, just a list of discrete chromosome identifiers.
  `per_chromosome` is one shard per entry, same as above. `groups` round-robins
  `scatter_chromosomes` into `cnv_scatter_count` shards by list index (`buildChrGroups()`
  in `subworkflows/local/cnv_core/main.nf`) rather than running `SplitIntervals` —
  `scatter_chromosomes` is already ordered largest-to-smallest (autosomes, then X), so
  interleaving by index balances shard sizes without needing interval-size data.

### 14.3 Failure semantics — sequenced deliberately, not "do it all at once"

Per-shard retry is a free side effect of scattering (`task.attempt`, same
`memory = { base * task.attempt }` mechanism `PARABRICKS_HAPLOTYPECALLER`'s own OOM
retries already use). What happens after retries are exhausted is a
separate, explicitly sequenced decision:

1. **This phase**: a shard that still fails after retries hard-fails the whole run, with
   diagnostics that name the specific failing chromosome/group (each shard's own log
   still shows exactly which `bcftools`/`eagle` invocation broke, same as today).
2. **Deferred, not rejected**: graceful per-chromosome exclusion (retry, then continue
   with a visibly-marked gap — blank value, explicit FAIL marker, or a rendered gap in
   the R scripts' PDF plots — rather than failing the whole run) was discussed and is a
   real, philosophy-compatible idea (visible exclusion, not silent), but requires real
   new work beyond scattering itself: Nextflow's `errorStrategy='ignore'` doesn't
   synthesize a placeholder, so the gather step would need to explicitly reconcile
   "chromosomes received" against "chromosomes expected" and manufacture one, and
   `bin/ac_calc.R`/`bin/tangent.R`/`bin/segment.R` (vendored in this repo) would need new
   NA-handling and new plotting logic, not just tolerance. Deferred until there's real
   evidence of how often genuine per-chromosome failures occur on production-coverage
   data — on today's 0.1x toy data a dropout was expected and benign (the `EAGLE_PHASING`
   `M=0`-matching-SNPs case); on real coverage it's a much rarer, more meaningful signal
   (something is genuinely wrong with that chromosome for that sample) that's worth
   surfacing loudly rather than engineering around speculatively.

### 14.4 Job-count-at-scale mitigations

Scattering multiplies job count per sample by however many shards are configured,
and `PW_ONDEMAND_JOB_QUEUE` is shared across every pipeline in this Cirro project, not
exclusive to this one. Mitigations landed alongside the scatter itself, not bolted on
after the fact:

- `executor.queueSize`/`executor.submitRateLimit` set explicitly in `nextflow.config`
  (AWS Batch's own Nextflow executor default is `queueSize=1000` with no submission
  throttling — exactly the kind of bursty, unbounded submission pattern that caused
  real prior AWS Batch problems independent of this pipeline).
- The `groups` mode's tunable `N` is the primary lever for bounding total job count at
  cohort scale — pick a small `N` for a large multi-patient run, a larger one (or
  `per_chromosome`) for a single-sample validation run where job count isn't the
  concern.
- `EAGLE_PHASING`'s image (`docker.io/cbao/eagle`) is on Docker Hub, not GHCR — a real
  rate-limit exposure once many shards across many samples pull it concurrently from
  cold instances. Mirroring it to `ghcr.io/break-through-cancer/...` (same pattern as
  `iconicc-cnv-r`) is planned alongside the CNV-chain scatter, not yet done.

### 14.5 Tuning review after the joint-genotyping scatter (2026-10-22)

Adding `JOINT_GENOTYPING`'s own scatter (§12.6) raises this pipeline's total job-count
ceiling further, so three related settings were reviewed together rather than left as
leftover defaults from before that change existed.

**`cnv_scatter_count`: raised 4 → 8.** The original 4 had no numeric derivation anywhere
(no comment, commit, or measurement ties it to overhead, provisioning data, or queue
capacity — it was set by analogy to half of `read_counts_scatter_count`, nothing more).
Raised to match `read_counts_scatter_count`/`joint_genotyping_scatter_count` now that
`EAGLE_PHASING`'s resource request is smaller (`cpus 16 → 8, memory 128 → 32 GB, disk
2000 → 100 GB`, `modules/local/eagle_phasing.nf`) — a smaller, more-numerous request is
exactly the case that benefits most from more shards, per the same provisioning-overhead
finding that motivated the resource fix. No test asserts this value. Like the
joint-genotyping scatter count itself, this is a default pending confirmation against a
real run (§12.6), not a measured optimum.

**`executor.queueSize`/`submitRateLimit`: left unchanged.** Worked the dataflow math: a
single pair's peak concurrent AWS Batch job count is roughly 18 (2
`PARABRICKS_HAPLOTYPECALLER` + `read_counts_scatter_count × 2 samples` = 16
`COLLECT_READ_COUNTS`, an independent branch not gated on germline calling) to ~26 if
`JOINT_GENOTYPING`'s 8 shards start before read-counts finishes; `CNV_CORE` adds up to
`cnv_scatter_count` (now 8) concurrent jobs per stage, sequentially (`ITER_ISEC` then
`EAGLE_PHASING`, not both at once). Pairs run fully concurrently with each other (no
serialization barrier anywhere in `main.nf`'s channel topology), so a multi-tumor patient
multiplies this roughly linearly by pair count. For the committed 2-tumor test fixture
this is comfortably under `queueSize=100`; a patient with several more tumor samples
could approach it. Left unchanged regardless: `queueSize`/`submitRateLimit` are an
explicit shared-resource throttle (`PW_ONDEMAND_JOB_QUEUE` is shared across every
pipeline in this Cirro project, §14.4) protecting other pipelines on that queue, not a
capacity ceiling tuned to this pipeline's own job count — raising it is an
infrastructure-sharing tradeoff this pipeline's own config shouldn't make unilaterally
without evidence of actual contention. Revisit if a real run shows AWS Batch throttling
or submission backpressure, not preemptively.

**`GATK4_GENOMICSDBIMPORT`/`GATK4_GENOTYPEGVCFS` memory (`6 * task.attempt` GB): left
unchanged.** This value is sarek's generic `process_single` default (see the resource
sizing comment above `withName: 'GATK4_GENOMICSDBIMPORT'` in `nextflow.config`), never
validated against this pipeline's own data in either direction — unlike `PARABRICKS_HAPLOTYPECALLER`, which has a documented real OOM
at a fixed 72 GB. No comment, commit, or test ties it to either the old whole-genome call
or the new per-shard call specifically. Left as-is rather than guessed at in either
direction: lowering it without evidence risks more `task.attempt` OOM-retry cycles per
shard now that there are more shards to retry; raising it without evidence spends more
of the shared queue's memory budget than a small (2-sample) GATK call may need. Revisit
once a real scattered run gives actual per-shard memory data.

## 15. Cohort-Batch CNV via iconicc-cohort (Phase 4)

### 15.1 Decision: full replacement, not a legacy/cohort toggle

A colleague built `iconicc-cohort` (`https://github.com/beroukhim-lab/iconicc-cohort`, package
`iconicc` v0.2.0, authored by Shahab Sarmashghi, same methodological lineage as this repo's own
`bin/tangent.R`/`bin/segment.R`/`bin/ac_calc.R`, which Sarmashghi co-authored). It is a
config-driven, containerized, cohort-mode reimplementation of both ICONICC halves — total copy
number (TangentXY + CBS) and allelic copy number (Eagle2 phasing + allele-ratio segmentation) —
validated bit-identical against a 329-sample TCGA cohort and against Hartwig's own reference
outputs, and already deployed at Genomics England.

Decided, after a colleague conversation: **replace this pipeline's current per-pair,
static-panel-of-normals CNV implementation with `iconicc-cohort` entirely — total copy number
and allelic copy number both — rather than keep the two as a toggle-selected pair of parallel
implementations.** `iconicc-cohort` supports supplying an externally built panel of normals
(`total_copy.source: external`) for total copy number when a self-built cohort panel is not yet
available — this is the bootstrap path for early cohort sizes or a standalone run, not a second
implementation to maintain.

This replaces the earlier three-option comparison in this design thread (legacy-forever,
two-way split, three-way split with a toggle): once there is one implementation, not two, there
is no toggle to build and no legacy finishing path to keep alive for eventual retirement.

### 15.2 What of today's `CNV_CORE` survives

`subworkflows/local/cnv_core/main.nf` today chains `SUBSET_PAIR_VCF → FILTER_VARIANTS →
ITER_ISEC → HETVAR_FILTER → EAGLE_PHASING → INDEX_PHASED → QUERY_HET_AD → AC_CALC` (allelic
branch) and `TANGENT_XY` (total-copy branch, static external PON), converging at `SEGMENT`.

Reading `iconicc-cohort`'s own stage contracts (`R/stages.R`, `R/phasing_vcf.R`,
`docs/allelic-copy-number.md`) shows its allelic stage order is:

```
prepare-sites -> sample-vcf -> merge-cohort -> phase-cohort -> split-phased ->
aggregate-total -> split-total-seg -> allelic-fractions -> segment-allelic -> absolute-cn
```

`stage_sample_vcf` (`R/phasing_vcf.R`) builds each tumor's heterozygous-site VCF directly from
its **allelic-counts file** (het sites intersected against the panel's own usable sites from
`prepare-sites`), then `merge-cohort`/`phase-cohort` phase the whole cohort at once with Eagle2
against the NYGC 30x 1000 Genomes panel. This means `iconicc-cohort` does its own complete,
cohort-wide phasing — it needs no germline VCF and no pre-phased sites from us. It fully
replaces `ITER_ISEC`, `HETVAR_FILTER`, `EAGLE_PHASING`, and `INDEX_PHASED` (the per-pair,
smaller-cohort phasing this repo built), and `TANGENT_XY`/`SEGMENT` are replaced outright by the
`manifest → … → combine` total-copy chain and `segment-allelic`/`absolute-cn`.

What `iconicc-cohort` still needs from us, per tumor, is an **allelic-counts file**: raw,
site-level tumor REF/ALT read depth at confident germline het sites, *before* any binning.
`R/allelic_input.R` already supports two input shapes — `hartwig` (AMBER BAF table, het-called
from the normal channel's BAF/depth) and `gel` (Canvas `VFResults`: six columns `chrom, pos,
ref, alt, count_ref, count_alt`, already het-filtered, tumor REF/ALT counts only, no het-calling
applied).

**`bin/ac_calc.R` does much more than reshape, and almost none of it is still needed.** Reading
it in full: it bins the tumor's read-depth counts into `desired_binsize` windows and normalizes
them (`aggregate_into_bins`, duplicating what total-copy normalization already does elsewhere);
it joins that against the Eagle-phased genotype (`phased_GT`, from our own now-retiring
`EAGLE_PHASING`) to orient each het site's REF/ALT counts onto a haplotype (`AD1`/`AD2`); and it
bins those oriented counts into the *same* windows to produce per-bin allele fractions
(`AF1`/`AF2`) — this is exactly `iconicc-cohort`'s own `allelic-fractions` stage (`docs/allelic-
copy-number.md`: "Allele fractions per bin, joined to total copy"), using `iconicc-cohort`'s own
(cohort-wide, Hartwig-validated) phasing in place of our local Eagle run. **None of the binning,
normalizing, or phase-orienting logic in `bin/ac_calc.R` needs to survive — it is superseded
wholesale by `iconicc-cohort`'s `allelic-fractions`/`segment-allelic` stages**, which do the same
computation from raw per-site counts, downstream of its own phasing. The only genuinely
load-bearing thing this repo still does is the het call itself (confident GT=het & AD≥5 both
alleles, in the normal — see `HETVAR_FILTER` below) plus reading the tumor's REF/ALT depth at
those sites — i.e., exactly the `gel` format's six columns, nothing more.

That raw extraction needs **no R at all**: a single `bcftools query` against `HETVAR_FILTER`'s
output, scoped to the tumor sample —

```
bcftools query -s "$tumor_sm" -f '%CHROM\t%POS\t%REF\t%ALT{0}\t[%AD{0}]\t[%AD{1}]\n' "$het_vcf"
```

— emits `chrom, pos, ref, alt, count_ref, count_alt` directly, matching the `gel` format
verbatim (confirm the header-row/no-header expectation and multi-allelic `ALT{0}` handling
against `.read_allelic_gel` before relying on this — `R/allelic_input.R` renames columns by
*position*, not by header text, which is promising but not yet verified against a real file).
So **no cross-repo change to `iconicc-cohort`'s `R/allelic_input.R` is needed either** — reusing
the existing `gel` branch verbatim removes that item from §15.7's open list entirely.

So the het-calling half of today's chain — determining which germline sites are heterozygous
from the joint VCF, then reading tumor depth at them — still belongs to this repo, as
**bcftools-only** Nextflow processes (see §15.6), now considerably thinner than today's:
`SUBSET_PAIR_VCF` and `FILTER_VARIANTS` survive unchanged (pair subsetting, depth pre-filter).
`HETVAR_FILTER` survives unchanged (the authoritative het call: `GT=het` and `AD≥5` on both
alleles, in the normal) — this was wrongly listed as retiring in an earlier draft of this
section; it is the one step nothing downstream replaces. `ITER_ISEC` (the 1000G-panel site
intersection) becomes **optional**, not required: `iconicc-cohort`'s own `prepare-sites`/
`sample-vcf` stages re-intersect against the same panel internally regardless of what we send,
so `ITER_ISEC` buys only a possible performance win (fewer rows reaching the per-sample query
and the handoff to `iconicc-cohort`), not correctness — see §15.7 for the open question of
whether to keep it. `EAGLE_PHASING`, `INDEX_PHASED`, `QUERY_HET_AD` (in its current three-file,
per-chromosome form), and `AC_CALC`/`bin/ac_calc.R` do not survive, replaced by the one-line
query above, run once per tumor (per chromosome group if scattering is kept) and concatenated.

### 15.3 Read-counts input compatibility

`iconicc-cohort`'s total-copy chain (`manifest → read-counts → …`) reads raw GATK
`CollectReadCounts` TSVs directly (`R/read_counts.R:read_gatk_counts`, `skip = 'CONTIG'`,
columns `CONTIG/START/END/COUNT`) — the same format this repo's `SAMPLE_READ_COUNTS` module
already produces and that `bin/tangent.R` already consumes. The `DESCRIPTION` file states the
package normalizes "from GATK CollectReadCounts coverage" directly, consistent with this.
**Verified** against a real run's output (Cirro dataset `7f8935b2-b9fd-46e5-ae2b-8fd8c75e3981`,
`data/gather_read_counts/*_counts.txt`): the file's header row, after the SAM-style `@HD`/`@SQ`
block, is `CONTIG\tSTART\tEND\tCOUNT` — an exact match to `read_gatk_counts`'s `skip = 'CONTIG'`
contract, not merely a plausible inference from shared authorship.

### 15.4 Two-phase pipeline split

**Phase 1 — `joint_genotyping`.** `SAMPLESHEET_TO_PAIRS → SAMPLE_READ_COUNTS →
SAMPLE_GERMLINE_CALLING → JOINT_GENOTYPING`, as today, except its own launch-time input also
moves onto Cirro Sheets: the flat CSV samplesheet described in §11.2 (`patient, sample, sex,
status, cram, crai, …`) becomes a project Sheet instead of a per-run uploaded file, so rows can
be added as new samples arrive rather than hand-assembling a CSV per launch. `structuredInputs`
(§13) still supplies the launch form, importing its rows from that Sheet rather than from a
one-off file. On completion, Phase 1 writes one row per subject to a **second** Cirro project
Sheet: participant ID, sex, tumor/normal read-counts paths, joint VCF path. Cirro Sheets (not
`structuredInputs`, which only consumes a sheet or dataset picker — it does not accumulate
across runs on its own) are the accumulation mechanism for this second sheet too, so the cohort
sample sheet grows automatically as subjects are processed, with no manual backfill step once a
cohort matures. This also decouples cadence: Phase 1 runs per-subject as data arrives; Phase 2
reruns against however much of the Sheet is accumulated when the colleague chooses to run it.

**Implemented so far (§13.2): only the launch-time `structuredInputs` table itself** — each row's
`cram`/`crai` cells are file pickers over the whole project, replacing the broken
`preprocess.py`/select-mode auto-discovery. **Not yet built**: the persistent, importable project
Sheet described above (so a launch still means filling the table per-run, not picking up rows
Phase 1 itself accumulated) and the completion-sheet writer in the next paragraph — both remain
open, see §15.7.

**Writing rows is not something the pipeline does itself.** Checked against Cirro's own
documentation (`docs.cirro.bio/apps/overview/`): a Dataset App — what a Nextflow pipeline run
is, from Cirro's point of view — runs sandboxed inside Cirro with only the viewing user's
download access and explicitly "cannot call the Cirro API, read sheets, run pipelines, open
workspaces, or change any data." Writing a Sheet row needs a registered **OAuth custom-
integration app** — code that runs on its own infrastructure, outside Cirro, under its own
registered, admin-approved identity, calling the Cirro API/Python SDK. So Phase 1 does **not**
write its own completion row as a pipeline step; a separate small external script/service,
watching for completed Phase 1 datasets and appending their row via the SDK, does. **The exact
SDK call is now confirmed**, read directly from the installed `cirro` Python SDK
(`cirro/sdk/sheet.py`, `cirro/sdk/project.py`): `project.get_sheet_by_name("<sheet>")` returns a
`DataPortalSheet`, and `sheet.insert_rows([{"column": "value", ...}])` appends rows, each a plain
dict of column name to value — e.g. `sheet.insert_rows([{"participant_id": p, "sex": s,
"tumor_counts": t_path, "normal_counts": n_path, "joint_vcf": vcf_path}])`. What still isn't
settled is what triggers that external script — a webhook on dataset completion, a poll, or a
manual step — see §15.7.

**Phase 2 — new `iconicc-cohort` wrapper pipeline.** A new Nextflow subworkflow/pipeline
decomposing `iconicc-cohort`'s CLI stages into processes, the same way `TANGENT_XY` and
`SEGMENT` wrap `bin/tangent.R`/`bin/segment.R` today: each per-chromosome/per-sample stage
(`manifest`, `read-counts`, `sample-stats`, `prepare`, `svd`, `project`, `evaluate`, `segment`,
`combine`, `prepare-sites`, `sample-vcf`, `merge-cohort`, `phase-cohort`, `split-phased`,
`aggregate-total`, `split-total-seg`, `allelic-fractions`, `segment-allelic`, `absolute-cn`)
becomes a Nextflow process or a scattered group of them, driven by the Cirro project Sheet as
its sample sheet input. A thinner, retargeted `QUERY_HET_AD`/`AC_CALC` (see §15.2) runs ahead
of Phase 2 — either as a tail of Phase 1 or as Phase 2's own first stage — to produce each
tumor's allelic-counts file from the joint VCF plus per-sample read counts.

This keeps the earlier two-phase intuition from this design thread (a shared upstream stage
feeding a replaceable CNV finishing stage) but resolves it to two phases, not three — because
there is only one CNV implementation now, not a legacy/cohort fork to keep separate.

### 15.5 Human-in-the-loop k-selection checkpoint (new operational step)

`iconicc-cohort`'s total-copy chain is not fully automatic end to end: **two-phase k-selection**
requires a human to inspect `04_evaluation/sn_summary_genome_<bin>kb.tsv` (signal/noise/SNR per
compartment, per candidate SVD rank `k`) and choose `segment.k_autox`/`segment.k_chry` before
`segment` will run — `run-all` **errors at `segment`** if `k` is not already set, by design
(`docs/total-copy.md:§Two-phase k-selection`). Today's pipeline has no equivalent manual gate
anywhere. Phase 2 needs this reflected as a real two-stage Cirro launch (`run-all --through
evaluate`, human reviews, then `run-all --from segment`) or an explicit pause/resume point in
the wrapper, not glossed over as if it were a single automatic run. This is new process, not an
implementation detail — the colleague who owns `iconicc-cohort` validation already does this
inspection manually and should define what "good enough to segment" looks like for this cohort.

**Decided for v1**: `segment.k_autox`/`segment.k_chry` take a **config default**, not a
per-run manual pick — no automated elbow-style best-`k` detection from `sn_summary` yet. Always
leave the manual override available: rerunning `run-all --from segment` with a different `k` is
cheap (§15.4's stage order already makes this a plain rerun, not a new design). Whether an
automatic elbow-plot-style `k` selection is worth building is deferred until there is a real
run's `sn_summary` to look at — not decided analytically.

### 15.6 Dependency model

`iconicc-cohort` is pinned as an external package/container dependency, not vendored into this
repo's source tree. Decided concretely: **this repo stops keeping R scripts in `bin/` for CNV
entirely and uses `iconicc-cohort`'s own Rscripts exclusively**, run from a single Docker image
the colleague builds from the `iconicc-cohort` repo and publishes to this org's ECR.

`iconicc-cohort` (`github.com/beroukhim-lab/iconicc-cohort`) is currently **private**. Until it
is made public, this repo's only dependency on it is the ECR image reference — no git submodule,
since a submodule pointing at a private repo breaks for any clone (CI included) that lacks
access to it. Once `iconicc-cohort` goes public, add it as a **git submodule**, pinned to a
specific commit, so its source, docs, and R tests are browsable from inside this repo's
checkout — the runtime dependency stays the ECR image either way; the submodule is for source
visibility, not for building the image from this repo. This is a scheduling dependency on the
colleague's own timeline for making the repo public, not something this repo can act on
unilaterally.

`params.cnv_r_container`
(this repo's own R container, see §7) retires along with the three R scripts it ran
(`bin/tangent.R`, `bin/segment.R`, `bin/ac_calc.R`), which are deleted outright, not kept
around as dead code. Every Phase 2 process that needs R runs the colleague's ECR image and
calls into `iconicc-cohort`'s CLI (`iconicc-cohort <stage> --config …`) or its exported R
functions directly — this repo authors no new R of its own for CNV math.

The processes that remain in §15.2's retained het-calling chain (`SUBSET_PAIR_VCF`,
`FILTER_VARIANTS`, the reduced site-list step, `QUERY_HET_AD`) stay on the existing
`bcftools` biocontainer (see the module listing in §15.2) — they are shell/`bcftools`, not R,
so this decision does not touch them.

Still outstanding: the ECR image's build/publish/versioning process (whose CI builds it, how
this repo pins a specific tag/digest the way it pins other containers, see §7), and the cross-repo
contribution of the new allelic-counts input-format branch in `iconicc-cohort`'s
`R/allelic_input.R` (§15.2) — both need the colleague conversation and are named here, not
resolved.

### 15.7 Open items

- **Verify the `gel`-format handoff against a real file** (§15.2): confirm `bcftools query`'s
  one-line output is accepted by `.read_allelic_gel` as-is (header row or none, `ALT{0}` on
  multi-allelic sites, chromosome naming) before an implementation plan relies on it.
- **Keep or drop `ITER_ISEC`** (§15.2): the 1000G-panel site intersection is no longer needed
  for correctness (`iconicc-cohort` re-intersects against its own panel internally), only
  possibly for performance. **Not coupled to `total_copy.source: external` vs. `internal`** —
  checked `iconicc-cohort`'s docs directly: every `external`/`internal` mention
  (`docs/allelic-copy-number.md:§Total copy: internal or external`, `docs/configuration.md`) is
  scoped to the total-copy bins/segments handoff (`aggregate-total`/`split-total-seg`) and never
  to `prepare-sites`/`sample-vcf`/phasing. The total-copy PON (panel of normals, for TangentXY's
  SVD) and the 1000G genotypes panel (for phasing site intersection) are two unrelated "panels";
  bootstrapping with an external PON for total copy has no bearing on whether `ITER_ISEC` is
  needed for the allelic chain. **Real-data timing now in hand**, pulled from this repo's own
  last production run on Cirro (dataset `7f8935b2-b9fd-46e5-ae2b-8fd8c75e3981`, trace/tasks
  summaries): with the scatter-gather design already live (8 chromosome-group chunks), `ITER_ISEC`
  ran a median 737 s / p95 860 s per chunk, and `EAGLE_PHASING` a median 670 s / p95 1,990 s per
  chunk — consistent with PR #1's own sequential-chromosome figures (63.7 min / 65.7 min total)
  once divided across 8 parallel chunks. This is wall-clock-per-chunk, not the row-count
  comparison a keep/drop decision also wants — that still needs its own check once a test run
  exists with `ITER_ISEC` actually skipped.
- **Does the retained het-calling chain still need per-chromosome-group scattering** (§14):
  `ITER_ISEC` and `EAGLE_PHASING` — the two steps that actually justified scattering against the
  1000G panel and Eagle2 — are gone or optional. Per PR #1's own real-run timing data, those two
  steps were also the *only* slow part of the old chain (63.7 min and 65.7 min respectively for
  all 23 chromosomes sequentially); `HETVAR_FILTER`/`INDEX_PHASED` stayed single-task deliberately
  at 3.8 min/0.8 min combined, on the judgment that scattering them would cost more in overhead
  than it saves. With `ITER_ISEC`/`EAGLE_PHASING` gone or optional, the remaining chain
  (`SUBSET_PAIR_VCF`/`FILTER_VARIANTS`/`HETVAR_FILTER` plus the new one-line `bcftools query`)
  was never the slow part — real evidence leans toward dropping scattering here entirely, not
  carrying it forward speculatively. Still needs its own scoping pass, informed by the
  `ITER_ISEC` question above, before an implementation plan is written.
- **Phase 2 Nextflow process granularity**: leaning toward mirroring today's convention — one
  process (or scattered group) per `iconicc-cohort` CLI stage, the way `TANGENT_XY`/`SEGMENT`
  wrap `bin/tangent.R`/`bin/segment.R` today — but open to a coarser grouping if that proves
  simpler once the stage list (§15.4) is actually wired up.
- **Cirro Sheet schema, for both sheets** (§15.4): exact columns for the Phase 1 launch-input
  sheet (a persistent, importable Sheet — distinct from the per-run `structuredInputs` table now
  implemented, §13.2) and the Phase 1-completion/Phase-2-input sheet — not yet designed. **Partial
  progress**: `defaultSourceFile: "samplesheet.csv"` is now wired (§13.2), so an input dataset
  prepared with a correctly-filled `samplesheet.csv` alongside its BAM/CRAM files populates the
  launch form without the broken per-file auto-fill — but something still has to assemble and
  keep that CSV current for each dataset by hand. The persistent, auto-accumulating Sheet (so
  nobody maintains it manually) is the part still open. (An earlier note here about a
  `paired_dnaseq` Sheet in this project turned out to be test data, not a real precedent —
  disregard.)
- **The external completion-sheet writer** (§15.4): confirmed it cannot be a pipeline step (a
  Cirro Dataset App cannot call the Cirro API at all); needs its own small OAuth
  custom-integration app/script. **The exact SDK call is now confirmed** (see §15.4) —
  `project.get_sheet_by_name(...)` then `sheet.insert_rows([{...}])`, read directly from the
  installed `cirro` SDK source. Still open: what triggers the script — a webhook on dataset
  completion, a poll, or a manual step after each Phase 1 run.
- **ECR image build/publish/versioning** (§15.6): still needs the colleague conversation; blocks
  pinning a specific tag/digest for Phase 2's processes the way this repo pins other containers.
- **`iconicc-cohort` going public, and adding it as a git submodule** (§15.6): depends on the
  colleague's own timeline, not this repo's work; until then this repo depends on it only
  through the ECR image.
- **Cohort-size bootstrap mechanics**: when a cohort is considered large/diverse enough to switch
  `total_copy.source` from `external` to `internal` (self-built panel) for a given run — a
  judgment call for whoever operates this pipeline, not something to hardcode a threshold for.
- **GEL's Singularity/LSF deployment notes** (`docs/deployment-gel.md`) are a precedent for
  running `iconicc-cohort` at cohort scale, not a constraint on this port, which stays on AWS
  Batch per the earlier HealthOmics-vs-Batch discussion in this thread.
