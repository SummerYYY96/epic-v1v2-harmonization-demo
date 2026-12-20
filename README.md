# EPICv1–EPICv2 methylation probe harmonization demo

This repository is a small, shareable walkthrough of how Illumina MethylationEPIC v1 and v2 beta-value matrices can be placed on one probe set. It is a process demo for discussion, and it contains no patient or study-sample data.

The scientific problem is simple to state and awkward in practice: the two array versions do not use the same probe identifiers, and EPICv2 often measures the same CpG with more than one replicate probe. Harmonization chooses one EPICv2 probe for each EPICv1-compatible target, renames that probe to the EPICv1 ID, and then combines the sample columns.

Probe annotation comes from the public Peters et al. 2024 manifest. Beta values in the runnable demo are synthetic.

## Why the arrays cannot be stacked directly

| Array | Typical row name | Meaning |
| --- | --- | --- |
| EPICv1 | `cg00002033` | One probe ID per CpG target |
| EPICv2 | `cg00002033_TC11` | Same target, plus a replicate suffix |

A direct row-name join fails. Even after stripping the suffix, some EPICv1 targets map to two or three EPICv2 replicates. Those replicates are not interchangeable: Peters et al. 2024 published replicate-level recommendations for sensitivity, precision, and overall probe quality.

This demo therefore uses a two-stage design:

1. **Build a static reference once** from the public Peters et al. manifest.
2. **Merge later** by looking up that reference. The merge step uses the stored mapping as the source of truth.

```text
Peters et al. 2024 manifest
            |
            v
   choose one EPICv2 IlmnID
   per EPICv1-compatible CpG
            |
            v
   static reference table
   IlmnID  <->  EPICv1probeID
            |
            +------------------+
            |                  |
     EPICv1 betas        EPICv2 betas
     rows = cg########   rows = cg########_XX##
            |                  |
            |                  v
            |         keep selected IlmnIDs
            |         rename rows to EPICv1 IDs
            |                  |
            +--------+---------+
                     v
              merged beta matrix
              rows = EPICv1 probe IDs
              columns = v1 samples + v2 samples
```

## What the demo contains

```text
epic-v1v2-harmonization-demo/
  README.md
  data/
    example_manifest.csv                 small public excerpt, bundled
    12864_2024_10027_MOESM4_ESM.csv      full public manifest, downloaded
    README.md
  scripts/
    00_download_manifest.R               fetch the public Peters et al. file
    01_build_reference.R                 score replicates and write the static map
    02_merge_betas.R                     rename, align, and column-bind beta matrices
    run_demo.R                           walkthrough with synthetic betas
  output/                                created when the demo is run
```

The full manifest is public, about 1.2 GB, and too large to store in this GitHub repository. The scripts accept either the full file or the bundled excerpt.

## Download the real Peters et al. 2024 manifest

```bash
Rscript scripts/00_download_manifest.R
```

That script saves the file as `data/12864_2024_10027_MOESM4_ESM.csv`.

You can also download Additional file 4 yourself:

- Article and supplementary files: [https://doi.org/10.1186/s12864-024-10027-5](https://doi.org/10.1186/s12864-024-10027-5)
- Direct CSV: [12864_2024_10027_MOESM4_ESM.csv](https://static-content.springer.com/esm/art%3A10.1186%2Fs12864-024-10027-5/MediaObjects/12864_2024_10027_MOESM4_ESM.csv)
- Figshare record: [https://doi.org/10.6084/m9.figshare.26689694](https://doi.org/10.6084/m9.figshare.26689694)

If you download the file by hand, keep the original filename and place it in `data/`.

## How a replicate is chosen

Most EPICv1-compatible targets appear once in the EPICv2 manifest. Those rows are kept as-is. Rows with `EPICv1probeID = NA` are EPICv2-only probes and are left out of the v1-compatible reference.

When the same `Name` / `EPICv1probeID` appears more than once, the candidate replicates are scored with the published fields:

- `Rep_results_by_NAME`
- `Rep_results_by_SEQUENCE`
- `Rep_results_by_LOCATION`

A replicate must have all three fields filled before it can be scored. Each field contributes +1 when it is one of:

- Best sensitivity
- Superior probe
- Best precision
- Best precision by group mean

The ranking is:

1. Unanimous Best sensitivity or Superior probe across all three fields
2. Highest recommendation score
3. `IlmnID`, as a deterministic tie-breaker

The stored label `default_selected_manifest_order` is kept for continuity with the research reference. Remaining score-0 ties are broken by `IlmnID`.

The selected row is stored with a `selection_reason`:

| `selection_reason` | Meaning |
| --- | --- |
| `unique_manifest_row` | Only one EPICv2 row exists for this target |
| `unanimous_sensitivity_or_superior` | All three fields are Best sensitivity or Superior probe |
| `highest_positive_recommendation_score` | At least one positive recommendation, but not the unanimous top tier |
| `default_selected_manifest_order` | Recommendations exist, but every remaining replicate scores 0 |

Two edge cases are written to metadata rather than left implicit:

- **Excluded targets.** Every replicate is missing at least one recommendation field, so the target cannot be scored and is omitted from the reference.
- **Default-selected targets.** The publication labels are typically `Insufficient evidence`. One probe is still kept so the CpG remains usable, and the choice is marked as low-confidence.

On the full public manifest, this procedure produces 721,654 one-to-one mappings from 721,745 EPICv1-compatible targets: 718,114 unique rows, 3,349 scored duplicate winners, 191 default-selected duplicates, and 91 excluded duplicates. Those counts describe probe annotation, not study samples.

## How the merge works

`merge_epicv1v2_betas()` expects:

- EPICv1 betas with EPICv1 probe IDs as row names
- EPICv2 betas with full `IlmnID` values as row names
- a reference table with `IlmnID` and `EPICv1probeID`

It then:

1. Keeps the EPICv2 rows listed in the reference
2. Renames those rows to the matching EPICv1 probe IDs
3. Aligns the two matrices
4. Column-binds EPICv1 samples and EPICv2 samples

The default join is `inner`: a probe is kept when it is present in both harmonized matrices. Extra EPICv2 replicates, EPICv2-only probes, and excluded targets drop out of the merged table. Provenance columns in the reference are ignored at merge time.

The merge script accepts a reference built from either the excerpt or the full public manifest.

## Run the demo

R 4.x is enough. The scripts use base R only.

Quick run with the bundled excerpt:

```bash
cd epic-v1v2-harmonization-demo
Rscript scripts/run_demo.R --example
```

Full public-manifest run:

```bash
Rscript scripts/00_download_manifest.R
Rscript scripts/run_demo.R
```

If the full file is already in `data/`, `run_demo.R` uses it automatically. The walkthrough then:

1. Builds the static reference from the chosen manifest
2. Creates synthetic EPICv1 and EPICv2 beta matrices for a small set of real probe IDs
3. Merges those matrices with the reference
4. Prints a toy paired comparison of `demo_A_v1` and `demo_A_v2`

The synthetic matrices keep the selected replicate near the matching EPICv1 baseline and shift the unused replicates away. After harmonization, the paired demo samples therefore agree on the shared probe IDs. That comparison illustrates the join. The beta values are invented.

You can also run the two stages separately:

```bash
Rscript scripts/01_build_reference.R
Rscript scripts/02_merge_betas.R \
  --v1 output/synthetic_epicv1_betas.csv \
  --v2 output/synthetic_epicv2_betas.csv \
  --reference output/epicv1v2_reference.csv \
  --output output/merged_betas.csv
```

Useful flags:

```bash
Rscript scripts/01_build_reference.R --manifest data/12864_2024_10027_MOESM4_ESM.csv
Rscript scripts/01_build_reference.R --example
Rscript scripts/run_demo.R --manifest /path/to/12864_2024_10027_MOESM4_ESM.csv
```

## What this demo leaves out

The original research workflow also included array preprocessing, sample QC, and later comparison of combined matrices. Those steps used study sample sheets and measured beta matrices, so they are omitted here. The shareable piece is the harmonization logic: public probe annotation in, static map out, then a deterministic merge.

## Citation

Peters TJ, Meyer B, Ryan L, et al. Characterisation and reproducibility of the HumanMethylationEPIC v2.0 BeadChip for DNA methylation profiling. *BMC Genomics*. 2024;25:251.  
DOI: [10.1186/s12864-024-10027-5](https://doi.org/10.1186/s12864-024-10027-5)

The expanded EPICv2 manifest is Additional file 4 from that publication.
