# Independent dataset maps with PPanGGOLiN

This is an experimental alternative to the Panaroo workflow. It uses
[PPanGGOLiN panrgp](https://ppanggolin.readthedocs.io/en/latest/user/RGP/rgpPrediction.html)
to learn families and landmarks independently from each dataset. DBG cleaner
uses the training tables directly for those same isolates. The integration targets
[PPanGGOLiN 2.3.3](https://github.com/labgem/PPanGGOLiN/tree/2.3.3).
It does not require Panaroo results or unitigs.

## Run on Linux

From the clone under the dataset root, use an environment with PPanGGOLiN
and DBG cleaner. For a separate environment, run

```bash
conda create -n dbg-ppan -c conda-forge -c bioconda python=3.11 ppanggolin=2.3.3 pip
conda activate dbg-ppan
python -m pip install -e .
```

Local discovery uses **every GFF** in the input folder. Check the species and
completeness of the local benchmark before building its map. For the same
cohort and ordering as an earlier run, supply its manifest explicitly.

| Dataset | Input directories under ROOT |
|---|---|
| saureus | panaroo_saureus_output and assemblies/saureus |
| saureus_benchmark | saureus_benchmark/prokka_gffs and saureus_benchmark/filtered_fna |
| neisseria | panaroo_neisseria_output and assemblies/neisseria |
| klebsiella | panaroo_klebsiella_output and assemblies/klebsiella |

```bash
THREADS=24 bash scripts/zoo-ardbeg/run_ppanggolin.sh saureus all
THREADS=24 bash scripts/zoo-ardbeg/run_ppanggolin.sh saureus_benchmark all
THREADS=24 bash scripts/zoo-ardbeg/run_ppanggolin.sh neisseria all
THREADS=24 bash scripts/zoo-ardbeg/run_ppanggolin.sh klebsiella all
```

Run in any order. Each command trains on its own dataset. No command
downloads a training panel. For the three Panaroo input directories the
runner reads the `bakta` subdirectory if present, otherwise `panaroo_gff`.
DNA comes from embedded FASTA, the assemblies directory or a matching FNA
beside the GFF. The benchmark uses its paired local GFF and FASTA files.

For a comparison between independently trained maps, match gene sequences
and conserved neighbours across collections. Family and locus identifiers
are local to each map. The default display axes can differ, particularly
for fragmented assemblies. Add `--reference` to both S. aureus commands for
a common plotting chromosome. It has no role in training or assignment.

The wrapper defaults to 24 threads and the parent of the clone as ROOT.
An absolute ROOT overrides this. The installed equivalent is
`dbg-cleaner-ppanggolin saureus all --threads 24` from the dataset root.
The existing repository wrapper accepts `--ppanggolin` as its **first** argument.
The PPANGGOLIN environment variable can specify an executable path. The
active environment must also provide the external tool's dependencies.

| Stage | Action |
|---|---|
| map | Learn a map from the dataset or verify an existing release |
| project | Ensure the map exists, build the graph and export masked carriage |
| family | Read an existing regional run and write family calls, alignments, profiles and comparison |
| all | Run both the regional workflow including the viewer and the family analysis |

The stages automatically reuse compatible products. MAF defaults to 0.05,
minimum call rate to 1.0. A changed training set, assembly, annotation,
circularity declaration or PPanGGOLiN version requires a new `--map-version`.
Use the same inputs for the map and subsequent analysis stages.

## Family evidence and eligibility

With an existing `project` or `all` result, run this from the clone

```bash
THREADS=24 bash scripts/zoo-ardbeg/run_ppanggolin.sh saureus --re-run --compact
```

This command uses the saved regional files. It needs neither raw assemblies
nor a new PPanGGOLiN run. For nondefault layouts pass the same collection,
map version and panel options used to select the run. It inherits the
regional analysis thresholds if present, unless overridden. It checks map
identity, sample order, matrix hashes and available receipts. Family
outputs go to `family/` under the run directory. That directory has its own
receipt. Changing MAF or call rate reuses the family alignments.

Both `all` and `--re-run` regenerate `overview.html` and `overview_data/`
with the current peak scaling and overlap controls, even on a cache hit.
The viewer uses the regional graph and its regional SNP and profile counts
when available. Repeat `--reference` for an explicit reference axis.
If a moved run lacks its regional receipt, `--re-run` writes the viewer
under `preview/` to preserve untracked files. Use plain `family` to skip rendering.

`--re-run` resumes family analysis without rebuilding the regional graph,
even with `all`. It stops if the
regional output is missing. It reuses the previous family thresholds when
available. For a calibrated run, supply the previous `--family-eligibility`
file again. Without family results, the first pass computes them once.

`--compact` verifies and packs the generated family alignment files into
`family/alignments.zip` before removing their loose copies. Subsequent runs
can filter directly from the archive. Keep it and both hidden receipts.
The saved regional graph and analysis files stay unchanged on `--re-run`.

### How to interpret the files

- `carriage_states.tsv` is the primary observation matrix. A reliable
  PPanGGOLiN CDS match anywhere gives **1**, including an occurrence without
  a regional assignment. Strand and intact sequence are required. A tied
  position or unknown region alone does not disqualify a match. Fragmentary,
  ambiguous, pseudogene or conflicting evidence alone gives **NA**.
  Detection describes an annotated family, without establishing function.
- Without external validation, **0** is a conservative inference. The family
  must have at least one represented locus, all its represented loci must
  have callable negative evidence, and no candidate or reliable hit may
  conflict. A family with no mapped locus still retains reliable positives.
  Unobserved regions and new insertion sites remain limitations.
- `carriage.tsv` contains positive bits. Use `carriage_callable.tsv` to
  distinguish zero from NA. `regional_negative.tsv` records the conservative
  negative evidence and `uncertain.tsv` flags questionable or competing hits.
  A reliable positive can coexist with a questionable additional copy.
- `families.tsv` maps the family feature ID to its PPanGGOLiN family and
  regional locus IDs. `copy_counts.tsv` counts matched CDS records including
  flagged ones. A split gene can generate more than one record. Query-only
  labels without a stable panel family remain on the regional paths.
- `alleles.tsv.gz` records exact sequence presence, including repeated copies.
  `allele_index.tsv` links each allele to the original oriented sequence ID
  in `graph/graph.json`. `allele_callable.tsv` requires one reliable CDS
  anywhere in the sample and no competing evidence. Identical copies retain
  their sequence and count but are excluded from single-copy comparisons.
- `alignments/` and `analysis/` use the same alignment and filtering rules
  as the regional workflow. Their locus IDs refer to family features.
  Profiles use all call-rate-passing variable SNP columns before independent
  SNP and profile frequency filtering. The viewer and KOVAR inputs remain
  regional. No family occurrence acquires an inferred physical coordinate.

### Association support

Counting positives anywhere while only counting well-covered negatives
can distort estimated prevalence. For the default comparison,
`association_callable.tsv` requires regional callability at every represented
locus for both states. This conservative comparison can still lose information
in fragmented samples. A recovered positive remains in the observation
matrix even when excluded from that comparison.

For a calibrated comparison, supply `--family-eligibility eligibility.tsv`
to `family` or `all`. This optional TSV starts with `map_id`, `family` and
one column per isolate in exact graph order. Use the full map ID and the
PPanGGOLiN family name from `families.tsv`. Set 1 only where an independently
validated detection procedure supports either outcome for that family and
sample. Set 0 otherwise. Omitted families have no eligible samples.
This replaces the regional eligibility criterion. An eligible non-detection
without conflicting evidence becomes an inferred zero, even without a
mapped region. Ineligible negatives remain NA and ineligible positives
remain observed but excluded from association support. The mask does not
change the independent sequence calls.

The runner validates the file structure, not the biological calibration.
Determine eligibility independently of the observed carriage outcome, for
example from held-out paired complete and fragmented genomes with matched
annotation conditions. Check family-specific errors and lineage effects.
`sample_qc.tsv` reports graph path count, length, N50 and CDS flags as
diagnostics. N50 alone does not certify absence.

### Default family outputs and visualisation

The PPanGGOLiN runner selects experimental eligibility by default for
`all`, `family` and `--re-run`. Use `--conservative` for the all-regions
rule or `--family-eligibility TSV` for external eligibility. Repeat the
desired option on each invocation. Existing externally calibrated runs
require their original file on resume.

Read **family/current/summary.json** for the selected policy and support.
Use `family/current/carriage_states.tsv` together with
`family/current/association_callable.tsv`. Positive observations outside
the mask are excluded from testing. The original regional files and the
baseline `family/summary.json` retain their previous meanings.

On `all` and `--re-run`, `overview.html` displays family positives as a
percentage of eligible isolates. A missing bar can mean zero or NA.
Inspect the denominator to distinguish them. Family SNP and allele counts
use the independent family sequence analysis. Repeated positions share
family totals. Isolate coordinates still describe the selected regional
locus. Families without regional loci remain in the matrices only.
Plain `family` updates matrices without refreshing the viewer.

### Experimental eligibility without paired calibration

From the clone, run

```bash
THREADS=24 bash scripts/zoo-ardbeg/run_ppanggolin.sh neisseria --re-run --compact
```

For new data use `all`. The conservative comparison stays in `family/`.
The comparison goes to `family/experimental/`. Use a separate collection
for externally calibrated runs. Do not use this estimate as calibration.

The following are provisional screening choices, independent of the MAF
and pair support thresholds. SHA-256 of the sample ID (first eight bytes,
big endian, modulo five) assigns a held-out fold. For each fold use only
the other folds to estimate family length and evidence quality.

* Require 20 intact single-copy carriers in training. At most 5% of training
  samples with any detection or conflict may have conflicting evidence.
* Require the test assembly span to reach 95% of the training median.
  Estimate exposure to breaks as path count times (training 95th percentile
  CDS length in bp minus one) divided by assembly span. Require at most 0.05.
* Exclude conflicting records from both association states. Keep observed
  positives in `carriage_states.tsv` regardless of eligibility. Infer zero
  only for eligible non-detections. Other non-detections remain NA.

Use `association_callable.tsv` with those states. Inspect `samples.tsv` for
span and fold, `evidence.tsv` for training counts and length, and
`summary.json` for paired policy totals on the same samples. The comparison
uses the existing regional graph and family alignments. A cached comparison
can remain after a plain run with unchanged inputs.

Uniform breaks are a simplifying assumption. Span cannot establish genome
completeness, and undetected genes leave no conflict record. Related isolates
can share folds or occur across folds. These checks cannot rule out systematic
missingness. Before adoption compare false absences and induced covariance
in paired complete and fragmented assemblies, including lineage controls.

In `family/summary.json`, compare `regional_support`,
`family_observation_support` and `family_association_support`. Counts refer
to different feature definitions. They describe MAF retention, distinct masks,
40 observations per state and carriage pairs with at least 20 in each of
the four joint cells. These are support checks before distance filtering,
without significance testing. `recovered_positive` counts reliable
family–isolate detections with no positive regional locus for that family.

## Manifests and optional fixed panels

Use the existing DBG tab-separated manifest with a header containing
`sample`, `assembly`, `gff` and optional `circular`. Paths are relative
to the manifest. Repeat the GFF path in the assembly column for embedded
FASTA. List circular contig IDs separated by commas. Directory discovery
also recognizes full-length GFF region records with Is_circular=true.
Use simple unique sample names containing letters, digits, dots, underscores
and hyphens. External manifests must use the original assembly contig IDs.
The adapter requires GFF3 and DNA even though PPanGGOLiN supports additional
formats.

Use `--manifest cohort.tsv` or MANIFEST to select the same samples for
training and analysis. GFF_DIR and ASSEMBLIES override directory discovery.

Only an explicit `--panel-manifest panel.tsv` switches to fixed-panel
[projection](https://ppanggolin.readthedocs.io/en/latest/user/projection.html).
This mode retains the original `<dataset>/<version>` map layout. Supply the option on
every invocation of a fixed-panel experiment. The former PANEL_MANIFEST
environment variable is ignored with a warning.

## Outputs

- `dbg_species_maps/<dataset>/independent/v1/` contains pangenome.h5,
  training tables and map.json. Keep this directory together.
- Default results go directly into `dbg_ppanggolin_output/<dataset>/` for
  both modes. For example, `saureus all` writes
  `dbg_ppanggolin_output/saureus/overview.html` alongside the tables,
  graph, carriage and analysis directories.
- Keep the hidden `.dbg-cleaner.json` receipt with manually moved outputs.
  If left in `v1/<dataset>/` or `independent/v1/`, the runner can recover it
  when the map, inputs and all recorded files match. A conflicting run in
  the flat folder stops the runner before it replaces results.
- Other versions or distinct named collections keep separate nested outputs
  under the dataset directory. Independent runs use `independent/<version>/`
  or `independent-collections/<name>/<version>/`. Fixed panels use
  `<version>/<collection>/`.
- `graph/locus_regions.tsv` identifies the family, regional ID, oriented
  landmarks, panel support and a specific example interval. Coordinates
  from different example contigs should not be compared as a common axis.
- `carriage/carriage_states.tsv` exposes 1, 0 and NA. Use it or intersect
  `carriage/carriage_callable.tsv` with the original binary calls before
  testing. The binary graph matrix alone cannot distinguish unobserved
  regions from absence. Downstream KOVAR is unchanged.

## Biological interpretation

1. Landmark candidates must be persistent and observed once in every
   panel genome. At least one side must have a consistent oriented
   neighbour among the observed contexts. This conservative rule may yield
   sparse landmarks in divergent or poorly annotated panels.
2. Consecutive landmarks on a panel contig define an interval by their
   facing ends. Projection requires that interval on a single query
   contig with unique landmarks and no assembly gap or tied start.
   Reversal preserves the pair. Altered internal order preserves the region
   as long as its boundaries remain the same. Short fragments, rearranged
   boundaries and duplicated landmarks can remain unresolved.
3. Match per-genome PPanGGOLiN table rows to original CDS coordinates and
   strand, including declared circular wraps. Retain original DNA and
   order, count observed occurrences, and preserve partition, RGP and spot
   fields as annotations only. Query-only families keep their projected
   labels and sequences on the paths, without promoting those labels to
   stable cross-cohort features.
4. One regional carriage feature represents a family within an interval.
   Multiple copies in that interval retain distinct occurrence IDs and a
   copy count. Their single-copy allele call is masked. A region without
   informative coverage cannot generate a callable absence. A missing
   landmark is conservatively unknown.
5. The default viewer uses the longest contig of the alphabetically first
   panel genome as a fixed display axis. Within each landmark pair, the
   viewer measures each single-copy gene centre as a fraction of the distance
   between landmark centres, reversing the fraction on reversed paths.
   It projects the median fraction onto the panel interval and uses the median
   observed gene length for the bar width. These estimates reflect gene lengths,
   gaps and overlaps. They need not reproduce any one isolate's gene order.
   Loci without usable offsets remain searchable with their interval only.
   Other replicons and unmatched positions remain accessible in the graph.
   An explicit `--reference` requests the existing separate
   chromosome projection instead. No plotting coordinate changes calls.

This is a heuristic for region identity. Compare shared isolates across
collections and held-out complete versus fragmented assemblies before
considering a switch from the Panaroo workflow. Report unresolved copies
separately from incorrect placements. The automated fixture simulates
external PPanGGOLiN output and tests DBG cleaner's processing of it.
