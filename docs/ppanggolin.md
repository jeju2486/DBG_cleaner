# Fixed species map with PPanGGOLiN

This is an experimental alternative to the Panaroo workflow. It uses
[PPanGGOLiN panrgp](https://ppanggolin.readthedocs.io/en/latest/user/RGP/rgpPrediction.html)
to establish a panel and [projection](https://ppanggolin.readthedocs.io/en/latest/user/projection.html)
to annotate additional isolates against it. The integration targets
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

| S. aureus inputs under ROOT | Default |
|---|---|
| Panel annotations | saureus_benchmark/prokka_gffs |
| Panel DNA | saureus_benchmark/filtered_fna |
| Query annotations | panaroo_saureus_output/bakta if present, otherwise panaroo_saureus_output/panaroo_gff |
| Query DNA | Embedded GFF FASTA, otherwise assemblies/saureus |

```bash
THREADS=24 bash scripts/zoo-ardbeg/run_ppanggolin.sh saureus all
THREADS=24 bash scripts/zoo-ardbeg/run_ppanggolin.sh saureus_benchmark all
THREADS=24 bash scripts/zoo-ardbeg/run_ppanggolin.sh neisseria all
THREADS=24 bash scripts/zoo-ardbeg/run_ppanggolin.sh klebsiella all
```

Each command runs independently. Both S. aureus commands share the same
`dbg_species_maps/saureus/v1/` map. Either can build it first. The benchmark
command also uses the benchmark GFF and FASTA folders for its query and
writes to `dbg_ppanggolin_output/saureus/v1/saureus_benchmark/`. Matching
panel isolates reuse their existing family tables. This is an in-panel
comparison, so it cannot measure performance on held-out isolates.

For `neisseria` (N. gonorrhoeae) and `klebsiella` (K. pneumoniae), the first
map build downloads up to 50 current, annotated, complete RefSeq assemblies
with FASTA and GFF3 using [NCBI Datasets](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/api/rest-api/).
No extra CLI is required. The runner excludes assemblies flagged as atypical,
prefers reference assemblies and spreads the remaining selections across
BioProjects using a deterministic ordering of accessions. The limit bounds
download size. This is a starter panel with no guarantee of lineage coverage.
Use `--panel-manifest` for a curated or offline panel.

The runner caches the inputs and `manifest.tsv` under
`assemblies/reference/panels/<species>/<version>/`. Reuse the same map
release across cohorts. Fresh downloads can differ as NCBI changes.
Queries use `panaroo_<species>_output/bakta` if present, otherwise
`panaroo_<species>_output/panaroo_gff`. DNA comes from the embedded FASTA,
`assemblies/<species>/` or a matching FNA beside the GFF.

The wrapper defaults to 24 threads and the parent of the clone as ROOT.
An absolute ROOT overrides this. The installed equivalent is
`dbg-cleaner-ppanggolin saureus all --threads 24` from the dataset root.
The existing repository wrapper accepts `--ppanggolin` as its **first** argument.
The PPANGGOLIN environment variable can specify an executable path. The
active environment must also provide the external tool's dependencies.

| Stage | Action |
|---|---|
| map | Build the panel once or verify an existing release |
| project | Ensure the map exists, project, build the graph and export masked carriage |
| all | Include alignment, profile filtering, preview and SVG export through the viewer |

The stages automatically reuse compatible products. MAF defaults to 0.05,
minimum call rate to 1.0. Use a separate collection name for each dataset.

## Other panels and queries

Use the existing DBG tab-separated manifest with a header containing
`sample`, `assembly`, `gff` and optional `circular`. Paths are relative
to the manifest. Repeat the GFF path in the assembly column for embedded
FASTA. List circular contig IDs separated by commas. Directory discovery
also recognizes full-length GFF region records with Is_circular=true.
Use simple unique sample names containing letters, digits, dots, underscores
and hyphens. External manifests must use the original assembly contig IDs.
The adapter requires GFF3 and DNA even though PPanGGOLiN supports additional
formats.

```bash
bash scripts/zoo-ardbeg/run_ppanggolin.sh saureus map --panel-manifest panel.tsv
bash scripts/zoo-ardbeg/run_ppanggolin.sh saureus all --manifest cohort.tsv --collection cohort-b
```

Species outside these presets require a panel manifest on first use. The environment
equivalents are PANEL_MANIFEST and MANIFEST. GFF_DIR and ASSEMBLIES override
query directory discovery. Keep map versions distinct using `--map-version v2`
for a changed panel. Once published, a map is reused even if the discovery
folders change. Supplying a different explicit panel for an existing
version is rejected. Panel members included in the query reuse their
training table only when the original sample fingerprint matches.

## Outputs

- `dbg_species_maps/<species>/<version>/` contains pangenome.h5, panel tables
  and map.json. Keep this directory together. Copy the same release for
  cross-site comparisons. Rebuilding from scratch can change family IDs.
- `dbg_ppanggolin_output/<species>/<version>/<collection>/` contains the
  projection tables, graph, carriage, and for all runs the analysis and
  overview.html. The default version is v1 and collection is the species name.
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
   panel genome as a fixed display axis. Regional features share interval
   midpoints. Other replicons and unmatched positions remain accessible in
   the graph. An explicit `--reference` requests the existing separate
   chromosome projection instead. No plotting coordinate changes calls.

This is a heuristic for region identity. Compare shared isolates across
collections and held-out complete versus fragmented assemblies before
considering a switch from the Panaroo workflow. Report unresolved copies
separately from incorrect placements. The automated fixture simulates
external PPanGGOLiN output and tests DBG cleaner's processing of it.
