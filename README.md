# DBG cleaner

Build an occurrence-supported pangenome graph from a fixed PPanGGOLiN map
or Panaroo family membership, sample annotations and assemblies. A gene can be carried by every isolate
and still have multiple alleles. A short sequence match can support several
alleles without establishing any full allele.

This is a standalone research prototype. It does not prune a de Bruijn graph,
run association tests, or read or update KOVAR checkpoints.

## Independent dataset maps (experimental)

For comparing independent collections, see the [PPanGGOLiN guide](docs/ppanggolin.md).
From a clone under the dataset root, with PPanGGOLiN 2.3.3 and DBG cleaner
installed, run each dataset separately.

```bash
THREADS=24 bash scripts/zoo-ardbeg/run_ppanggolin.sh saureus all
THREADS=24 bash scripts/zoo-ardbeg/run_ppanggolin.sh saureus_benchmark all
```

Each command learns its own map from its own assemblies and annotations.
The independent maps and analyses are separate from previous shared runs.
The `all` stage writes family calls and allele profiles under `family/`
alongside the regional results. To add them to an existing PPanGGOLiN run
without rebuilding its graph, run

```bash
THREADS=24 bash scripts/zoo-ardbeg/run_ppanggolin.sh saureus family
```

Read [family evidence and eligibility](docs/ppanggolin.md#family-evidence-and-eligibility)
before interpreting non-detection or comparing association support.
The Panaroo workflow below remains available and is still the default.

## Install directly with pip

Use Python 3.10 or newer in an activated environment. This installs the
main branch with the dataset runner, synthetic example and viewer.
No local source checkout is required.

```sh
python -m pip install "https://github.com/jeju2486/DBG_cleaner/archive/refs/heads/main.zip"
dbg-cleaner --help
dbg-cleaner-run demo
```

The demo prints the output directory containing `overview.html` and
`graph/summary.json`. For a dataset named `saureus`, change into the
parent directory containing the input folders and run the following.

```sh
THREADS=24 dbg-cleaner-run saureus all
```

The `all` stage checks every assembly and annotation, builds the graph and
matrices, then writes an offline cohort preview. It stops on input errors.

### S. aureus benchmark

```sh
THREADS=24 bash ./scripts/zoo-ardbeg/run_dbg_cleaner.sh saureus_benchmark all --reference --re-run
```

This dataset uses `saureus_benchmark/prokka_gffs/` and
`saureus_benchmark/filtered_fna/` under `ROOT`. The runner preserves Panaroo
sample IDs and accepts the extra filename suffix `_prokka` when unambiguous.
It looks for a single `gene_presence_absence.csv` under
`panaroo_saureus_benchmark_output/`. Set `PANAROO` to the directory containing
the intended table if there are multiple results. The benchmark shares the
S. aureus reference cache and writes to `dbg_cleaner_output/saureus_benchmark/`.

The benchmark runner records circular contigs from full-length GFF3
`region` rows with `Is_circular=true` in its generated manifest. It verifies
the region length against the FASTA. An explicit `MANIFEST` takes precedence.
On a declared circular contig, a feature can cross the origin once, as
described in the [NCBI GFF3 specification](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/reference-docs/file-formats/annotation-files/about-ncbi-gff3/).
The graph retains the extended GFF end coordinate. The viewer shows both
parts of the interval. Linear contigs still require in-bounds coordinates.

### Optional reference chromosome

Place `scripts/zoo-ardbeg/run_dbg_cleaner.sh` under the same path in your
KOVAR directory. The wrapper derives `ROOT` from that location. The installed
`dbg-cleaner-run` command uses the working directory unless you set `ROOT`.
Use your existing dataset name so that the input and output paths stay the same.

```sh
THREADS=24 bash ./scripts/zoo-ardbeg/run_dbg_cleaner.sh saureus all --re-run --reference
THREADS=24 dbg-cleaner-run neisseria_gonorrhoeae all --re-run --reference
THREADS=24 dbg-cleaner-run klebsiella all --re-run --reference
```

Bare `--reference` downloads the selected chromosome from NCBI once.
The runner verifies the accession and length before caching the FASTA at
`$ROOT/assemblies/reference/<accession>.fna`. The cache survives clean builds.

| Dataset names | Strain | Chromosome |
|---|---|---|
| `saureus`, `staphylococcus_aureus` | NCTC 8325 | [NC_007795.1](https://www.ncbi.nlm.nih.gov/nuccore/NC_007795.1) |
| `neisseria`, `neisseria_gonorrhoeae` | FA 1090 | [NC_002946.2](https://www.ncbi.nlm.nih.gov/nuccore/NC_002946.2) |
| `klebsiella`, `klebsiella_pneumoniae` | MGH 78578 | [NC_009648.1](https://www.ncbi.nlm.nih.gov/nuccore/NC_009648.1) |

Use `--reference /path/to/chromosome.fna` for an offline or custom reference.
Supply a single circular chromosome, optionally gzip-compressed. With
`check`, the runner fetches or verifies the reference and validates inputs.
With `run` or `all`, the flag enables a preview with a reference ruler.
With `--re-run`, changing only the reference rebuilds only the preview.
Omit `--reference` for the original consensus-only view.

To add the reference view to an existing run without invoking the pipeline,
choose a fresh output filename and an existing FASTA.

```sh
python -m dbg_cleaner.preview RUN RUN/reference.html --cohort --reference assemblies/reference/NC_007795.1.fna
```

Use the coordinate selector to switch between the chromosome and consensus
order. The SVG preserves the selected view. The reference ruler includes
both exact and inferred positions. Click a locus to check its evidence.

- **Exact** requires a full observed allele matching a unique reference span
  on either strand. A span shared by different loci cannot identify a copy.
- **Inferred** uses relative spacing between consecutive matched consensus
  anchors with consistent orientation and reference order. This estimates
  the neighbourhood of genes that may be absent from the chromosome.
- **Near** places an immediate terminal neighbour at its sole flanking anchor.
  Repeated clicks cycle through coincident loci.
- Other loci remain searchable. A missing chromosome placement alone cannot
  establish plasmid origin. Use the original isolate coordinates for exact
  observations. Reference placement never changes graph or analysis calls.

### Read and export the figure

Open `overview.html` locally. Read each track outwards from its own zero.
The inner black track shows the percentage of isolates with observed carriage.
The blue track counts retained SNP sites per locus on a log(1 + count) scale.
The red track counts independently retained SNP-defined allele profiles.
The tick labels give the original values. **Export SVG** saves the figure
and legend without the selection marker, controls or isolate details.

Click a bar or search by gene name. Dots mark the selected locus's nonzero
values. Repeated clicks at the same point cycle through bars that overlap
there. Clicking empty space clears the selection. Search also includes loci
without a unique position.
Choose an isolate to see its contig, one-based inclusive coordinates and strand.
Keep `overview_data/` beside the HTML for all observations. The HTML alone
includes one example coordinate per locus. Both contain sample identifiers.

The circle shows approximate spacing in consensus order. An anchor link
requires at least two isolates and a strict majority at both facing ends.
The distance between consecutive anchor centres is the median measured
on contigs spanning both anchors. This incorporates gene lengths, intergenic
distances, overlaps and intervening genes. Each intervening locus is placed
at its median fractional position between those anchors. Alternative paths
can therefore overlap. Gene widths use median observed lengths, clipped
at neighbouring midpoints. The gaps between chains have no measured
distance. The circle does not establish chromosome closure
or a single genome coordinate system.

To update an existing managed run after upgrading the viewer, use the
same inputs and options with `THREADS=24 dbg-cleaner-run saureus all --re-run`.
Compatible graph, alignment and analysis outputs are reused.

Generate a separate viewer from an existing cohort run without rerunning
the analysis. Choose a fresh output name. This loads the full graph into RAM.

```sh
python -m dbg_cleaner.preview RUN RUN/consensus.html --cohort
```

Keep `consensus.html` and `consensus_data/` together. Open only trusted previews.
The original sequences, alignments and filter decisions remain in the run.

Use `check` for input validation alone or `run` to build without a separate
validation pass or cohort preview. Both the dataset runner and the lower-level
builder accept `--threads 24`, which overrides `THREADS` (default 1).
This sets the maximum number of worker processes for per-sample validation,
path reconstruction and per-locus alignment. Sample work is capped by the number of samples. Each sample worker
processes a single sample at a time. The parent merges results in manifest
order. Panaroo indexing, cohort-wide assignment, optional marker mapping and
output generation remain serial. The graph still needs to fit in memory.

### Rerun S. aureus with local uncertainty

From the DBG_cleaner checkout inside the dataset root, use

```bash
git pull --ff-only origin main
bash scripts/zoo-ardbeg/rerun_saureus.sh
```

This runs checks, graph building, alignment, filtering, reference preview
and carriage export. Defaults are 24 threads, MAF 0.05 and no unitigs.
The script uses the checkout and the existing Python environment. Set
`ROOT` to an absolute dataset root if the clone is elsewhere. The reference
is downloaded only when absent from the cache.

The new build lives under `dbg_cleaner_output/saureus-local` so the original
`saureus` graph and KOVAR inputs stay intact. The audit goes to
`dbg_audit/saureus-local`. For a second audit supply a fresh
`CARRIAGE_OUT` path. Compatible completed build stages are reused.

### Export carriage uncertainty from an existing run

From a DBG_cleaner checkout inside the dataset parent directory, run

```bash
ROOT=.. python -m dbg_cleaner.runner saureus carriage --maf 0.05
```

This reads a completed, idle graph and writes a new directory at
`../dbg_audit/saureus-carriage/`. Use `--carriage-out DIR` for another destination.
No rebuilding, realignment or checkpoint updates occur. See the
[audit guide](docs/diagnostic-audit.md) for mask interpretation. Existing
consumers of the original binary matrix continue to see the original calls.

### Diagnose unresolved coding sequences

Run `python scripts/diagnose_unresolved.py RUN` from the checkout. This
streams the original indented graph.json and checks totals against summary.json.
Use `--out DIR` to change the fresh output directory from RUN/diagnosis.

In diagnosis.json each unresolved CDS contributes to one stage and one
reason. Membership means no accepted family. Position means a family was
accepted but its locus remained unknown. Causes describe the assignment
rules, not proof of a biological relocation or an assembly error. Flags and
blocked-path counts can overlap. An unplaced Panaroo token is a separate
record and can disable context across multiple contigs. Inspect sample.tsv,
family.tsv and examples.tsv before changing assignment rules.

### Within-locus variation

From a checkout, run `python -m pip install -e .` to install the current
dependencies and commands. Version 0.2.0 uses pymafft for nucleotide
alignment of distinct callable coding sequences at each resolved locus.
It first looks for family alignments under Panaroo's `aligned_gene_sequences`
or `--msa-dir DIR`. Reuse requires exactly matching sample identifiers and
ungapped sequences, with one consistent aligned row per distinct allele.
These checks establish identity only. Review alignment quality separately.

By default, retain biallelic SNPs with **MAF ≥ 0.05** and a base in every
callable carrier (`--min-call-rate 1`). Each callable isolate contributes
once. Non-carriers and missing bases contribute to neither allele count.
Gaps, multiallelic columns and rare changes remain in the evidence.
This filter leaves carriage, complete sequences and graph paths intact.

Version 0.5 constructs allele profiles independently of SNP frequency.
All substitution columns meeting the call-rate criterion, including rare
and multiallelic sites, define the profile. Gaps are missing. Only carriers
with a base in every profile column contribute. Loci without substitution
columns have no variable profile. Sequences differing only by indels can
share a profile. Each profile is compared with all other complete profiles
at the locus. If its frequency is p, it passes when both states occur and
min(p, 1 − p) ≥ `--maf`. Exactly 5% passes at the default. An excluded
profile still contributes to the comparison group for other profiles.

* `alignments/` contains the index, sample order and per-locus rows and memberships.
* `analysis/variants.tsv` records variable alignment columns (one-based),
  counts, MAF and decisions. A tied count uses the alphabetically first base as positive.
* `patterns.tsv` and `pattern_masks.tsv` in `analysis/` group identical
  positive sets with identical callable sets within a locus. Interpret zeros
  only where the mask is one. Complementary patterns remain separate.
  `pattern_sources.tsv` links each pattern to columns and positive alleles.
* `profiles.tsv` and `profile_masks.tsv` contain retained profile calls and
  their callable masks. `profile_sources.tsv` retains every observed profile,
  its frequency, filter decision and original allele IDs. Read its bases in
  order of increasing `variants.tsv` column with `profile_column=1` at the locus.
  These are separate exports. KOVAR versions reconstructing profiles from
  retained SNPs will continue using their own definition.
* `locus_summary.tsv` and `sensitivity.tsv` compare allele, site and pattern
  counts. Profile identities remain fixed across MAF thresholds.
  `settings.json` records thresholds, sample order and alignment provenance.

To change the threshold for a new run or re-filter a saved alignment cache,
use the following commands. Replace RUN with the original run directory.
The second command writes new tables and leaves the original preview intact.

```sh
THREADS=24 dbg-cleaner-run saureus all --maf 0.05 --min-call-rate 1
dbg-cleaner-filter RUN/alignments RUN/analysis-01 --maf 0.01
```

The demo has two linked substitutions at B (columns 6 and 9). Both have
two minor calls among five carriers and produce one retained pattern.
The thresholds are starting values. Reduction relative to unitigs and
recovery of haplotype-specific signals remain untested.

From a checkout, compare feature counts with an existing KOVAR calculation.
This reads the original analysis and reports both within-locus patterns and
globally distinct call vectors with their masks. Check cohort identity and
thresholds separately. The two methods cover different kinds of variation.

```sh
python scripts/compare_kovar.py RUN /path/to/calculation_summary.json
```

The runner uses the current directory or `ROOT`. It looks for Panaroo
tables under `panaroo_saureus_output/saureus`, annotations under
`panaroo_saureus_output/bakta` or `panaroo_saureus_output/panaroo_gff`,
and DNA embedded after `##FASTA` in each GFF. If absent, it tries a
matching Bakta FNA and then FASTA under `assemblies/saureus`. Set
`PANAROO`, `GFF_DIR` and `ASSEMBLIES` to override these paths. Set
`MANIFEST` for explicit sample mapping or circular contigs. Automatic
matching uses exact filename stems and assumes open contigs. Explicit
`ASSEMBLIES` or `MANIFEST` overrides automatic sequence selection.
Use the same GFF path in both assembly and gff columns for embedded DNA.
The check stage validates contig IDs and coordinate bounds across samples.

Unitig mapping is off by default. Existing `--no-unitigs` commands still work.
Add `--with-unitigs` to check or run with the catalogue specified by
`UNITIGS` or the default `pangwes_saureus_output/saureus/saureus_k61.unitigs`.
The flag overrides a previous `UNITIGS=-`. Alternatively, pass
`--unitigs /path/to/graph.unitigs` to enable mapping with a specific file.
Setting `UNITIGS` alone does not enable mapping.
Install `pyahocorasick>=2` for large catalogues. The optional
`ANCHORS` and `POSITIONS` environment variables accept the reviewed
files described below. Use `PREVIEW=1` to include the viewer with `run`.

### Reruns and development builds

The dataset runner writes directly into `dbg_cleaner_output/<species>/`
under `ROOT`. Set `OUT` to select another run directory. The existing
zoo-ardbeg wrapper forwards the same options.

```sh
THREADS=24 dbg-cleaner-run saureus all
THREADS=24 dbg-cleaner-run saureus all --re-run
THREADS=24 dbg-cleaner-run saureus all --re-run --maf 0.01
```

**Fresh builds are the default from 0.5.0.** Both `run` and `all` clear
the selected run's managed files and empty product folders before rebuilding.
`--clean` remains an explicit alias. Use `--re-run` to keep compatible stages.

The runner records compatibility keys and file checksums in
`.dbg-cleaner.json`. Keep this file with the results. With `--re-run` it checks
input content, relevant code, settings and generated files. The terminal
prints which stages were reused. Summary timings describe the original
stage computations, including any reused stages.

- Changing threads alone allows reuse. Changes to the assemblies, annotation,
  Panaroo tables, reviewed assignments or unitig inputs rebuild the graph.
- Changing external alignments starts at alignment. Changing MAF or call
  rate starts at filtering. A missing viewer can be regenerated with `all`.
- Cleanup leaves unrelated files, separately generated diagnoses, older timestamped
  directories and other species alone. Standalone `check` does not clean.
- Runs without compatibility records cannot be reused. If an unmanaged file
  occupies a required path, select a different
  `OUT` or move the conflicting file. Only one writer may use a run at a time.

The lower-level `dbg-cleaner` command still requires a new `--out` directory,
accepts explicit input paths and omits markers unless requested.

## Run the example from source

From this checkout with Python 3.10 or newer, use a fresh directory for each
run. The example and tests use the standard library.

```sh
python examples/synthetic.py runs/toy
python -m dbg_cleaner --manifest runs/toy/manifest.tsv --panaroo runs/toy/panaroo --unitigs runs/toy/graph.unitigs --out runs/result
python -m dbg_cleaner.preview runs/result runs/result/overview.html
python -m unittest discover -s tests -v
```

Open `runs/result/overview.html` locally. This graph-only preview shows
original allele counts and carriage, with all isolate coordinates embedded.
Use the cohort preview above for filtered alleles and SNPs. Full contig
paths, unitig links and intergenic evidence remain in `graph.json`.

Optional installation with `python -m pip install -e ".[fast]"` adds
`pyahocorasick` for multi-pattern matching and a `dbg-cleaner` command.
The fallback iterates over distinct oriented words with `str.find`.
Use the fallback only for small catalogues.

## Inputs

* **Manifest TSV** has one row per sample with `sample`, `assembly`, `gff`
  and optional `circular` columns. Assembly FASTA and GFF3 paths are relative
  to the manifest. List circular FASTA record IDs separated by commas.
  Other contigs are open paths. Completeness alone cannot close a path.
  Use the first FASTA header token as the contig ID and one-based inclusive
  coordinates throughout. FASTA, GFF3, manifest, position and unitig files
  may be gzipped with a `.gz` extension.
* **Panaroo directory** contains `gene_presence_absence.csv` with `Gene` and
  exact sample columns. Each nonempty cell contains one or more semicolon-
  separated IDs. Include `gene_data.csv` when available. It supplies
  `gff_file` (sample), `annotation_id` and/or `clustering_id`, `dna_sequence`
  and optionally `scaffold_name`. Joins use the sample and GFF3 CDS `ID`.
  Panaroo QC suffixes are recorded. A conflicting join remains unresolved.
  Supply all CDS annotations, including those Panaroo did not cluster.
  Explicit GFF3 `gap` and `assembly_gap` features interrupt the path.
  The reader uses the manifest assembly, including embedded GFF FASTA
  when the two paths match.
* **Optional unitigs** use two whitespace-separated fields per line, original
  ID and ACGT sequence. Cuttlefish `.unitigs` and KOVAR reconstruction
  `unitigs.tsv.gz` with a `unitig sequence` header are supported. A discovery
  table containing only pattern IDs cannot supply the missing DNA.
  Different IDs for identical or reverse-complement sequences are preserved.
* **Optional reviewed positions** use `--positions positions.tsv` with
  `sample`, `feature` (original GFF3 ID) and `position`. The label is scoped
  to its Panaroo family. For any family represented in the file, every
  unlisted copy stays unresolved. This permits a reviewed external mapping
  to separate mutually exclusive positions or identify multiple copies at
  one position. Unknown or duplicate mapping keys are errors.

## Iterative anchoring

The default builder starts with one resolved occurrence per sample and
excludes families with unresolved membership evidence or external position
labels. Each round projects verified path segments onto the current anchors.
For example, A–F–B and C–F–D suggest alternative positions for F if both
A–B and C–D occur elsewhere in the projection without F. The two sites
must have four distinct flanking families. Facing ends preserve strand
and identify a reverse traversal with its forward counterpart.

Candidates that depend on another proposed demotion are held back together.
The remaining candidates lose anchor status simultaneously. All gene
occurrences stay in their original paths. Another round recomputes neighbours
until the anchor set stops changing. Each changing round removes at least
one anchor, so there is no iteration cutoff. This is a conservative heuristic
for locating observations, not an inference of the evolutionary event.

The `anchoring` record in `graph.json` lists initial and retained families,
rounds with demotion evidence and competing candidates, and final junction
traversals. The last round records convergence. Empty interiors represent
observed traversals. Unknown genes, tied starts, gaps and contig ends break
the projection. Only explicit circles allow wrapping. Projected neighbours
never supply physical edges.

After refinement, distinct sites need observed coexisting copies or
reciprocal bypasses. Copies without a supported placement stay unresolved
once a family is split. Repeats within a junction fall back to local context.
Universal cassettes can remain merged if no individual member has two
supported contexts. When independent evidence establishes the backbone,
`--anchors families.txt` restricts the initial candidates to the listed
eligible family names, one per line. This does not freeze their positions.
For example, selecting A, B, C and D allows X–F–Y to be compared between
A–B and C–D. Choosing these anchors assumes the cassette is the variable
segment. The same two paths alone cannot establish which segment moved.

### Consensus expansion

Since v0.3.0 a second pass handles repeated families for which the first pass
found **no** position. Existing assignments and reviewed families stay fixed.
This pass starts with resolved loci present in at least two samples, including
accessory loci. An explicit `--anchors` list restricts the starting set.
An endpoint must occur once at that locus in the sample and cannot depend
on a one-flank match. The same contig, gap, ambiguous-order and unplaced
record restrictions apply as in the first pass.

1. Project each segment onto successive anchor loci from different families.
   Their facing ends define an interval, including on reverse traversals.
2. An isolate votes for an interval only if exactly one copy of the target
   family is present there. Two copies in one interval remain ambiguous.
3. An interval needs support from at least two isolates. It must either
   have a strict majority among isolates casting any vote for that family,
   or occur with another qualifying single-copy interval for the family in
   at least two of the same isolates. Each isolate counts once per interval.
4. Assign only the supporting occurrences. Freeze the accepted family's
   positions and use them as anchors for the remaining families in the next
   round. Stop when no new family gains a position.

After discovery, replay established junctions and consensus rounds on
paths with unlocalized records. Each oriented anchor pair must support the
position in at least two other samples. A missing record for the target
or either endpoint on that path prevents recovery. Recovered positions
can anchor later rounds but never supply discovery votes or physical edges.
Competing copies stay unresolved. When a replicated pair restricts them to
one position, only that position is masked. Other uncertainty remains
family-wide. The graph records these restrictions in `mask_candidates`.

Check `localized_unplaced`, `unverified_paths`, `recovered_cds` and
`bracketed_competing_cds` in the graph summary. These measure evidence
and assignment decisions. Accuracy requires independent validation.

For example, in A–F–X–F–B, a newly resolved X can separate the two F copies
in a later round. An unresolved extra X still masks the sample's X allele
call. The projected interval never creates a physical edge. A shared interval
can still hide changes in order or relocation within it. The support rule is
a heuristic and does not estimate a probability of correct placement.

Check `consensus_target_families`, `expansion_rounds`, `consensus_loci` and
`consensus_assigned_cds` in the run summary. The last count measures additional
placements, not validated accuracy. The graph stores support and informative
sample counts by round under `anchoring.expansion`. Unassigned copies retain
their diagnostic status and candidate loci. To compare against a prior run,
use the same inputs and count unresolved CDSs before and after expansion.

### Reproduce the two-round demotion example

```sh
python examples/synthetic.py runs/moving --relocations
python -m dbg_cleaner --manifest runs/moving/manifest.tsv --panaroo runs/moving/panaroo --unitigs runs/moving/graph.unitigs --out runs/moving-result
python -m dbg_cleaner.preview runs/moving-result runs/moving-result/overview.html
```

X leaves the anchor set first, followed by F. Five anchors remain.
F has two assigned positions and X has three. Both families occur in all
five samples, including the isolated F–X fragment with unresolved positions.

## How to read the graph

`graph.json` is the primary record. Its schema is `dbg-cleaner-1`. All
matrix IDs except family names are keys in this file. Keep the original inputs for provenance,
including terminal sequence outside observed gene pairs.

1. **Paths** preserve sample, contig, length, topology and ordered
   `occurrences`. Each occurrence has its own ID, coordinates, strand,
   ordinal, annotation ID, source line, flags and sequence ID. The
   `steps` list retains successive occurrence pairs, gap lengths, raw gap
   sequence IDs and origin crossings. An unverified join has a reason
   and a null edge. There is no step between different contigs.
2. **Loci** store family, assignment method, positional evidence, per-sample
   assigned copy counts and masked carriers. Families observed at most once
   per sample without evidence of relocation are provisional single-copy
   loci. For repeats without separable junctions, two or more
   distinct complete contexts in one sample supply evidence for positions.
   A context consists of immediately adjacent, oriented single-copy family
   ends in the focal gene's orientation. Neighbour changes can share a
   position when one end stays fixed and the contexts never co-occur.
   A unique one-sided match is flagged. If this procedure yields no locus,
   consensus expansion can supply two-sided positional evidence across samples.
   Competing or unsupported placements
   retain their context and available candidates. Coordinate shifts and
   marker identity do not define positions. Reviewed labels take precedence.
3. **Edges** join the facing 5′ or 3′ ends of two resolved occurrences.
   The unordered end pair is invariant to reversal. Each edge lists directed
   occurrence pairs, distinct samples and a sample count. Follow the original
   path to reconstruct a traversal. Combining supported edges from different
   samples can invent an unsupported longer path.
4. **Alleles** link a locus and an exact oriented CDS sequence. An allele ID
   can be traced back through `occurrences[].allele`. Sequence IDs are SHA-256
   digests of uppercase DNA, shared across positions. Other IDs are versioned
   by the schema and depend on the family, placement or observation.
   Rebuilding on another cohort can change locus IDs.
5. **Intervals** link positive gap sequences to oriented edge ends. Sequence
   orientation follows the canonical end order. Both raw and canonical DNA
   are retained in `sequences`. Equal ends use the lexicographically smaller
   strand. Zero gaps and overlaps have no interval allele. Ambiguous DNA
   remains recorded with `callable=false`.
6. **Markers** link a locus and original unitig ID to every supported full
   allele. Exact matches on either strand, including origin crossings, are
   recorded in `hits.tsv`. A hit must fit inside a single resolved CDS to
   create a marker call. Boundary, overlap, interval, unresolved and outside
   hits remain evidence. Wrapped hit ends are reported modulo contig length.
   Unmatched unitig IDs and sequences remain in `unitigs`.

## Calls and masks

Each matrix is a TSV with one feature per row and sample columns in manifest
order. **Zero means no assigned detection.** An unresolved hit alone leaves
both candidate positions at zero. A resolved hit remains positive even when
another hit is ambiguous.

| Output | Meaning of 1 |
| --- | --- |
| `family_carriage.tsv` | A single-family annotation or unplaced Panaroo membership supports the family, regardless of position |
| `carriage.tsv` | At least one assigned annotated CDS at this locus |
| `alleles.tsv` | At least one resolved copy of this exact locus allele |
| `markers.tsv` | An exact unitig hit assigned to this locus |
| `allele_callable.tsv` | One assigned copy, a resolved allele and no unresolved copy of this family in the sample |
| `marker_callable.tsv` | The parent allele is callable and a potential hit was not left solely ambiguous by overlapping features |
| `intervals.tsv` | This resolved intergenic sequence was observed with these flanking ends |

The positive calls preserve evidence even for masked samples. A partial CDS,
ambiguous sequence, QC suffix, incomplete frame or disagreement with Panaroo
DNA can retain carriage while leaving the allele unresolved. Split or
duplicate IDs cannot establish a position. The reader trusts annotations
for CDS boundaries and does not validate protein function.

For future conditional analyses, compare carriage across the cohort. Use the
A mask for A alleles versus B carriage, the B mask for A carriage versus B
alleles and their intersection for joint allele comparisons. Substitute the
specific marker mask when testing a marker. Keep both carriage states of the
other locus in each mixed comparison. Carriage significance never gates a
feature. Interval callability needs its own future analysis.

`uncertainty.tsv` indexes flagged occurrences, blocked steps and unmatched
Panaroo memberships. See `hits.tsv` for marker uncertainty and
`loci[].masked_carriers` in the graph for carrier exclusions.
`summary.json` reports counts, the matcher and elapsed build time through
writing the graph and matrices. It excludes preview generation and testing.

## Ground truth and limits

The generator uses short artificial CDSs and simulated Panaroo-shaped
tables. No external pangenome caller ran. The expected directed paths in
`tests/test_graph.py` are specified separately from the builder.

| Synthetic case | Expected observation |
| --- | --- |
| Synonymous change at B | Six carriers, two disjoint groups of three and one shared unitig (103) |
| Optional X | Three carriers and two alleles. Only the bypass sample supports A–B |
| Two F positions | One coding sequence, different locus and allele IDs, separate links to cf.407 |
| Reversed contig | Reversed traversal, matching oriented ends and coding alleles |
| Circular contig | Only the declared circle supports the E–A origin step |
| C–D gap change | Two interval sequences observed in five samples and one sample |
| Unknown sample | An unclustered CDS blocks A–B, E is carried with ambiguous DNA, and an isolated F has two candidates |

The six-sample example yielded 46 occurrences on eight contigs, eight gene
loci, ten full alleles, ten distinct oriented edges and 37 supported
occurrence pairs. The audit found all 37 expected pairs exactly once with
no additional pairs. One local Windows run using Python 3.11 and the
standard-library matcher took 0.033 seconds. This is a small correctness
example. No speedup, population-scale performance or biological accuracy
has been established.

Important limitations include single-copy relocation, tandem repeats, missing
annotations and incomplete provenance. A cluster that moves without observed
duplication can stay merged. Indistinguishable repeats can remain unassigned.
If a Panaroo member lacks a GFF placement, a unique full-length exact match
of its unambiguous DNA on either strand within the possible contigs defines
an uncertain interval. The record remains unplaced. Steps crossing the span
or touching an overlapping feature are withheld and anchor searches stop at
the break. If the interval cannot be localized, all steps on its possible
contigs remain unverified. Without a usable scaffold this can affect the
entire sample. Supply matching annotations before interpreting edge counts.
CDSs crossing the origin as multiple rows are unresolved. Coordinates outside
the FASTA record are rejected. An unannotated gap in a scaffold cannot always
be distinguished from ambiguous sequence. The graph remains in memory,
matrices are dense on disk and the single-file viewer targets small examples.
The marker matcher streams hits but rereads each assembly. The optional
accelerated path has not been benchmarked.

## Reuse decisions

[Panaroo outputs](https://github.com/gtonkinhill/panaroo/blob/master/docs/gettingstarted/output.md)
already supply family membership. Using the original annotations also keeps
unclustered CDSs in the path. The input conventions follow KOVAR's sample
manifest, Panaroo ID joins and two-strand matching, with an added GFF column.
This separate dataset has no KOVAR runtime dependency.

[anvi’o gene-order graphs](https://anvio.org/help/main/programs/anvi-pan-genome-graph/)
can export intermediate tables including genome mappings and orientations.
A useful next comparison is to crosswalk reviewed positions to the optional
position TSV and score the same known paths, copy assignments and unresolved
rates. Check short-contig filters and grouping before interpreting differences.
There is no automatic anvi’o ID crosswalk here.

[Pandora](https://github.com/iqbal-lab-org/pandora) can add read-based
genotyping within local reference graphs. Its local graphs do not supply the
ordered sample paths required here. A good reason to add it would be evidence
of variants missed by exact alleles and markers. Neither external tool has
been benchmarked against this implementation.

## License

MIT. See [LICENSE](LICENSE).
