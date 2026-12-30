# DBG cleaner — alignment-based covariation

Version 0.2.0 implements the graph, nucleotide alignment, biallelic SNP
filtering and pattern viewer. The validation plan below remains open.
KOVAR association tests remain a separate stage.

## 1. Objective

Preserve which genes occur, where they occur and which sequences were observed.
Derive a smaller set of within-locus features for KOVAR by identifying common
sequence differences and grouping those that give identical binary calls.
Measure the reduction and how much relevant variation survives.

Two failure cases define the design. A neutral substitution must leave the
carriage call unchanged. A common substitution shared by many individually
rare alleles must remain detectable, including in a universally carried gene.

## 2. Representation

| Layer | Unit | What it preserves |
| --- | --- | --- |
| Observations | Occurrence and contig path | Source IDs, strand, coordinates, copy number, topology, breaks, sequence and uncertainty |
| Genomic position | Family, anchor, junction and locus | Shared family identity and distinguishable positions across genomes |
| Sequence | Full allele and intergenic interval | Original DNA, supporting occurrences, flanking ends and exact sequence identity |
| Alignment | Site or indel event within a locus | Alignment column, biological state, callability, counts and source positions |
| Analysis | Binary variant pattern within a locus | Positive isolates, callable isolates and all source variants producing the pattern |

One allele may carry several patterns. Several alleles may share one pattern.
Keep these many-to-many links. The graph retains observed physical adjacency
independently of the analytical representation and the layout.

## 3. Construction workflow

### A. Reconstruct sample paths — implemented

1. Join Panaroo membership and available gene data to matching annotations and
   assembly sequences. Prefer embedded GFF FASTA during automatic matching.
2. Retain every CDS, including unclustered, partial and conflicting records.
   Preserve assembly breaks and explicitly declared circularity.
3. Record consecutive occurrence pairs. Create locus edges only when both
   endpoints and their adjacency are supported. Retain the gap, overlap or
   abutment and the supporting sample path. Never bridge an unresolved gene.

### B. Establish positional correspondence — implemented heuristic

1. Seed anchors from eligible single-copy families shared across samples.
2. Iteratively reconsider anchors using oriented contexts and supported
   alternative traversals. Record every demotion and competing assignment.
3. Define junctions between successive retained anchors. A junction can
   contain many genes. Its endpoints alone do not establish physical adjacency.
4. Distinguish supported positions using junctions, local flanks and optional
   reviewed assignments. Keep competing candidates and unmatched detections.
5. For repeated families still lacking a locus, collect cross-sample support
   between oriented anchor loci. Expand the anchor set in simultaneous rounds
   without overwriting existing placements. Record votes and unresolved copies.

Retain both family and locus carriage. A family may be observed while no
position can be assigned. A locus zero means no assigned detection. Movement
of entire cassettes and indistinguishable tandem copies remain difficult.

### C. Preserve exact alleles and determine callable carriers — implemented

Store exact oriented DNA once per sequence and link it to locus-specific
alleles and occurrences. Retain observed allele membership even where the
carrier is masked for a single-allele comparison. Keep the initial conservative
mask for ambiguous placements, unresolved sequence and multiple copies.
Retain intergenic sequences separately. Unitig mapping remains optional.

### D. Align alleles within each resolved locus

1. Start with the callable carriers of one locus. Use one row per distinct
   sequence with an explicit map back to all contributing isolates.
2. Reuse a Panaroo alignment only for an exact sample and oriented sequence
   match to the callable locus, with consistent rows for identical alleles.
   Otherwise align with pymafft. Alignment quality remains a separate concern.
3. Skip alignment for invariant or uncallable loci and report the reason.
   Preserve their carriage. No carriage association is required.
4. Record the aligner, settings, source sequence IDs and alignment coordinates.
   Cache per locus with a content checksum and settings so frequency thresholds
   can change without rebuilding the graph or rerunning the alignment.

### E. Extract common variants

Begin with biallelic nucleotide substitutions. Record multiallelic sites,
gaps and uncertain regions separately pending validation of their encoding.
Later add well-supported indels as events, avoiding one test per gap column.

For each site, intersect the locus mask with isolates having interpretable
bases at that site. Count isolates once each, even when the alignment has
only one row per distinct sequence. Record the callable count n, state counts,
call rate among callable locus carriers and any exclusion reason.

For state count x, use MAF = min(x, n − x) / n when n is positive.
Start with MAF ≥ 0.05 as a configurable candidate. Retain all sites in
the evidence table. Exclude non-carriers from the denominator and never
interpret a missing base as a reference call. Assess alignment quality
separately from frequency.

### F. Collapse redundant patterns

Group sites within each locus by identical callable masks and binary values
on those masks. Retain every contributing position and base change.
Preserve complementary patterns separately at first. Computational reuse
across complements requires verified equivalence and recoverable effect signs.
Keep different loci distinct even when their sample vectors match.

The SNP output is one row per distinct retained pattern.
In parallel, build observed profiles from all substitution columns passing
the call-rate criterion before applying any frequency cutoff. Use complete
carriers and test each profile against the rest at the same MAF threshold.
Complete alleles remain available for interpretation. Reconstructed
haplotypes, protein variants and unitigs are comparators. Avoid a fixed
maximum number of patterns per gene.

## 4. Interface to KOVAR

| Component | Eligible population before model-specific checks |
| --- | --- |
| Carriage A × carriage B | All isolates under the assigned-detection policy |
| Variant A × carriage B | Callable carriers for variant A, including both B states |
| Carriage A × variant B | Callable carriers for variant B, including both A states |
| Variant A × variant B | Intersection of the two variant masks |

Verify that each positive variant call belongs to its callable mask and
parent carrier set. Recalculate margins in the actual comparison population.
Leave statistical eligibility, distance, ancestry, multiplicity and model
fitting to KOVAR. Preserve locus and family relationships for interpreting
mutually exclusive positions and inherited blocks.

## 5. Files and views

Keep the current graph, matrices, masks and uncertainty records compatible.
Add a separate analysis directory for each configuration.

| File | Contents |
| --- | --- |
| alignment_index.tsv | Locus, family, source, row count and checksum of the locus JSON |
| variants.tsv | Source column or event, states, counts, call rate, MAF and filter decision |
| patterns.tsv | Pattern ID and binary calls in manifest order |
| pattern_masks.tsv | Callable isolates by pattern ID |
| profiles.tsv and profile_masks.tsv | Retained SNP-defined profiles and complete-case masks |
| profile_sources.tsv | All observed profile sequences, support, decision and source alleles |
| pattern_sources.tsv | Pattern, locus, contributing variants, alleles and orientation |
| locus_summary.tsv | Counts at each reduction stage, including loci with no retained variants |
| settings.json | Index checksum, thresholds, samples, counts and aligner version |
| sensitivity.tsv | Sites, patterns and complete profiles across MAF thresholds |

The circular overview uses observed carriage, retained SNP sites and
retained allele profiles. The preview reads both counts directly from
`locus_summary.tsv`. Display positions use median centre distances between
anchors and median relative positions within intervals. Exact coordinates
come from the selected isolate's original path. Exporting the figure
retains the scales and legend while omitting the interactive controls.

## 6. Validation and development order

1. **Baseline.** Count exact alleles, callable carriers and existing unitig
   patterns per locus on the same cohort. Report missing unitig data separately.
2. **Synthetic validation.** Test neutral splits, a common SNP spread across
   rare alleles, universal and accessory genes, missing bases, repeated copies,
   duplicate columns with equal and unequal masks, and reversal of row order.
   Include a haplotype-only signal to document what single-site tests can miss.
3. **Alignment pilot.** Compare exact alleles, filtered haplotypes, common
   site patterns and unitigs on the same samples. Evaluate MAF thresholds
   of 0.01, 0.02, 0.05 and 0.10 plus an unfiltered baseline.
4. **Decision.** Compare per-locus distributions, loci losing all variation,
   recovery of known variation, distinct masks, eligible between-locus
   contrasts, wall time, peak memory and storage. Counts alone cannot
   establish a speedup. Investigate loci that expand after filtering.
5. **Integration.** Select defaults from the pilot, validate indels and
   multiallelic encodings, then extend the viewer and KOVAR input adapter.

## 7. Decisions still open

- Which quality and call-rate criteria reliably separate alignment error
  from genuine variation?
- When should alignments be rebuilt after splitting a family by position?
- Which indel and multiallelic encodings preserve interpretable states?
- When do haplotype or joint tests recover relationships missed by individual
  patterns, and how should those additional hypotheses be handled?
- Does the proposed representation reduce eligible comparisons compared with
  the existing unitig workflow at comparable recovery of known variation?
