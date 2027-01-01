# DBG cleaner diagnostic audit

Use Python 3.10+ on a completed, idle, standard indent-2 graph export. From the checkout or unpacked audit folder run

    root=/data/kell7366/kovar
    python -B scripts/audit_dbg.py "$root/dbg_cleaner_output/saureus" "$root/dbg_audit/saureus-v1"

Choose a fresh destination on every invocation. Only the new directory is written. A successful run ends with summary.json. A failed run may leave partial diagnostics without that file. No receipts are updated. Graph processing streams one path at a time. Matrices are held as packed integers. The audit reruns column classification on cached alignments without realigning. Missing profile inputs are named in the summary. Inconsistent evidence stops the comparison.

## Evidence and controls

The runner's optional `carriage` stage and the full audit share the same
export. The runner uses `--maf` (default 0.05). The full audit uses
`--kovar-maf` when supplied, otherwise the analysis MAF or 0.05 if missing.

- `carriage_states.tsv` records assigned presence as 1, an uncertain zero as NA and other observed zeros as 0. A zero has no recorded contrary family evidence. It does not prove absence. Allele masking never cancels an assigned presence.
- `carriage_callable.tsv` uses the original carriage row and sample order. A 0 masks only the uncertain cells. The candidate-uncertainty-v2 screen uses explicit mask_candidates from replicated brackets. Other unresolved evidence, including all legacy records, retains the family-wide fallback. The original matrix and mask SHA-256 hashes appear in the report.
- `carriage_sensitivity.tsv` compares the smaller state frequency before and after omitting unknowns. The usable denominator includes every assigned carrier and the remaining zeros. Constant and empty rows fail. A locus may newly pass when its denominator shrinks. All rows remain available. The summary separates previously eligible and newly eligible loci by assignment method.
- `blocked_unresolved` counts identified family CDSs without assigned loci on paths containing unlocalized tokens. `path_associations.tsv` reports descriptive Spearman correlations using internal graph counts. Independent assembly metrics and within-lineage analyses remain separate.

For downstream comparisons use the intersection of both carriage masks and recompute the sample counts. These files do not change KOVAR tests automatically. Masking can itself select for better resolved samples. Review per-locus denominators and lineage effects before drawing conclusions.

- samples.tsv and loci.tsv distinguish assigned copies, carrier sample-locus cells, masked carriers and single-copy allele callable cells. Masking applies to alleles. KOVAR cleaner.load uses an all-sample mask for carriage. A zero can therefore enter the production test even when a family was observed without a reliable location.
- families.tsv separates confidently identified CDS families from candidate memberships and unplaced annotations. Per-locus family_unresolved_cds and family_unplaced repeat family totals and must never be summed over sibling loci. No unique locus attribution exists for those records. An unplaced token counts once per sample record even if it blocks several paths.
- uncertain_zeros and review.tsv flag zero cells with a compatible unresolved same-family CDS, candidate membership or unplaced family record anywhere in the sample. This broad screen can implicate several siblings. It cannot distinguish which sibling is present or detect upstream omissions without any family evidence. Other zeros remain unverified. Nothing is recoded.
- edge_cds means first or last CDS on a path without declared circular topology, counted once. This proxy does not establish truncation. blocked_cds counts all CDS on paths with unlocalized records. These paths can use replicated anchor pairs for recovery but cannot establish new positions or physical steps. one_flank includes attempted matches subsequently rejected, competing counts explicit copy conflicts. conflicting_context is a separate layout flag for multiple observed anchor intervals. Sample conflict counts refer to carriage at flagged loci, without attributing a particular conflicting interval to that sample.
- Optional --metrics qc.tsv accepts sample, optional lineage and numeric independent metrics such as assembly N50 and contig count. Use exact IDs, tab separators and NA for missing values. Only shared samples enter controls.tsv. Spearman correlations use average ties, separately pooled and within each supplied lineage with at least three nonconstant observations. These are descriptive. Graph paths and assembly contigs are different measurements. Examine prevalence and lineage composition before interpreting subgroup differences.
- Optional --labels strata.tsv accepts locus and stratum, one row per membership. Supply both selected and eligible comparison loci explicitly, ideally also stratified by prevalence. Unique loci enter secondary.tsv and, with metrics, secondary_controls.tsv. Unlisted loci are never inferred to be negatives. Label selection does not affect the primary audit.

## Paired assignment benchmark

breaks.tsv uses 40 fixed abstract paths with 622 unique occurrences at 16 truth loci, including two pairs of related copies. Complete assignments must match truth. Two cuts per sample are drawn without replacement uniformly across boundaries or only touching X/Y copies in variable regions. Seeds 0 through 19 vary cuts only. This isolates placement after family detection. No bases, annotation, family inference or sequencing errors are simulated. A dummy callable allele isolates masking induced by unresolved siblings.

Loci are matched by reciprocal unique maximum overlap of stable occurrence IDs. Gains, losses and misplaced copies require aligned identities. Splits and merges count one-to-many and many-to-one overlaps before matching. Missing identities, unresolved copies and unalignable assigned copies are separate. Failure covariance is joint unresolved frequency minus the product of marginal frequencies for adjacent X1 and Y1 among 30 true double carriers. Both true calls are constant in this subset. This measures shared assignment error, not a fitted association or a production test. The summary reports minimum, median and maximum across cuts, not confidence intervals.

Measured locally on the included design

| Metric | Complete | Random median (range) | Near variable median (range) |
|---|---:|---:|---:|
| Unresolved copies | 0 | 54 (39–71) | 126 (117–135) |
| Apparent losses at matched loci | 0 | 54 (39–71) | 53 (30–69) |
| Unmatched complete loci | 0 | 0 | 2 (2–3) |
| Masked carriers | 0 | 34 (18–49) | 14 (5–24) |
| Joint resolution failures out of 30 | 0 | 11 (8–18) | 24 (19–30) |

No gains, misplaced copies, splits or merges were observed here. The targeted runs lose whole locus identities, leaving fewer carriers eligible for masking. Random cuts induced median failure covariance 0.232. Targeted cuts gave median zero despite many joint failures because a completely unresolved locus has no variance. These results establish a possible mechanism only. No paired real assemblies or independent upstream reprocessing were available.

## Profile comparison

DBG 55299ff variation.analyse and allele_profiles use all rate-passing variable nucleotide columns including multiallelic and rare columns, remove incomplete signatures, then apply profile MAF. KOVAR 21bcf65 profiles.Analysis.add_variants intersects retained biallelic pattern masks and applies cleaner.retained to complete signatures. Duplicate binary patterns preserve the same partition. The default profile mode excludes standalone SNP tests. Both definitions reject constants and use inclusive frequency thresholds. The diagnostic inherits the run threshold for both unless --kovar-maf supplies a separate KOVAR profile cutoff. This option never changes site filtering.

profiles.tsv compares unique (locus, mask, positives) tuples. Regenerated native and site matrices, ordered source tables, sample order, cache hashes and callable membership are checked. Splits and merges run from filtered to native before profile frequency exclusions on shared callable observations. A missing grid is separate from changed masks. rare_effect and multi_effect count loci whose retained set changes when that class alone is omitted. These effects can overlap. Filtered signatures are reconstructed from retained columns, without requiring KOVAR.

For independent parity use --kovar-profiles expected.tsv with locus, mask, calls in sample order, leftmost character first sample, one binary string per field. Include one row with dots in both fields for every empty locus. Supply expected.samples.txt with one sample ID per line in original order. Require all loci and zero discordance, identical source inputs, sample order and actual thresholds before considering migration.

The local five-sample reference demo had 33 assigned copies, two unresolved CDSs and five flagged zero cells. All seven families were detected in each sample. The fragmented sample carried five resolved loci versus seven in each other sample. The independent KOVAR loader matched the reconstruction at ten loci, nine empty and one with two retained profiles. This small check cannot validate the production cohort.

Synthetic examples at MAF 0.05 show two native profiles and none filtered for a three-state synonymous column (49/49/2, neutral by assumption). A rare background distinction (49/50/1) leaves two profiles each but only one exact match. Two distinct coding states (50/50) match both ways. A separate 95% call-rate example changes one mask by one sample. No biological effect is inferred from sequence alone.

### Optional export proposal

Keep native files intact. A future separate profiles-v1 directory could contain a manifest with definition IDs native-all-variable-v1 and retained-biallelic-v1, software versions, sample order, bit orientation, thresholds and SHA-256 hashes of graph, alignment index, sources, settings and exported files. Store ordered locus and alignment column IDs with states and pattern IDs, exact source allele IDs, complete mask and positive calls for every signature, counts and exclusion reason. Include explicit empty loci. Require exact per-locus KOVAR parity on production inputs before migration. No new production export is enabled.

## Reference evidence

The audit reads existing overview.html data without executing it. Missing evidence is NA. The demo had five exact and five between-anchor placements. Exact indicates a unique unshared reference hit for an observed allele. Between is interpolation between compatible anchors. Near copies a terminal anchor centre as a one-sided hint. Ambiguous and unmapped remain distinct. Context conflicts do not establish mobility. Independent mobility evidence was unavailable. Retain alleles at their assigned parent loci. Physical separation requires isolate-specific spans on a common replicon, topology and copy resolution. Separate contigs cannot establish distance from the reference ring.

## Minimum change

Keep the mask alongside the original matrix. Compare burden correlations with independent QC within lineages and prevalence strata before changing production calls. Keep assignment, projection and profile defaults unchanged until paired real inputs and complete parity evidence are available.
