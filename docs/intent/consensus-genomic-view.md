# Consensus genomic view for DBG cleaner

## Why

KOVAR users need to see where variation occurs relative to conserved genes
across fragmented assemblies. The current overview places loci in order of
first discovery. In the 988-isolate Klebsiella overview all 1,910 core loci
appear within the first 4,228 of 27,959 slots. That reflects sample order.
The goal is a reference-independent view that distinguishes conserved order,
alternative paths and uncertainty.

## What the viewer should show

- Keep the compact circular overview and adjacent locus panel. Use relative
  order within supported backbone segments. Mark breaks explicitly. The
  ring is a display surface and must not imply one complete circular genome.
- Derive order from recurring, oriented anchor traversals in observed contig
  paths. Count distinct supporting isolates. Separate the evidence for
  relative order from evidence for direct physical adjacency. Show competing
  paths without joining unrelated fragments or inventing a consensus genome.
- Show accessory loci in their supported intervals. Preserve distinct copies
  and alternative placements. Keep core/accessory colour independent of
  placement confidence. Retain radial counts of patterns or original alleles.
- Make disconnected segments, ambiguous placements and unpositioned records
  discoverable without assigning arbitrary angles on the backbone. Distinguish
  a CDS with known local coordinates but no shared position from an unplaced
  Panaroo record. Keep counts in their own units.
- On selection, show component and relative rank or anchor interval, direction,
  supporting isolate counts and competing contexts. Provide an isolate selector
  for original contig, CDS start, end, strand and copy. Label alignment columns
  separately from genomic coordinates. Keep the full contig paths panel hidden.

## Success

Changing sample or file order leaves placement unchanged apart from equivalent
rotation or reversal. A supported insertion appears between its anchors.
Selecting either copy of a repeat shows its own evidence. A gap, an unresolved
intervening CDS or the end of an open contig does not create a direct edge.
An ambiguous position remains visible as ambiguous. Each displayed coordinate
can be traced to an original occurrence.

## Out of scope

No reference genome requirement, forced ring closure, artificial even spacing
of core genes, invented base-pair coordinates, or physical distances derived
from rank. Do not change locus calls, graph evidence, allele filters, KOVAR
calculations or checkpoints. Do not infer chromosome or plasmid identity
solely from graph connectivity.
