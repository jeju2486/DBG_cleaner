"""Generate synthetic assembly and Panaroo-shaped inputs from specified paths."""
import csv
from collections import defaultdict
from pathlib import Path
import argparse

# The two F positions deliberately have identical coding sequences.
PATHS = {
    "insert": ["A X B F1 C D F2 E"],
    "bypass": ["A B F1 C D E"],
    "break": ["A", "B F1 C D F2 E"],
    "reverse": ["A X B F1 C D F2 E"],
    "circle": ["A X B F1 C D F2 E"],
    "unknown": ["A U B F1 C D F2 E", "F?"],
}
RELOCATIONS = {
    "first": ["A B C D F X E"],
    "second": ["A B C X D F E"],
    "third": ["A B F X C D E"],
    "reverse": ["A B F X C D E"],
    "fragment": ["A B", "F X", "C D E"],
}
DNA = dict(A="ATGCCAGACTAA", X="ATGCTTGGTTAA", B="ATGGCTCAGTAA", F="ATGTCGAAGTAA",
           C="ATGAATGCGTAA", D="ATGACACCATAG", E="ATGGAGATCTGA", U="ATGGTCCTTTGA")
UNITS = """101 ATGGCTC
102 ATGGCCC
103 CAGTAA
cf.407 TCGAAG
509 GACTAACC
610 CCGAC
"""


def reverse(dna):
    return dna.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def generate(folder, paths=PATHS):
    folder.mkdir(parents=True, exist_ok=False)
    pan = folder / "panaroo"
    pan.mkdir()
    membership = defaultdict(lambda: defaultdict(list))
    meta = [["gff_file", "scaffold_name", "clustering_id", "annotation_id", "dna_sequence"]]
    manifest = ["sample\tassembly\tgff\tcircular"]
    for s, contigs in paths.items():
        is_reverse = s == "reverse"
        fasta, gff = [], ["##gff-version 3"]
        for i, path in enumerate(contigs, 1):
            contig = f"ctg{i}"
            seq, annotations = "CC", []
            for j, pos in enumerate(path.split()):
                family = pos[0]
                # Feature IDs are intentionally unrelated to the position labels.
                key = f"cds_{i}_{j}"
                dna = DNA[family]
                if family == "B" and s in {"bypass", "break", "circle"}:
                    dna = "ATGGCCCAGTAA"  # synonymous GCT -> GCC
                if family == "B" and s in {"second", "fragment"}:
                    dna = "ATGGCCCAATAA"  # two linked substitutions, one pattern
                if family == "X" and s == "circle":
                    dna = "ATGCTCGGTTAA"
                if family == "E" and s == "unknown":
                    dna = "ATGGAGNTCTGA"
                if family != "U":
                    membership[family][s].append(key)
                    meta.append([s, contig, f"{s}_{i}_{j}", key, dna])
                annotations.append((len(seq) + 1, len(seq) + len(dna), key))
                gap = "CCGAC" if family == "C" else "CC"
                if family == "C" and s == "bypass":
                    gap = "CCGTC"
                seq += dna + gap
            fasta += [">" + contig, reverse(seq) if is_reverse else seq]
            for a, b, key in annotations:
                if is_reverse:
                    a, b = len(seq) - b + 1, len(seq) - a + 1
                strand = "-" if is_reverse else "+"
                gff.append(f"{contig}\tsim\tCDS\t{a}\t{b}\t.\t{strand}\t0\tID={key}")
        (folder / f"{s}.fa").write_text("\n".join(fasta) + "\n", encoding="utf8")
        (folder / f"{s}.gff").write_text("\n".join(gff) + "\n", encoding="utf8")
        circular = "ctg1" if s == "circle" else ""
        manifest.append(f"{s}\t{s}.fa\t{s}.gff\t{circular}")
    (folder / "manifest.tsv").write_text("\n".join(manifest) + "\n", encoding="utf8")
    (folder / "graph.unitigs").write_text(UNITS, encoding="utf8")
    with (pan / "gene_presence_absence.csv").open("w", newline="", encoding="utf8") as f:
        writer = csv.writer(f)
        writer.writerow(["Gene", "Non-unique Gene name", "Annotation", *paths])
        for family, calls in membership.items():
            writer.writerow([family, "", "", *(";".join(calls[s]) for s in paths)])
    with (pan / "gene_data.csv").open("w", newline="", encoding="utf8") as f:
        csv.writer(f).writerows(meta)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--relocations", action="store_true")
    args = parser.parse_args()
    generate(args.folder, RELOCATIONS if args.relocations else PATHS)


if __name__ == "__main__":
    main()
