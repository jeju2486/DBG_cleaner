"""Download a small, versioned starter panel using the NCBI Datasets REST API."""
from collections import Counter
import csv
from hashlib import sha256
from http.client import HTTPException
import json
from pathlib import Path
import re
from shutil import copyfileobj
from tempfile import TemporaryDirectory
from time import sleep
from urllib.parse import quote, urlencode
from urllib.request import Request, urlopen
from zipfile import BadZipFile, ZipFile

from .inputs import declared_circles, manifest


TAXA = {"neisseria": "Neisseria gonorrhoeae", "klebsiella": "Klebsiella pneumoniae"}
API = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome"
LIMIT = 50


def request(path, params, archive=False):
    url = f"{API}/{path}?{urlencode(params, doseq=True)}"
    mime = "application/zip" if archive else "application/json"
    return urlopen(Request(url, headers={"Accept": mime}), timeout=300)


def select(taxon):
    """Spread the budget across BioProjects. This does not ensure lineage coverage."""
    params = {"filters.assembly_source": "refseq", "filters.assembly_level": "complete_genome",
              "filters.has_annotation": "true", "filters.exclude_atypical": "true",
              "filters.assembly_version": "current", "page_size": 500}
    candidates = {}
    while True:
        with request(f"taxon/{quote(taxon)}/dataset_report", params) as response:
            page = json.load(response)
        for report in page.get("reports", []):
            acc = report["accession"]
            org = report["organism"]
            name = org.get("organism_name") or org.get("organismName", "")
            info = report.get("assembly_info") or report.get("assemblyInfo", {})
            level = info.get("assembly_level") or info.get("assemblyLevel", "")
            if (not re.fullmatch(r"GCF_\d+\.\d+", acc) or
                    not (name == taxon or name.startswith(taxon + " ")) or
                    level.lower().replace("_", " ") != "complete genome"):
                continue
            project = info.get("bioproject_accession") or info.get("bioprojectAccession", "")
            reference = info.get("refseq_category") or info.get("refseqCategory", "")
            candidates[acc] = (project, "reference" in reference.lower())
        token = page.get("next_page_token") or page.get("nextPageToken")
        if not token:
            break
        if token == params.get("page_token"):
            raise ValueError("Repeated NCBI page token")
        params["page_token"] = token
        sleep(0.4)
    if len(candidates) < 2:
        raise ValueError(f"Found only {len(candidates)} eligible assemblies for {taxon}")

    # A stable ordering independent of NCBI's page order or accession age.
    counts, ranked = Counter(), []
    for acc in sorted(candidates, key=lambda a: sha256(a.encode()).digest()):
        project, reference = candidates[acc]
        ranked.append((not reference, counts[project], len(ranked), acc))
        counts[project] += 1
    return {acc: candidates[acc][0] for *_, acc in sorted(ranked)[:LIMIT]}


def download(batch, folder, archive):
    """Only copy the two expected files for each requested accession."""
    params = {"include_annotation_type": ["GENOME_FASTA", "GENOME_GFF"]}
    path = "accession/" + ",".join(batch) + "/download"
    with request(path, params, archive=True) as response, archive.open("wb") as out:
        copyfileobj(response, out)
    with ZipFile(archive) as package:
        for acc in batch:
            prefix = f"ncbi_dataset/data/{acc}/"
            for suffix, ext in (("_genomic.fna", ".fna"), ("genomic.gff", ".gff")):
                matches = [f for f in package.infolist() if f.filename.startswith(prefix)
                           and f.filename.endswith(suffix) and f.file_size]
                if len(matches) != 1:
                    raise ValueError(f"Expected one {ext} file for {acc}, got {len(matches)}")
                with package.open(matches[0]) as src, (folder/(acc+ext)).open("xb") as dst:
                    copyfileobj(src, dst)


def get_panel(root, species, version):
    """Keep the same inputs on retries, even when PPanGGOLiN fails after download."""
    folder = root/"assemblies"/"reference"/"panels"/species/version
    path = folder/"manifest.tsv"
    if folder.exists():
        print("Reusing RefSeq panel:", path, flush=True)
        return manifest(path)
    taxon = TAXA[species]
    print("Selecting complete RefSeq genomes for", taxon, flush=True)
    folder.parent.mkdir(parents=True, exist_ok=True)
    try:
        selected = select(taxon)
        ids = list(selected)
        with TemporaryDirectory(dir=folder.parent) as tmp:
            panel = Path(tmp)/"panel"
            panel.mkdir()
            for start in range(0, len(ids), 10):
                batch = ids[start:start+10]
                print(f"Downloading {taxon} {start+1}–{start+len(batch)} of {len(ids)}", flush=True)
                download(batch, panel, Path(tmp)/"batch.zip")
            with (panel/path.name).open("x", encoding="utf8", newline="") as stream:
                row = csv.writer(stream, delimiter="\t", lineterminator="\n").writerow
                row(["sample", "assembly", "gff", "circular", "bioproject"])
                for acc, project in selected.items():
                    circles = declared_circles(panel/(acc+".gff"))
                    row([acc, acc+".fna", acc+".gff", ",".join(sorted(circles)), project])
            panel.rename(folder)
    except (BadZipFile, HTTPException, OSError, ValueError, KeyError) as exc:
        raise ValueError(f"Cannot prepare {taxon} panel. Retry or supply --panel-manifest. {exc}") from exc
    print("Saved RefSeq panel:", path, flush=True)
    return manifest(path)
