"""PPanGGOLiN CLI boundary. All intermediate files stay in caller-owned staging."""
import os
from pathlib import Path
from shutil import copyfileobj
import subprocess

from .inputs import has_embedded_fasta, reader


def _run(*args, capture=False):
    executable = os.environ.get("PPANGGOLIN") or "ppanggolin"
    try:
        return subprocess.run([executable, *args], check=True, text=True,
                              stdout=subprocess.PIPE if capture else None).stdout
    except OSError as exc:
        raise ValueError(f"Cannot run {executable!r}. Install PPanGGOLiN or set PPANGGOLIN "
                         f"to its executable. {exc}") from exc
    except subprocess.CalledProcessError as exc:
        raise ValueError(f"PPanGGOLiN {args[0]} failed (exit {exc.returncode}). "
                         "See the tool output above.") from exc


def tool_version():
    version = _run("--version", capture=True).strip()
    if not version:
        raise ValueError("PPanGGOLiN did not report its version")
    return version


def _line(name, path, circles):
    fields = [name, str(path), *sorted(circles)]
    if any(c in field for field in fields for c in "\t\r\n"):
        raise ValueError(f"Invalid PPanGGOLiN manifest field for {name!r}")
    return "\t".join(fields) + "\n"


def _manifests(samples, work, panel):
    """Preserve annotation IDs and the caller's choice of sequence source."""
    annotations, fastas = [], []
    external = any(a != g for a, g, _ in samples.values())
    for i, (name, (assembly, gff, circles)) in enumerate(samples.items()):
        if (not name or name.startswith("#") or name in {".", ".."} or
                any(c.isspace() or c in "/\\:" for c in name)):
            raise ValueError(f"Invalid PPanGGOLiN genome name {name!r}")
        assembly, gff = assembly.absolute(), gff.absolute()
        if assembly != gff:
            # In PPanGGOLiN 2.3.3 the projection reader corrects origin-spanning
            # CDS coordinates only when it reads the DNA from the GFF itself.
            embed = bool(circles) and not panel
            if embed or has_embedded_fasta(gff):
                # Always honor the manifest's explicit assembly override.
                with reader(gff) as src:
                    gff = work / f"annotation-{i}.gff"
                    with gff.open("x", encoding="utf8", newline="") as dst:
                        for line in src:
                            if line.strip() == "##FASTA":
                                break
                            dst.write(line.rstrip("\r\n") + "\n")
                        if embed:
                            dst.write("##FASTA\n")
                            with reader(assembly) as fasta:
                                copyfileobj(fasta, dst)
            if not embed:
                fastas.append(_line(name, assembly, circles))
        elif panel and external:
            # panrgp requires the complete FASTA list in a mixed panel, while
            # projection accepts just the genomes lacking embedded sequences.
            with reader(gff) as src:
                if not any(line.strip() == "##FASTA" for line in src):
                    raise ValueError(f"Missing embedded FASTA in {gff}")
                assembly = work / f"assembly-{i}.fna"
                with assembly.open("x", encoding="utf8", newline="") as dst:
                    copyfileobj(src, dst)
            fastas.append(_line(name, assembly, circles))
        annotations.append(_line(name, gff, circles))
    args = []
    for option, lines in (("anno", annotations), ("fasta", fastas)):
        if lines:
            path = work / f"{option}.tsv"
            with path.open("x", encoding="utf8", newline="") as out:
                out.writelines(lines)
            args.extend(["--" + option, path])
    return args


def _require(path):
    if not path.is_file() or not path.stat().st_size:
        raise ValueError(f"Missing or empty PPanGGOLiN output: {path}")


def prepare_tables(samples, work: Path, threads: int, pangenome: Path | None = None
                   ) -> tuple[Path, dict[str, Path]]:
    """Return per-occurrence tables alongside the frozen HDF5 map."""
    if not samples or threads < 1:
        raise ValueError("Expected PPanGGOLiN samples and a positive thread count")
    work = work.resolve()
    inputs = _manifests(samples, work, panel=pangenome is None)
    (work / "version.txt").write_text(tool_version() + "\n", encoding="utf8")
    cpu = ["--cpu", str(threads)]
    if pangenome is None:
        pangenome = work / "panel" / "pangenome.h5"
        _run("panrgp", *inputs, *cpu, "--no_flat_files", "-o", pangenome.parent)
        _require(pangenome)
        out = work / "genomes"
        _run("write_genomes", "-p", pangenome, "--table", *cpu, "-o", out)
        tables = {s: out / "table" / f"{s}.tsv" for s in samples}
    else:
        pangenome = pangenome.absolute()
        _require(pangenome)
        out = work / "projection"
        _run("projection", "-p", pangenome, *inputs, "--table", *cpu, "-o", out)
        tables = {s: out / s / f"{s}.tsv" for s in samples}
    for path in tables.values():
        _require(path)
    return pangenome, tables
