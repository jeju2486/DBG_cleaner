"""Render a portable, offline inspection page for a small graph."""
import argparse
import json
from pathlib import Path


def render(dataset, output):
    graph = json.loads((dataset / "graph.json").read_text(encoding="utf8"))
    if graph["schema"] != "dbg-cleaner-1":
        raise ValueError("Unsupported graph schema")
    template = Path(__file__).with_name("viewer.html").read_text(encoding="utf8")
    payload = json.dumps(graph, separators=(",", ":")).replace("<", r"\u003c")
    with output.open("x", encoding="utf8") as stream:
        stream.write(template.replace("/*GRAPH_DATA*/", payload))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    render(args.dataset, args.output)
