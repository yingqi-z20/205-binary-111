"""Index only identifiers and ranks. With --titles also print titles for local screening."""
import argparse
from pathlib import Path
import csv
import json
import sys
from collections import Counter

HERE = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--titles", action="store_true")
    args = parser.parse_args()
    with (HERE / "topics.tsv").open(encoding="utf-8") as f:
        keys = [r["id"] for r in csv.DictReader(f, delimiter="\t")]
    seen, counts = set(), Counter()
    table = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    table.writerow(["topic", "engine", "rank", "identifier"] + (["title"] if args.titles else []))
    for key in keys:
        for engine in ("openalex", "crossref"):
            hits = json.loads((args.folder / f"{key}-{engine}.json").read_text(encoding="utf-8"))
            for rank, hit in enumerate(hits, start=1):
                doi = (hit.get("doi") or hit.get("DOI") or "").strip().lower().removeprefix("https://doi.org/")
                ref = "https://doi.org/" + doi if doi else hit["id"]
                title = hit.get("title") or ""
                if isinstance(title, list):
                    title = " ".join(title)
                table.writerow([key, engine, rank, ref] + ([" ".join(title.split())] if args.titles else []))
                counts[engine] += 1
                seen.add(ref)
    print(dict(counts), "total", sum(counts.values()), "IDs", len(seen),
          "DOIs", sum(s.startswith("https://doi.org/") for s in seen), file=sys.stderr)


if __name__ == "__main__":
    main()
