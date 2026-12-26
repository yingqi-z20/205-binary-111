"""Replay the public bibliographic queries with Python 3.10+, writing metadata to a new directory."""
import argparse
import csv
import json
from pathlib import Path
import subprocess
import time
from urllib.parse import urlencode

HERE = Path(__file__).resolve().parent
CUTOFF = "2026-12-26"
LIMIT = 20


def query_url(engine, query):
    if engine == "openalex":
        return "https://api.openalex.org/works?" + urlencode({
            "search": query, "filter": "to_publication_date:" + CUTOFF,
            "select": "id,doi,title,publication_date", "per_page": LIMIT})
    return "https://api.crossref.org/works?" + urlencode({
        "query.title": query, "filter": "until-pub-date:" + CUTOFF,
        "select": "DOI,title,published", "rows": LIMIT})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--topic", help="only run the given topic, e.g. D01")
    args = parser.parse_args()
    args.folder.mkdir(exist_ok=True, parents=True)
    with (HERE / "topics.tsv").open(encoding="utf-8") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    if args.topic and not any(r["id"] == args.topic for r in rows):
        parser.error("unknown topic")
    for row in rows:
        key = row["id"]
        if args.topic and args.topic != key:
            continue
        for engine in ("openalex", "crossref"):
            path = args.folder / f"{key}-{engine}.json"
            if path.exists():
                continue
            url = query_url(engine, row["query"])
            process = subprocess.run(["curl", "-q", "-4", "--silent", "--show-error", "--fail",
                                      "--max-time", "25", "--connect-timeout", "10", url],
                                     stdout=subprocess.PIPE)
            time.sleep(0.4)
            if process.returncode:
                print(key, engine, "HTTP error", flush=True)
                continue
            data = json.loads(process.stdout)
            hits = data["results"] if engine == "openalex" else data["message"]["items"]
            path.write_text(json.dumps(hits, ensure_ascii=False, indent=2), encoding="utf-8")
            print(key, engine, len(hits), flush=True)


if __name__ == "__main__":
    main()
