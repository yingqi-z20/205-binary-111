"""Offline integrity checks for the review tables, archived links and search metadata."""
import csv
import re
from collections import Counter
from pathlib import Path
from urllib.parse import unquote, urlsplit

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
PREFIX = ("https://github.com/yingqi-z20/205-binary-111/blob/"
          "b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/")


def entries(name):
    with (HERE / name).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def check_search():
    topics = {r["id"] for r in entries("topics.tsv")}
    assert topics == {f"{a}{i:02d}" for a in "DSCLT" for i in range(1, 13)}
    hits = entries("records.tsv")
    assert Counter(r["engine"] for r in hits) == {"openalex": 1060, "crossref": 1200}
    ids = {r["identifier"] for r in hits}
    assert len(ids) == 1964 and sum(k.startswith("https://doi.org/") for k in ids) == 1870
    index = {}
    for t in topics:
        for engine in ("openalex", "crossref"):
            matches = [r for r in hits if r["engine"] == engine and r["topic"] == t]
            assert 0 < len(matches) <= 20
            for i, r in enumerate(matches, 1):
                assert i == int(r["rank"])
                index[t, engine, str(i)] = r["identifier"]
    assert len(index) == len(hits)
    screening = entries("screened.tsv")
    assert len(screening) == len({r["identifier"] for r in screening}) == 157
    for r in screening:
        assert index[r["topic"], r["engine"], r["rank"]] == r["identifier"]
    terms = entries("web-search.tsv")
    assert len({r["group"] for r in terms}) == 102
    assert len({r["query"] for r in terms}) == 210
    assert Counter(r["channel"] for r in terms) == {"literature_search_query": 49, "search_query": 161}
    print("120 database responses, 2260 records, 1964 identifiers, 157 title matches, 210 queries")


def check_reviews():
    md = (HERE / "MAIN.md").read_text(encoding="utf-8")
    idx = (ROOT / "research205/INDEX.md").read_text(encoding="utf-8")
    original = re.findall(r'^\| ([^|]*?\d+\.\d+) \| \[(.*?)\]\(src/([^)]+)\) \| (\d+) \|', idx, re.M)
    rows = entries("theorems.tsv")
    assert len(original) == len(rows) == len({r["编号"] for r in rows}) == 190
    for (label, name, src, page), r in zip(original, rows):
        assert (label, "research205/src/"+src, page) == (r["编号"], r["源码"], r["总稿页码"])
        assert name in r["名称或标签"]
        url = r["首版原文定位"]
        assert url.startswith(PREFIX+r["源码"]+"#L")
        line = int(url.split("#L")[1])
        assert name in (ROOT / r["源码"]).read_text(encoding="utf-8").splitlines()[line-1]
        assert f'[{label.split()[-1]}](../{r["源码"]}#L{line})' in md
    counts = Counter()
    for filename, expected in (("NOTES.md", 84), ("MAIN.md", 94), ("NEXT.md", 24)):
        lines = (HERE / filename).read_text(encoding="utf-8").splitlines()
        items = [line.split(" | ") for line in lines if re.match(r"^\| (?:\d+|补记|短稿 \d+) \| ", line)]
        assert len(items) == len({row[0] for row in items}) == expected
        for row in items:
            assert len(row) == 5, row
            m = re.search(r'\[(P\d)\]', row[2])
            counts[m[1] if m else row[2]] += 1
    expected = {"待查": 70, "应用": 57, "合并": 54, "条件": 5, "未完": 4, "前例": 2}
    expected.update({f"P{i}": 2 if i == 4 else 1 for i in range(1, 10)})
    assert counts == expected, counts
    print("202 review entries, 190 theorem references and 9 scoped statements")


def check_links():
    n = 0
    for doc in [ROOT / "PRIORITY.md", *HERE.glob("*.md")]:
        for link in re.findall(r"\]\(([^)\n]+)\)", doc.read_text(encoding="utf-8")):
            if link.startswith(PREFIX):
                base, link = ROOT, link[len(PREFIX):]
            elif link.startswith("https://"):
                continue
            else:
                base = doc.parent
            url = urlsplit(link)
            path = (base / unquote(url.path)).resolve()
            assert path.is_relative_to(ROOT) and path.is_file(), (doc.name, link)
            fragment = unquote(url.fragment)
            if fragment:
                data = path.read_text(encoding="utf-8")
                if fragment.startswith("L") and fragment[1:].isdigit():
                    assert 0 < int(fragment[1:]) <= len(data.splitlines())
                else:
                    assert f'id="{fragment}"' in data or f"# {fragment}" in data, link
            n += 1
    print(n, "local and archived paths checked against the included files")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    check_search()
    check_reviews()
    check_links()
