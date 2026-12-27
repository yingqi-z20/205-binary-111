"""Offline checks for the v0.3.0 supplement. Use Python 3.10+ without -O."""
import csv
import re
import subprocess
import sys
from collections import Counter
from pathlib import Path
from urllib.parse import unquote, urlsplit


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
FIRST = ("https://github.com/yingqi-z20/205-binary-111/blob/"
         "b5c86ef44d88c1a24db5638b3b8f2d224c2b85a6/")
TAG = "https://github.com/yingqi-z20/205-binary-111/blob/v0.3.0/priority/followup/"
CLAIMS = dict(zip(["A22", "M03", "A30", "A78", "A08", "A09", "A11"],
                  [f"P{i}" for i in range(10, 17)]))


def read(path):
    return path.read_text(encoding="utf-8")


def rows(name):
    with (HERE / name).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def check_items():
    records = rows("review.tsv")
    assert all(all(r.values()) if r["编号"].startswith("M") else
               all(v for k, v in r.items() if k != "首版编号及定位") for r in records)
    index = {r["编号"]: r for r in records}
    assert len(index) == len(records) == 70
    expected = {"直推": 1, "同源": 3, "部分": 22, "保留": 37}
    expected.update({p: 1 for p in CLAIMS.values()})
    assert Counter(r["本轮判断"] for r in records) == expected
    assert {k: r["本轮判断"] for k, r in index.items() if r["本轮判断"].startswith("P")} == CLAIMS
    public = read(ROOT / "PRIORITY.md")
    intro = read(HERE / "README.md")
    keys, labels, sources = set(), set(), set()
    for group, file, size in (("A", "NOTES", 20), ("M", "MAIN", 37), ("B", "NEXT", 13)):
        doc = read(HERE / (group + ".md"))
        links = [line for line in read(HERE.parent / (file + ".md")).splitlines()
                 if " | 待查 | " in line]
        assert len(links) == size
        anchors = re.findall(r'<a id="([amb]\d\d)"></a>', doc)
        assert len(anchors) == size and len(set(anchors)) == size
        for line in links:
            label = line.split(" | ")[0][2:]
            key = group + ("20" if label == "补记" else label.zfill(2))
            assert key not in keys
            keys.add(key)
            r = index[key]
            st = r["本轮判断"]
            addr = group + ".md#" + key.lower()
            assert r["首轮状态"] == "待查" and r["检索组"] == key
            assert r["本轮说明"] == TAG + addr
            assert f"[复查 {key} · {st}](followup/{addr})" in line
            assert f"]({addr})" in intro
            fragment = doc.split(f'<a id="{key.lower()}"></a>\n\n', 1)[1].split('<a id="', 1)[0]
            assert f'## {key}　{r["标题"]}\n' in fragment
            assert r["比较与边界"] in fragment
            title, path = re.search(r'\[(.*?)\]\(\.\./([^)]+)\)', line).groups()
            assert r["标题"] == title and r["首版原文"] == FIRST + path
            assert f"]({FIRST}{path})" in fragment
            parts = re.findall(r'\[(\d+\.\d+)\]\(\.\./([^)]+)\)', line)
            assert r["首版编号及定位"] == " ".join(k + "=" + FIRST + x for k, x in parts)
            for k, x in parts:
                assert k not in labels and f'[{k}]({FIRST}{x})' in fragment
                labels.add(k)
            for ref in r["对照来源"].split(","):
                assert f'[{ref}](' in fragment
                if ref.startswith("Y"):
                    sources.add(ref)
            if key in CLAIMS:
                assert f'[{st}](../../PRIORITY.md#{st.lower()})' in fragment
                section = public.split(f'<a id="{st.lower()}"></a>', 1)[1].split('<a id="', 1)[0]
                assert f"]({FIRST}{path}" in section and f"](priority/followup/{addr})" in section
            else:
                assert f"**{st}**" in fragment
    assert keys == set(index) and len(labels) == 83
    assert sources == {f"Y{i}" for i in range(1, 31)}
    print("70 original pending rows, 83 theorem links, 30 reference groups, P10-P16 matched")
    return keys


def check_queries(keys):
    data = rows("queries.tsv")
    assert Counter(r["channel"] for r in data) == {
        "search_query": 248, "literature_search_query": 26}
    assert len({r["query"] for r in data}) == len(data) == 274
    groups = {r["group"] for r in data}
    assert len(groups) == 137 and keys <= groups
    assert {(r["group"], r["seq"]) for r in data} == {
        (g, i) for g in groups for i in ("1", "2")}
    assert all(r["group"].endswith("L") == (r["channel"] == "literature_search_query")
               for r in data)
    print("274 distinct query strings, two per item plus 67 cross-check groups")


def check_links():
    n = 0
    for doc in HERE.glob("*.md"):
        data = read(doc)
        anchors = re.findall(r'<a id="([^"]+)"', data)
        assert len(anchors) == len(set(anchors))
        for link in re.findall(r"\]\(([^)\n]+)\)", data):
            base = HERE
            if link.startswith(FIRST):
                base, link = ROOT, link[len(FIRST):]
            elif link.startswith("https://"):
                continue
            url = urlsplit(link)
            path = (base / unquote(url.path)).resolve()
            assert path.is_relative_to(ROOT) and path.is_file(), (doc, link)
            frag = unquote(url.fragment)
            if frag:
                body = read(path)
                if re.fullmatch("L[0-9]+", frag):
                    assert 0 < int(frag[1:]) <= len(body.splitlines())
                else:
                    assert f'id="{frag}"' in body or f"# {frag}" in body, link
            n += 1
    print(n, "internal and first-edition links checked against included files")


if __name__ == "__main__":
    if not __debug__ or sys.flags.optimize:
        raise SystemExit("Run without -O or PYTHONOPTIMIZE.")
    check_queries(check_items())
    check_links()
    subprocess.run([sys.executable, "-B", str(HERE / "certificates.py")], check=True)
