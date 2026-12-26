"""Compile only the 19 manuscripts. All build products go to a separate directory."""
import concurrent.futures
import re
import subprocess
import sys
from pathlib import Path

root = Path(__file__).resolve().parents[1]
out = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else root / "build"
out.mkdir(exist_ok=True, parents=True)

def compile_paper(source):
    folder = out / source.stem
    folder.mkdir(exist_ok=True)
    for _ in range(3):
        with (folder / "build.txt").open("wb") as f:
            subprocess.run(["xelatex", "-no-shell-escape", "-halt-on-error", "-interaction=nonstopmode",
                            "-output-directory=" + str(folder), source.name], cwd=root, check=True,
                           stdout=f, stderr=subprocess.STDOUT)
    log = (folder / "build.txt").read_text()
    issues = [s.strip() for s in log.splitlines() if re.search("Warning|Overfull|Underfull|Missing character:|^!",s)]
    if any("Missing character:" in issue for issue in issues):
        raise RuntimeError(f"Missing glyph in {source.name}: {issues}")
    return source.name, issues
if __name__ == "__main__":
    papers = sorted(root.glob("*.tex"))
    assert len(papers)==19
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
        for name, issues in pool.map(compile_paper,papers):
            print(name,"OK",*issues,flush=True)
