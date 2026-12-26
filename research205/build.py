"""Build the Chinese research manuscript or a subset of the four short papers.

python3 build.py                  # all five PDFs in build/
python3 build.py main core        # selected titles
Requires XeLaTeX, ctex, Fandol and the packages listed in src/preamble.tex.
The standalone matrix source is already included. See src/make_matrix.py
if editing the sections shared with the main manuscript.
"""
import argparse
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parent
TITLES = {
    "main": "205-算术张量几何与二进制禁串-研究总稿",
    "core": "205-三进分离的精确代价",
    "bin": "205-二项式系数与进位",
    "matrix": "205-三的幂与合法平方的有理函数矩阵比较",
    "box": "205-两种算术误差下的分拆秩与几何秩",
}

def compile_one(stem, output):
    with tempfile.TemporaryDirectory(prefix="research205-") as tmp:
        folder = Path(tmp)
        for n in range(1, 6):
            cmd = ["xelatex", "-no-shell-escape", "-halt-on-error",
                   "-interaction=nonstopmode", "-output-directory=" + tmp, stem + ".tex"]
            run = subprocess.run(cmd, cwd=ROOT/"src", stdout=subprocess.PIPE,
                                 stderr=subprocess.STDOUT, text=True, errors="replace")
            log = run.stdout
            if run.returncode:
                print(log[-3000:])
                raise RuntimeError("XeLaTeX failed on " + stem)
            issues = [line for line in log.splitlines() if re.search(
                r"Warning:|Overfull |Underfull |Missing character:|^! ",line)]
            if n >= 2 and not issues:
                break
            if n >= 3 and not re.search("Rerun|undefined|rerun", log):
                break
        if issues:
            print("\n".join(issues))
            if any(not line.startswith("Underfull ") for line in issues):
                raise RuntimeError("Unresolved typesetting issues in " + stem)
        pdf = folder / (stem + ".pdf")
        if not pdf.exists():
            raise RuntimeError("Missing PDF for " + stem)
        out = output/(TITLES[stem]+".pdf")
        shutil.copyfile(pdf, out)
        print(stem, "passes", n, "file", out.name, "bytes", out.stat().st_size, flush=True)

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, default=ROOT/"build")
    p.add_argument("titles", nargs="*", help="main, core, bin, matrix, box")
    args = p.parse_args()
    if set(args.titles)-set(TITLES):
        p.error("Unknown stem. Select from " + ", ".join(TITLES))
    args.output.mkdir(parents=True, exist_ok=True)
    for title in args.titles or TITLES:
        compile_one(title,args.output)
