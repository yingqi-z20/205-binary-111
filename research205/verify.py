"""Verify the archived numerical inputs and run the accompanying examples.

Run without switches for the ordinary Python checks and the shallow tree test.
--moments checks all five moment tables and their exponent margins.
--seven runs the independent seven-position automaton certificate (large).
--trees recomputes both full sparse trees (very large).
--only skips the default checks. No command regenerates search weights.
"""
import argparse
from pathlib import Path
import subprocess
import sys
import tempfile
import os
import shlex

ROOT = Path(__file__).resolve().parent
CHECKS = ROOT / "checks"
PY = [sys.executable, "-B", "-u"]

def run(*args):
    print("\n==", " ".join(str(i) for i in args[1:]), flush=True)
    subprocess.run(args, cwd=CHECKS, check=True)

def build(stem, folder):
    out = str(Path(folder) / stem)
    run(*shlex.split(os.environ.get("CXX","c++")), "-std=c++17", "-O3",
        stem + ".cpp", "-o", out)
    return out

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--moments", action="store_true")
    parser.add_argument("--seven", action="store_true")
    parser.add_argument("--trees", action="store_true")
    parser.add_argument("--only", action="store_true")
    a = parser.parse_args()
    if a.only and not any((a.moments, a.seven, a.trees)):
        parser.error("--only needs at least one of --moments, --seven or --trees.")
    if not __debug__ or os.environ.get('PYTHONOPTIMIZE'):
        parser.error("Please run Python without -O or PYTHONOPTIMIZE.")
    print("Python", sys.version.split()[0], flush=True)
    with tempfile.TemporaryDirectory() as folder:
        if not a.only:
            for script in ["verify_certificate.py", "weighted_certificate.py",
                           *sorted(p.name for p in CHECKS.glob("*_checks.py")),
                           "binomial_deep.py"]:
                run(*PY, script)
        if not a.only or a.trees:
            tree = build("signed_tree", folder)
            if not a.only:
                run(*PY, "signed_reference.py", tree, "--depth", "3",
                    "--signed", "signed7.txt", "--ordinary", "ordinary8.txt")
            if a.trees:
                for dep, kind in [(7, "signed"), (8, "ordinary")]:
                    print("Recomputing", kind, "depth", dep, flush=True)
                    res = subprocess.check_output([tree, str(dep), kind], cwd=CHECKS)
                    if res.split() != (CHECKS / (kind + str(dep) + ".txt")).read_bytes().split():
                        raise RuntimeError("Deep tree mismatch for " + kind)
                    print("Matched", kind, dep, flush=True)
        if a.moments:
            run(*PY, "moment_certificate.py")
        if a.seven:
            run(build("seven_graph", folder))
    print("\nAll requested checks completed.", flush=True)

if __name__ == "__main__":
    main()
