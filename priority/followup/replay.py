"""Replay P12–P13 and the log/sample checks for P14–P16. No long trees."""
import os
from pathlib import Path
import re
import shlex
import subprocess
import sys
import tempfile

SRC = Path(__file__).resolve().parents[2] / "205"


def run(*args):
    return subprocess.check_output([str(x) for x in args], cwd=SRC)


def python(script, *args):
    return run(sys.executable, "-B", script, *args).decode()


def build(folder, name):
    exe = Path(folder) / name
    cmd = shlex.split(os.environ.get("CXX", "c++"))
    cmd.extend(shlex.split(os.environ.get("CPPFLAGS", "")))
    cmd.extend(["-std=c++17", "-O3", "-pthread", name + ".cpp", "-o", str(exe)])
    cmd.extend(shlex.split(os.environ.get("LDFLAGS", "")))
    if name != "affine":
        cmd.extend(["-lgmpxx", "-lgmp"])
    subprocess.run(cmd, cwd=SRC, check=True)
    return exe


def affine(folder):
    exe = build(folder, "affine")
    for b in (2, 3, 4):
        assert run(exe, b) == (SRC / f"affine-{b}.log").read_bytes()
        print(f"P12 B={b}: all C++ output matched the original log", flush=True)


def energy():
    log = python("check_young.py")
    assert "integer certificate verified" in log
    for state, top in enumerate((1324303, 1326341, 1324735)):
        assert re.search(rf"state {state} .* ratio at most {top} / 10\^6", log)
    print("P13: all three integer certificates matched", flush=True)


def periodic(folder):
    exe = build(folder, "periodic")
    report = python("check_periodic.py", "--complete")
    assert "totals, maxima 5579636160 167389084800 350391380118 359 423" in report
    for lo, hi, cap in ((1, 6, 2000), (121, 125, 4000)):
        for fast in (0, 1):
            output = run(exe, 30, 1, lo, hi, cap, fast).decode().splitlines()
            stats = tuple(map(int, re.findall(r"(?:seeds|periodic|truncated)=(\d+)", output[0])))
            maxima = tuple(int(re.search(r" p=(\d+)", line)[1]) for line in output[1:3])
            assert len(stats) == 3 and len(maxima) == 2
            assert f"{(30, lo, hi, cap)} {stats + maxima}" in report.splitlines()
    print("P14: five log groups and two reduced ranges, fast paths off/on", flush=True)


def repeats(folder):
    exe = build(folder, "repeats")
    report = python("check_repeats.py", "--program", exe, "--complete")
    assert "small integer comparison passed" in report
    for flip in (0, 1):
        assert f"flip {flip} rows 125" in report
    print("P15: 250 records and five reduced comparisons for each mode", flush=True)


def alphabet(folder):
    exe = build(folder, "alphabet")
    report = python("check_alphabet.py", "--small", "--complete", 9, 10, 11, 12)
    assert "verified alignments 42" in report
    lines = run(exe, 9, 8, 0, 1).decode().splitlines()
    for i, name in enumerate(("limit", "finite")):
        line = lines[i+1]
        assert line.startswith(name + " ")
        counts = dict(re.findall(r"\b(alive|edges|ends|n|p)=(\d+)", line))
        actual = tuple(int(counts[k]) for k in ("alive", "edges", "ends", "n", "p"))
        assert f"B=9 shift=8 v {i} {actual}" in report.splitlines()
    print("P16: 42 alignments and two reduced trees", flush=True)


if __name__ == "__main__":
    if not __debug__ or sys.flags.optimize:
        raise SystemExit("Run without -O or PYTHONOPTIMIZE.")
    with tempfile.TemporaryDirectory() as tmp:
        affine(tmp)
        energy()
        periodic(tmp)
        repeats(tmp)
        alphabet(tmp)
    print("Log and sample checks do not replace the original long searches.")
