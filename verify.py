"""Recheck selected finite claims in the public 205 notes, using Python 3.10+."""
from pathlib import Path
import ast
import subprocess
import sys

ROOT = Path(__file__).resolve().parent


def run(script, *args):
    path = ROOT / script
    result = subprocess.run(
        [sys.executable, "-B", path.name, *args],
        cwd=path.parent, check=True, stdout=subprocess.PIPE, text=True,
    )
    return result.stdout


def check_batches():
    output = run("205/check_hilo.py", "--complete")
    totals = next(s for s in output.splitlines() if s.startswith("all batches "))
    assert ast.literal_eval(totals.removeprefix("all batches ")) == {
        "seeds": 55403, "rows": 67681576758, "both": 6427984995536,
        "medium": 822979265008, "no128": 28851229612, "no192": 135471230,
        "no512": 0,
    }
    assert "retained maximum, first m 412 6002868422175862" in output
    files = list((ROOT / "205").glob("hilo-*.log"))
    assert len(files) == 16
    # The archival log order depends on the filesystem.
    saved = (ROOT / "205/checkpoints/hilo-audit.txt").read_text(encoding="utf-8")
    assert sorted(saved.splitlines()) == sorted(output.splitlines())
    print("OK  2^20 even exponents in a small test, 16 batch logs, final count 0")


def check_examples():
    for m, bits in [(0, "11001101"), (1, "1001100111"),
                    (2, "11100110101"), (4, "100000011011101")]:
        assert format(205 * 3**m, "b") == bits
    # Direct string search, independent of the shift-and-mask test in 205/check.py.
    first = [next(m for m in range(1, 23) if '111' not in bin(n * 3**m))
             for n in range(1, 205)]
    assert [n for n, m in enumerate(first, 1) if m == 22] == [85, 170]
    assert run("205/blocks.py").splitlines() == ["128 18", "280 60", "5459 114", "4123 121"]
    print("OK  introductory examples, inputs 1 to 204, repeated-block checks")


def check_appendices():
    for script in ("205/fourier.py", "research205-next/check_cover.py",
                   "research205-next/mask_cover.py"):
        name = Path(script).stem
        record = ROOT / "research205-next/checks" / (name + ".txt")
        assert run(script).splitlines() == record.read_text(encoding="utf-8").splitlines(), name
        print("OK ", script)


if __name__ == "__main__":
    if not __debug__ or sys.flags.optimize:
        raise SystemExit("Run without -O or PYTHONOPTIMIZE.")
    check_examples()
    check_batches()
    check_appendices()
    print("Limited checks only. No full 2^54 rerun or verification of general proofs.")
