"""Make a reproducible title shortlist from records.py --titles. This is one retrieval route."""
import csv
import re
import sys

# This deliberately broad pass includes irrelevant matches. It is not an exclusion rule.
pattern = re.compile(
    r'205|11001101|\b111\b|ternary|binary (digits?|expansions?)|digit (changes?|patterns?)|'
    r'nonzero (bits?|digits?)|missing digits?|restricted digits?|powers of (?:3|three)\b|'
    r'smooth numbers?|arithmetic tensor geometry|additive complexity|valuation trees|'
    r'automatic sets|partition rank|geometric rank|monniaux|porous invariants|'
    r'binomial coefficients .*modulo|inductive invariants?|sparse polynomials|arithmetic circuits|P.orderings',
    re.IGNORECASE)

out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
out.writerow(["identifier", "topic", "engine", "rank", "matched_text"])
seen = set()
for row in csv.DictReader(sys.stdin, delimiter="\t"):
    key = row["identifier"]
    match = pattern.search(row["title"])
    if match and key not in seen:
        seen.add(key)
        out.writerow([key, row["topic"], row["engine"], row["rank"], match[0]])
