"""Composition key identical to the pipeline's comp_key ('Mo1-S2'), without pymatgen.
Handles plain formulas such as MoS2, Bi2SeTe2, Hf3N2O2 (no parentheses or hydrates)."""
import re
from functools import reduce
from math import gcd


def ckey(formula):
    counts = {}
    for el, n in re.findall(r"([A-Z][a-z]?)(\d*)", str(formula)):
        counts[el] = counts.get(el, 0) + int(n or 1)
    g = reduce(gcd, counts.values())
    return "-".join(f"{e}{counts[e] // g}" for e in sorted(counts))
