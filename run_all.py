"""
run_all.py — reproduce every number in the paper.

Usage:  python run_all.py [experiment ...]
        (no arguments = run everything; results go to results/<name>.json)

Runtime on a 2-core / 8 GB machine: roughly 10–15 minutes for the full set,
dominated by the sieve to 2^32 (≈25 s), the prime-pair scan (h = 2..120) and
the minimal-Goldbach-prime verification up to 10^9.
"""
import json, sys, time
import numpy as np

from primelab.sieve import cached_primes
from primelab.bits import PrimeBits
from primelab import experiments as E

LIMIT = 2 ** 32 - 1


def save(name, obj):
    with open(f"results/{name}.json", "w") as f:
        json.dump(obj, f)


def main(which):
    t0 = time.time()
    primes = cached_primes(LIMIT)
    print(f"pi(2^32) = {len(primes):,}  [{time.time()-t0:.1f}s]")
    bits = None
    need_bits = {"pairs", "goldbach", "polynomials"}
    if need_bits & set(which):
        bits = PrimeBits(primes, LIMIT)
    rng = np.random.default_rng(20261114)
    jobs = {
        "counting":    lambda: E.exp_counting(primes),
        "races":       lambda: E.exp_races(primes),
        "gaps":        lambda: E.exp_gaps(primes),
        "pairs":       lambda: E.exp_pairs(primes, bits),
        "residues":    lambda: E.exp_residues(primes),
        "wheel":       lambda: E.exp_wheel(primes, json.load(open("results/residues.json")), rng),
        "goldbach":    lambda: E.exp_goldbach(primes, bits),
        "polynomials": lambda: E.exp_polynomials(primes, bits),
        "explicit":    lambda: E.exp_explicit_formula(primes),
    }
    for name in which:
        t = time.time()
        save(name, jobs[name]())
        print(f"{name:12s} done in {time.time()-t:6.1f}s")


if __name__ == "__main__":
    ALL = ["counting", "races", "gaps", "pairs", "residues", "wheel",
           "goldbach", "polynomials", "explicit"]
    main(sys.argv[1:] or ALL)
