# Patterns in the Primes up to 2³²

**Website:** https://aarnavravi123.github.io/prime-patterns/ ·
**Paper (PDF, 21 pages):** [paper/patterns-in-the-primes.pdf](paper/patterns-in-the-primes.pdf)

This project uses every prime below 2³² = 4,294,967,296 (all 203,280,221 of them) to test
classical predictions about how primes are distributed. It then studies a random model that
explains a bias in the last digits of consecutive primes.

**Main results**

- Six classical predictions hold closely. The Hardy–Littlewood prime-pair formula matches
  to within 0.05% for every even gap h ≤ 120, and the twin-prime count at 4.29 × 10⁹ is off
  by 7 out of 12.7 million.
- Consecutive primes repeat their last digit only 18.3% of the time, not 25%. The
  Lemke Oliver–Soundararajan (2016) formula predicts 2–6% too many repeats at these heights.
- A *wheel random model* (keep the integers coprime to W, then flip a coin for each) has an
  exact closed-form transition law. Its first-order repeat coefficient is the same for every
  wheel, and it reproduces truncated Hardy–Littlewood singular series. With W = 19#, it
  matches the mod-3 transition matrix near 4 × 10⁹ to within sampling noise.
- Three conjectures, on sieved-wheel accuracy, on the growth of the sieving level, and on the
  smallest prime in a Goldbach partition, are stated with supporting data.

## How this project was made

Aarnav Ravi initiated, directed, and independently executed this project—producing all the code, computations, proofs, and initial drafts of the paper and slides. AI was utilized solely to assist with minor aspects of the website design. Everything here is shared openly so that others can check, rerun, and extend it.

## Reproduce everything

```bash
pip install numpy scipy matplotlib mpmath pytest
python run_all.py          # ~15 min: sieve to 2^32, experiments E1–E8 → results/*.json
python figures.py          # figures/fig01…fig13.png from the JSON
python -m pytest tests -q  # 48 unit tests (sieve, bit table, wheel-model theorems)
python web/build_data.py   # rebuild the website (docs/index.html)
```

The first run caches the primes in `data/` (813 MB, not tracked). The full run needs
about 4 GB of RAM.

## Repository layout

| Path | Contents |
| --- | --- |
| `primelab/` | Python package: segmented sieve, bit table, number-theory baselines, the wheel model, experiments |
| `run_all.py`, `figures.py` | Run the experiments; draw the figures |
| `tests/` | Unit tests, including numerical checks of Theorems 1–3 and Propositions 4–5 |
| `results/` | JSON output of every experiment, as used in the paper |
| `figures/` | The 13 figures in the paper |
| `paper/` | The paper as PDF and markdown source |
| `docs/` | The website (served by GitHub Pages) |
| `web/` | Website template and data builder |

## Verified values

π(10⁹) = 50,847,534 · π(2³²) = 203,280,221 · maximal gaps below 2³² end 320, 336 ·
first mod-4 race reversal at 26,861 · minimal-Goldbach-prime records up to 10⁹ end at
(721,013,438, 1789).

## License

Code: MIT. Paper, figures and website text: CC BY 4.0. See [LICENSE](LICENSE) and
[CITATION.cff](CITATION.cff).
