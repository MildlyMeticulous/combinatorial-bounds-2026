# Three spherical packings

Run `python3 verify.py` offline with Python 3.10+. Every row v in d_n.txt means the unit vector v / sqrt(v dot v). The verifier uses integers and rational arithmetic, checking all pairs. It computes the largest positive squared cosine and rounds its square root upwards to twelve decimal places. Negative dot products cannot exceed the positive maximum. Lower is better.

| Dimension | Points | Cohn table | Certified upper bound |
|---|---:|---:|---:|
| 10 | 88 | 0.318769543536 | 0.318729772526 |
| 9 | 69 | 0.322775636158 | 0.322766827889 |
| 9 | 80 | 0.332666801714 | 0.332664978076 |

Baselines measured on 13 December 2026 from [Henry Cohn's table](https://spherical-codes.org/), [MIT dataset](https://dspace.mit.edu/handle/1721.1/153543). All starting configurations credited there to Vadim Borisov, 2026, Numaro. This is local refinement of existing configurations. The bounds certify improved minimum angular separation relative to those entries. They do not prove global optimality, universal priority, covering error or downstream accuracy.

## Unit-vector exports

Each `d_n_unit.csv` contains one vector per line, no header and 60 digits after the decimal point. Run `python3 verify.py --export` to regenerate the CSVs. Integer square roots and exact midpoint comparisons implement nearest rounding with ties to even. The default verifier reads each file without modifying it, checks correspondence with the integer source and certifies every angle again after exact normalisation of the decimal rows. The check on squared norms permits an absolute deviation of at most $d / 10^{60}$.

## Search and scope

Optional search.py needs NumPy, SciPy and network access. It checks the downloaded seeds against recorded hashes, then uses a squared penalty on dot products above a moving threshold, normalisation, L-BFGS and integer rounding. Results may vary across numerical libraries. Trial outputs are kept separate from the certified witnesses.

Prior check: compared with [Quantavane recorded baselines](https://github.com/arhancanli/quantavane-spherical-codes/blob/main/records/live_table.tsv) and its IMPROVED.tsv. The recorded older cosines were higher. Reviewed [Vahteristo](https://arxiv.org/abs/2610.19988) and searched for the specific cells. The Zenodo API request timed out, so the full additional dataset was not independently excluded.
