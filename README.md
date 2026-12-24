# PC-012455: Spherical Neutron Shell Gap at $N = 184$ in Superheavy Isotope Chains

Partial, machine-verified contribution to Physics Commons problem **`PC-012455`** (*Spherical neutron shell gap at $N = 184$ in superheavy isotope chains*).

## Summary of Verified Results

1. **Audited spherical Woods–Saxon ensemble (`16,384` records, `156` complete groups):**
   - Verified SHA-256 digests and byte lengths of all 6 compressed source artifacts in `data/manifest.json` (`6/6`), and validated all `16,384` rows across `results_0.json.gz`–`results_3.json.gz` (`0` schema, range, or intra-group parameter-consistency errors).
   - Across `156` complete `(15 Z × 7 N = 105)` groups (`Z = 100..128`, `N = 178..190`), the spherical neutron single-particle gap peaks cleanly at **`N = 184`**: `Δ_n(184) = 2.0811 ± 0.6672 MeV` (median `2.1287 MeV`, strictly positive in `2340/2340 = 100.00%`, all bound `e_{F,n} < 0`), vs `0.8153 MeV` (`N = 178`), `0.0514 MeV` (`N = 180`), `0.0648 MeV` (`N = 182`), and `≤ 0.0070 MeV` (`N = 186–190`).
   - `N = 184` is the strict argmax of `Δ_n` in **`2239/2340` (`95.68%`)** of chains; the remaining `101/2340` (`4.32%`) peak at `N = 178`.
2. **Monotonic weakening with $Z$ and orbital mechanism:**
   - Ensemble-mean `⟨Δ_n(Z, 184)⟩` decreases strictly monotonically across every even step from `Z = 100` (`2.4985 ± 0.4944 MeV`) to `Z = 114` (`2.0945 ± 0.6196 MeV`), `Z = 120` (`1.8756 ± 0.6429 MeV`), `Z = 126` (`1.6616 ± 0.6463 MeV`), and `Z = 128` (`1.5932 ± 0.6457 MeV`), driven by the `s_{1/2}` (`56.62%`, mean `1.6633 MeV`) vs `d_{3/2}` (`43.12%`, mean `2.6264 MeV`) crossing below `N = 184` and sensitivity to `r_0` (`r = -0.5288`), `a` (`+0.5029`), `Z` (`-0.4386`), and `V_{so}` (`+0.2925`).
   - Proton gaps peak at `Z = 120` (`1.3509 ± 0.1662 MeV`) and `Z = 114` (`0.8699 ± 0.3708 MeV`), with weak `Z = 126` (`0.1082 ± 0.2343 MeV`).
3. **Frozen-potential identity & independent Sturm-bisection verification:**
   - Proved and numerically verified `δ_{2n}^{sp}(Z, N) = 2 Δ_n(Z, N)` for a fixed single-particle spectrum (`|err| = 0.00e+00`), with smooth $A$-dependence offset `δ_{2n}^{sp}(184) - 2 Δ_n(184) = -0.1706 ± 0.0220 MeV` across all `2,340` chains.
   - Independently reproduced `solve.cpp` in pure Python stdlib on 4 representative `(Z = 114, N = 184)` rows (`max|δe| = 2.67e-09`, `max|δgap| = 6.18e-10`, `max|δ⟨r²⟩| = 2.53e-07`, exact `(l, 2j)` match), confirming box convergence (`1.81e-05 MeV`) and second-order `O(h^2)` mesh convergence (`ratio = 1.6684` vs `5/3 = 1.6667`).
4. **Explicit scope caveats:**
   - Spherical symmetry is enforced without deformation, pairing, dynamical shape fluctuations, or self-consistent density-functional rearrangement. Single-particle sums (`sumE`) are **not** total binding energies. Positive-energy (box-continuum) states appear at `N ≥ 186` (`202–217 / 2340`) and at large `Z` (up to `907 / 1092` at `Z = 128`).

## Reproduction

Pure Python 3 standard library only (zero external packages required):

```sh
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

Verified byte-identical across two consecutive runs with **12/12 fail-closed tamper tests** rejected.
- `check_output.txt` SHA-256: `c442403a9cc79359c54542d6b940fd0aeced16033d82454bba013da34fd05086`

## Repository Contents

- `proof.md` — full model equations, frozen-potential identity proof, audited tables, convergence checks, scope caveats, and verified references
- `verify.py` / `verify.sh` — self-contained pure-stdlib verifier + 12/12 fail-closed tamper tests
- `check_output.txt` — exact stdout of `bash verify.sh`
- `candidate.json` — machine-readable summary of verified results and diagnostics
- `log.md` — concise verification log
- `data/` — losslessly compressed (`gzip -9 -n`) source artifacts and `data/manifest.json`
