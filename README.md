# PC-012455: Spherical Neutron Shell Gap at $N = 184$ in Superheavy Isotope Chains

Partial, machine-verified contribution to Physics Commons problem **`PC-012455`** (*Spherical neutron shell gap at $N = 184$ in superheavy isotope chains*).

## Summary of Verified Results

1. **Audited spherical Woods–Saxon ensemble (`16,384` records, `156` complete groups):**
   - Verified SHA-256 digests and byte lengths of all 9 compressed source artifacts in `data/manifest.json` (`9/9`), and validated all `16,384` rows across `results_0.json.gz`–`results_3.json.gz` (`0` schema, range, or intra-group parameter-consistency errors).
   - Across `156` complete `(15 Z × 7 N = 105)` groups (`Z = 100..128`, `N = 178..190`), the spherical neutron single-particle gap peaks cleanly at **`N = 184`**: `Δ_n(184) = 2.0811 ± 0.6672 MeV` (median `2.1287 MeV`, strictly positive in `2340/2340 = 100.00%`, all bound `e_{F,n} < 0`), vs `0.8153 MeV` (`N = 178`), `0.0514 MeV` (`N = 180`), `0.0648 MeV` (`N = 182`), and `≤ 0.0070 MeV` (`N = 186–190`).
   - `N = 184` is the strict argmax of `Δ_n` in **`2239/2340` (`95.68%`)** of chains; the remaining `101/2340` (`4.32%`) peak at `N = 178`.
2. **Monotonic weakening with $Z$ and orbital mechanism:**
   - Ensemble-mean `⟨Δ_n(Z, 184)⟩` decreases strictly monotonically across every even step from `Z = 100` (`2.4985 ± 0.4944 MeV`) to `Z = 114` (`2.0945 ± 0.6196 MeV`), `Z = 120` (`1.8756 ± 0.6429 MeV`), `Z = 126` (`1.6616 ± 0.6463 MeV`), and `Z = 128` (`1.5932 ± 0.6457 MeV`). Fixed-parameter checks show this drop is **not** driven by the `s_{1/2}`–`d_{3/2}` crossing (`33` non-crossing `s_{1/2}`-only draws lose `1.110 MeV` on average vs `1.037 MeV` in `94` crossing draws; per `ΔZ=+2` step: `-0.0838 MeV` for `d_{3/2}` vs `-0.0811 MeV` for `s_{1/2}`), while across draws `r_0` (`r = -0.5288`), `a` (`+0.5029`), `Z` (`-0.4386`), and `V_{so}` (`+0.2925`) control the gap magnitude.
   - Proton gaps peak at `Z = 120` (`1.3509 ± 0.1662 MeV`) and `Z = 114` (`0.8699 ± 0.3708 MeV`), with weak `Z = 126` (`0.1082 ± 0.2343 MeV`).
3. **Frozen-potential identity & independent Sturm-bisection verification:**
   - Proved and numerically verified `δ_{2n}^{sp}(Z, N) = 2 Δ_n(Z, N)` for a fixed single-particle spectrum (`|err| = 0.00e+00`), with smooth $A$-dependence offset `δ_{2n}^{sp}(184) - 2 Δ_n(184) = -0.1706 ± 0.0220 MeV` across all `2,340` chains.
   - Independently reproduced `solve.cpp` in pure Python stdlib on 4 representative `(Z = 114, N = 184)` rows (`max|δe| = 2.67e-09`, `max|δgap| = 6.18e-10`, `max|δ⟨r²⟩| = 2.53e-07`, exact `(l, 2j)` match), confirming box convergence (`1.81e-05 MeV`) and second-order `O(h^2)` mesh convergence (`ratio = 1.6684` vs `5/3 = 1.6667`).
4. **Revision 1 additions — Bender et al. (1999) comparison, official AME2020 masses, and deformed Woods–Saxon + BCS sensitivity (`data/ame2020_even_z98_118.json.gz`, `data/deformed_ws_scan.json.gz`):**
   - Verified directly against Bender et al. (1999, *Phys. Rev. C* **60**, 034304, `nucl-th/9906030`): all 11 mean-field forces show a spherical single-neutron gap at `N = 184`, though the RMF gaps are smaller and in `NL3` *"the major shell closure at N = 184 has vanished."*
   - Official AME2020 (`mass_1.mas20.txt`, `77` even-even `Z = 98..118` nuclides: `24` measured, `53` `#`-extrapolated) shows measured `δ_{2n}` peaking at the deformed closure `N = 152` (`Cf: 0.932±0.006`, `Fm: 1.341±0.013`, `No: 1.248±0.023 MeV`) and ending at `N = 158` (`S_{2n}`, `^{266}Hs`) / `N = 154` (`δ_{2n}`), `26–30` neutrons below `N = 184`.
   - Verified axially deformed Woods–Saxon + exact Hermitian deformed spin-orbit + constant-$G$ BCS ($G_n = 19/A$, `±6 MeV` window; rigid-shift SO test `max|ΔE| = 0.001588 MeV`): at `Fm (Z=100)`, `β_2 = 0` yields zero `N=152` gap (`0.000 MeV`, spurious `N=148` gap `1.988 MeV`), whereas `β_2 = 0.25` opens `N=152` (`0.361 MeV`, `4×` higher `δ_{2n}^{BCS}`); at `Z=114, 120, 126`, `β_2 = 0` gives `δ_{2n}^{BCS}(184) = 2.689, 2.355, 2.017 MeV`, `β_2 = -0.05` at `Z=114` **shifts the peak to `N = 182`** (`gap 0.802 vs 0.450`, `δ_{2n}^{BCS} 1.189 vs 0.678 MeV`), `β_2 = +0.10` gives `δ_{2n}^{BCS}(184) ≤ 0.263 MeV`, and across the full scanned prolate range `β_2 ∈ [+0.10, +0.25]` the maximum is `0.329 MeV` (`Z = 120, β_2 = +0.20`).
5. **Explicit scope caveats:**
   - The core 16,384-row ensemble enforces spherical symmetry; the Revision-1 deformed Woods–Saxon + BCS scan tests fixed `β_2` sensitivity without self-consistent HFB rearrangement, triaxiality, `β_4`, or 5DCH dynamical shape fluctuations. Single-particle sums (`sumE`) are **not** total binding energies.

## Reproduction

Pure Python 3 standard library only (zero external packages required):

```sh
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

Verified byte-identical across two consecutive runs with **12/12 fail-closed tamper tests** rejected.
- `check_output.txt` SHA-256: `6f71fefac8b610156a30d0bf39555d3bfdddc40a00e45ffba304183f04292583`

## Repository Contents

- `proof.md` — full model equations, frozen-potential identity proof, audited tables, convergence checks, scope caveats, and verified references
- `verify.py` / `verify.sh` — self-contained pure-stdlib verifier + 12/12 fail-closed tamper tests
- `check_output.txt` — exact stdout of `bash verify.sh`
- `candidate.json` — machine-readable summary of verified results and diagnostics
- `log.md` — concise verification log
- `data/` — losslessly compressed (`gzip -9 -n`) source artifacts and `data/manifest.json`
