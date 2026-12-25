# Verification Log — PC-012455

- Compressed 6 source artifacts (`problem.json`, `solve.cpp`, `results_0.json`–`results_3.json`) into `data/` with deterministic `gzip -9 -n` (`mtime=0`) and recorded SHA-256 digests and byte lengths in `data/manifest.json`.
- Omitted internal batch-scheduler scripts, compiled binaries, and unreferenced logs from the repository.
- Audited all 16,384 rows (156 complete `(15 Z × 7 N = 105)` Woods–Saxon parameter groups + 4 trailing remainder rows) with 0 schema, range, or intra-group parameter-consistency errors.
- Verified the frozen-potential identity $\delta_{2n}^{\mathrm{sp}}(Z, N) = 2\,\Delta_n(Z, N)$ analytically and numerically (`|err| = 0.00e+00`), and quantified the smooth $A$-dependence offset across all 2,340 chains (`-0.1706 ± 0.0220 MeV`).
- Independently reproduced `solve.cpp` Sturm-sequence bisection in pure Python stdlib on 4 representative `(Z=114, N=184)` rows (`max|δe| = 2.67e-09`, `max|δgap| = 6.18e-10`, `max|δ⟨r²⟩| = 2.53e-07`, exact `(l, 2j)` match) and confirmed box convergence (`1.81e-05 MeV`) and second-order `O(h^2)` mesh convergence (`ratio = 1.6684` vs `5/3 = 1.6667`).
- Ran `bash verify.sh` across two consecutive runs with byte-identical output and 12/12 fail-closed tamper tests rejected.
- Verified all 5 literature citations via web search (no unverified/fabricated references).
- **Revision 1 (2026-12-24, addressing `#6148` review `issuecomment-8027967787`):**
  - Verified Bender et al. (1999, *Phys. Rev. C* **60**, 034304, `nucl-th/9906030`) directly from primary source (noting the NL3 vanishing-major-closure nuance) and stated precisely what the 156-draw continuous ensemble, frozen-potential identity, continuum census, and convergence checks add.
  - Added official IAEA/AMDC AME2020 even-even `Z = 98..118` subset (`data/ame2020_even_z98_118.json.gz`, 77 entries: 24 measured, 53 `#`-estimated) comparing deformed `N = 152` `δ_{2n}` peaks (`Cf 0.932`, `Fm 1.341`, `No 1.248 MeV`) and the 26–30 neutron gap below `N = 184`.
  - Added axially deformed Woods–Saxon + exact Hermitian deformed spin-orbit + constant-$G$ BCS (`G_n = 19/A`, `±6 MeV` window) scan (`data/deformed_ws_check.py.gz`, `data/deformed_ws_scan.json.gz`), verified against Sturm-bisection at `β_2 = 0` and rigid $z$-shift SO invariance (`max|ΔE| = 0.001588 MeV`).
  - Updated `data/manifest.json` (`9/9` artifacts) and `verify.py` (still pure Python stdlib), verified byte-identical across two runs (`check_output.txt` SHA-256 `6f71fefac8b610156a30d0bf39555d3bfdddc40a00e45ffba304183f04292583`).
- Revision 3: Withdrew s1/2-d3/2 crossing causal claim (33 non-crossing s1/2-only draws drop 1.110 MeV vs 94 crossing draws 1.037 MeV; fixed-orbital ΔZ=+2 steps -0.0838 vs -0.0811 MeV) and corrected prolate β_2 ∈ [+0.10, +0.25] BCS max from 0.263 to 0.329 MeV (Z=120, β_2=+0.20).
