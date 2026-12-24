# Verification Log — PC-012455

- Compressed 6 source artifacts (`problem.json`, `solve.cpp`, `results_0.json`–`results_3.json`) into `data/` with deterministic `gzip -9 -n` (`mtime=0`) and recorded SHA-256 digests and byte lengths in `data/manifest.json`.
- Omitted internal batch-scheduler scripts, compiled binaries, and unreferenced logs from the repository.
- Audited all 16,384 rows (156 complete `(15 Z × 7 N = 105)` Woods–Saxon parameter groups + 4 trailing remainder rows) with 0 schema, range, or intra-group parameter-consistency errors.
- Verified the frozen-potential identity $\delta_{2n}^{\mathrm{sp}}(Z, N) = 2\,\Delta_n(Z, N)$ analytically and numerically (`|err| = 0.00e+00`), and quantified the smooth $A$-dependence offset across all 2,340 chains (`-0.1706 ± 0.0220 MeV`).
- Independently reproduced `solve.cpp` Sturm-sequence bisection in pure Python stdlib on 4 representative `(Z=114, N=184)` rows (`max|δe| = 2.67e-09`, `max|δgap| = 6.18e-10`, `max|δ⟨r²⟩| = 2.53e-07`, exact `(l, 2j)` match) and confirmed box convergence (`1.81e-05 MeV`) and second-order `O(h^2)` mesh convergence (`ratio = 1.6684` vs `5/3 = 1.6667`).
- Ran `bash verify.sh` across two consecutive runs with byte-identical output and 12/12 fail-closed tamper tests rejected.
- Verified all 5 literature citations via web search (no unverified/fabricated references).
