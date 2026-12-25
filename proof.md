# PC-012455: Spherical Neutron Shell Gap at $N = 184$ in Superheavy Isotope Chains — Audited Woods–Saxon Ensemble, Frozen-Potential Identity, and Scope Boundaries

Partial, machine-verified contribution to Physics Commons problem **`PC-012455`** (*Spherical neutron shell gap at $N = 184$ in superheavy isotope chains*).

> **Scope notice:** All numerical results below derive from a **spherically constrained, independent-particle radial Woods–Saxon ensemble** (`results_0.json.gz`–`results_3.json.gz`, 16,384 rows across 156 complete parameter draws). Single-particle eigenvalue sums are **not** total self-consistent binding energies, and this calculation does **not** include quadrupole/octupole deformation, pairing correlations, dynamical shape fluctuations, or self-consistent density-functional rearrangement. It therefore **does not** resolve whether experimental masses and spectra reflect a spherical $N = 184$ closure rather than deformation changes, and it explicitly flags the positive-energy (box-discretized continuum) states above $N = 184$ and at large $Z$.

---

## 1. Problem Setup and Model Definition

For a nucleus with proton number $Z$ and neutron number $N$ ($A = Z + N$), the empirical two-neutron separation energy and two-neutron shell-gap indicator are

$$
S_{2n}(Z, N) = B(Z, N) - B(Z, N - 2), \qquad
\delta_{2n}(Z, N) = S_{2n}(Z, N) - S_{2n}(Z, N + 2),
$$

where $B(Z, N)$ is the positive total nuclear binding energy.

The archived solver (`data/solve.cpp.gz`) solves the spherical radial Schrödinger equation for independent neutrons ($\tau = -1$) and protons ($\tau = +1$) on a uniform grid $r_i = i h$ ($i = 1, \dots, n_r$, $n_r = \mathrm{round}(R_{\mathrm{box}}/h)$) up to orbital angular momentum $\ell = 12$ and spin-orbit partner $j = \ell \pm 1/2$ ($2j = 2\ell + s$, $s \in \{-1, +1\}$, omitting $s = -1$ at $\ell = 0$):

$$
H_{\ell, s}^{(\tau)}(r) = -\frac{\hbar^2}{2m} \frac{d^2}{dr^2} + \frac{\hbar^2}{2m}\frac{\ell(\ell+1)}{r^2} + V_{\mathrm{WS}}^{(\tau)}(r) + V_{\mathrm{SO}}(r) + \delta_{\tau,+1}\, V_{\mathrm{C}}(r) + \varepsilon r^2,
$$

with $\hbar^2/(2m) = 20.735\text{ MeV}\cdot\text{fm}^2$, nuclear radius $R = r_0 A^{1/3}$, Woods–Saxon form factor $w(r) = [1 + \exp((r - R)/a)]^{-1}$, and

$$
V_{\mathrm{WS}}^{(\tau)}(r) = -D\!\left(1 + 0.63\,\tau\,\frac{N - Z}{N + Z}\right) w(r),
$$

$$
V_{\mathrm{SO}}(r) = -V_{so}\, (\mathbf{l}\cdot\mathbf{s})\, \frac{w(r)(1 - w(r))}{a r}, \qquad
\mathbf{l}\cdot\mathbf{s} = \begin{cases} \ell/2 & (s = +1), \\ -(\ell+1)/2 & (s = -1), \end{cases}
$$

$$
V_{\mathrm{C}}(r) = 1.43996\,(Z - 1) \begin{cases} \dfrac{3 - r^2/R^2}{2R} & (r < R), \\[6pt] \dfrac{1}{r} & (r \ge R). \end{cases}
$$

Notice that $w'(r) = -w(r)(1 - w(r))/a$, so $-V_{so}\,(\mathbf{l}\cdot\mathbf{s})\,w(1-w)/(ar) = +V_{so}\,(\mathbf{l}\cdot\mathbf{s})\,w'(r)/r$, which has the standard attractive sign for aligned $j = \ell + 1/2$ orbitals (since $w'(r) < 0$ at the surface).

Eigenvalues in $[-110, 18]\text{ MeV}$ are computed by tridiagonal Sturm-sequence counting and 40 bisection steps. Levels are filled in increasing energy order with degeneracy $2j + 1 = 2\ell + s + 1$, giving:
- Fermi level energy $e_F$ (last occupied single-particle state),
- single-particle shell gap $\Delta = e_{\mathrm{next}} - e_F$ when the last occupied orbital is completely filled (and $\Delta = 0$ if partially filled),
- quantum numbers $(\ell, 2j)$ of the last occupied level,
- occupied single-particle eigenvalue sum $E_{\mathrm{sp}} = \sum_{\text{occ}} e_\alpha$,
- Hellmann–Feynman mean-square radius proxy $\langle r^2 \rangle = [E_{\mathrm{sp}}(+\varepsilon) - E_{\mathrm{sp}}(-\varepsilon)]/(2\varepsilon N_q)$ with $q = 0$, $\varepsilon = 10^{-5}\text{ MeV}\cdot\text{fm}^{-2}$ ($N_q = N$ or $Z$).

---

## 2. Theorem 1 (Frozen-Potential Identity and $A$-Dependence Offset)

Define the independent-particle single-particle-sum separation proxy and two-neutron indicator:

$$
S_{2n}^{\mathrm{sp}}(Z, N) \equiv E_{\mathrm{sp},n}(Z, N - 2) - E_{\mathrm{sp},n}(Z, N), \qquad
\delta_{2n}^{\mathrm{sp}}(Z, N) \equiv S_{2n}^{\mathrm{sp}}(Z, N) - S_{2n}^{\mathrm{sp}}(Z, N + 2).
$$

**Proposition.** *Let $\{e_\alpha\}$ be a fixed (i.e., $N$-independent) single-particle spectrum with even degeneracies $2j_\alpha + 1 \ge 2$. If $N$ is a closed subshell with last occupied energy $e_F$ and lowest unoccupied energy $e_{\mathrm{next}} = e_F + \Delta_n$, then:*

$$
\delta_{2n}^{\mathrm{sp}}(Z, N) = 2\,\Delta_n(Z, N)
$$

*identically. For a partially filled level ($N$ strictly inside a subshell of degeneracy $\ge 4$, or odd $N$), this exact identity fails.*

**Proof.** Because every spherical $j$-shell has even degeneracy $2j + 1 \ge 2$, removing two neutrons from a closed subshell $N$ leaves two holes at energy $e_F$, so $S_{2n}^{\mathrm{sp}}(Z, N) = -2 e_F$. Adding two neutrons above a closed subshell $N$ places two particles at energy $e_{\mathrm{next}}$ (since $2j_{\mathrm{next}} + 1 \ge 2$), so $S_{2n}^{\mathrm{sp}}(Z, N + 2) = -2 e_{\mathrm{next}}$. Subtracting gives $\delta_{2n}^{\mathrm{sp}}(Z, N) = 2(e_{\mathrm{next}} - e_F) = 2\,\Delta_n(Z, N)$. $\square$

**Numerical verification (`verify.py`):**
- On the exact frozen Woods–Saxon spectrum of task 0, group 0, $(Z = 114, N = 184)$, $|\delta_{2n}^{\mathrm{sp}}(184) - 2\,\Delta_n(184)| = 0.00 \times 10^{0}\text{ MeV}$ ($\delta_{2n}^{\mathrm{sp}} = 2.851784\text{ MeV}$, $\Delta_n = 1.425892\text{ MeV}$).
- Across the full 2,340 $(t, g, Z)$ isotopic chains in the archive (where $R = r_0 A^{1/3}$ and the isospin depth both shift smoothly with $N$), the rearrangement of the Woods–Saxon potential induces a small, tightly clustered negative offset:

$$
\delta_{2n}^{\mathrm{sp}}(Z, 184) - 2\,\Delta_n(Z, 184) = -0.1706 \pm 0.0220\text{ MeV}.
$$

- At a non-closed neutron number ($N = 183$ in the frozen-potential tamper test), the identity fails and is rejected by `verify.py`.

---

## 3. Audited Ensemble Results (`16,384` Records, `156` Complete Parameter Groups)

The four archive files correspond to a $2 \times 2$ discretization grid with independent RNG seeds per task:
- `results_0.json.gz`: $h = 0.12\text{ fm}$, $R_{\mathrm{box}} = 20\text{ fm}$ ($n_r = 167$)
- `results_1.json.gz`: $h = 0.08\text{ fm}$, $R_{\mathrm{box}} = 20\text{ fm}$ ($n_r = 250$)
- `results_2.json.gz`: $h = 0.12\text{ fm}$, $R_{\mathrm{box}} = 24\text{ fm}$ ($n_r = 200$)
- `results_3.json.gz`: $h = 0.08\text{ fm}$, $R_{\mathrm{box}} = 24\text{ fm}$ ($n_r = 300$)

Each file contains `4,096` rows = `39` complete `(15 Z × 7 N = 105)` groups (`Z = 100, 102, ..., 128`, `N = 178, 180, ..., 190`) plus `1` trailing remainder row (`Z = 100, N = 178`). All statistics below use the **156 complete groups** (`16,380` rows; `2,340` samples per $N$, `1,092` samples per $Z$, `156` samples per $(Z, N)$). Parameter draws are uniform on $r_0 \in [1.20, 1.30]\text{ fm}$, $a \in [0.57, 0.74]\text{ fm}$, $D \in [48, 54]\text{ MeV}$, and $V_{so} \in [16, 28]\text{ MeV}\cdot\text{fm}^2$, with `0` intra-group mismatches across all `156` complete groups.

### 3.1 Neutron Single-Particle Gap Across $N = 178$–$190$

| $N$ | $\langle \Delta_n \rangle$ (MeV) | SD (MeV) | Median (MeV) | $\Delta_n > 0$ | Unbound ($e_{F,n} > 0$) |
|---:|---:|---:|---:|---:|---:|
| 178 | 0.8153 | 0.2076 | 0.8392 | 2315 / 2340 (98.93%) | 0 / 2340 |
| 180 | 0.0514 | 0.0817 | 0.0000 | 1027 / 2340 (43.89%) | 0 / 2340 |
| 182 | 0.0648 | 0.0813 | 0.0236 | 1320 / 2340 (56.41%) | 0 / 2340 |
| **184** | **2.0811** | **0.6672** | **2.1287** | **2340 / 2340 (100.00%)** | **0 / 2340** |
| 186 | 0.0000 | 0.0000 | 0.0000 | 0 / 2340 (0.00%) | 217 / 2340 |
| 188 | 0.0018 | 0.0104 | 0.0000 | 80 / 2340 (3.42%) | 208 / 2340 |
| 190 | 0.0070 | 0.0487 | 0.0000 | 68 / 2340 (2.91%) | 202 / 2340 |

- **`N = 184` dominates:** $\Delta_n(Z, N)$ achieves its strict maximum over $N \in \{178, \dots, 190\}$ at **$N = 184$ in `2,239 / 2,340` (`95.68%`)** of chains, and at $N = 178$ in the remaining `101 / 2,340` (`4.32%`). No chain peaks at $N = 180, 182, 186, 188,$ or $190$.
- **All `N = 184` states are bound:** $e_{F,n} < 0$ in `2,340 / 2,340` cases, whereas $N \ge 186$ encounters positive-energy box-continuum neutron states in `202–217 / 2,340` cases (`8.6%–9.3%`).
- **Single-particle-sum indicator:** $\langle \delta_{2n}^{\mathrm{sp}}(184) \rangle = 3.9915 \pm 1.3259\text{ MeV}$ (median `4.0760 MeV`), versus `0.0022 ± 0.1720 MeV` at $N = 182$ and `-0.2148 ± 0.0337 MeV` at $N = 186$.

### 3.2 Monotonic Weakening with $Z$ and Candidate Proton Closures ($Z = 114, 120, 126$)

Across all `15` even values $Z = 100, 102, \dots, 128$, the ensemble-mean neutron gap $\langle \Delta_n(Z, 184) \rangle$ **decreases strictly monotonically** at every step $Z \to Z + 2$:

| $Z$ | $\langle \Delta_n(Z, 184) \rangle$ (MeV) | $\langle \delta_{2n}^{\mathrm{sp}}(Z, 184) \rangle$ (MeV) | $\arg\max_N \Delta_n = 184$ | $\langle \Delta_p(Z) \rangle$ (MeV) | $\max \Delta_p(Z)$ (MeV) | Unbound ($e_{F,p} > 0$) |
|---:|---:|---:|---:|---:|---:|---:|
| 100 | 2.4985 ± 0.4944 | 4.8110 ± 0.9901 | 156 / 156 (100.00%) | 0.5808 ± 0.2996 | 1.1858 | 0 / 1092 |
| **114** | **2.0945 ± 0.6196** | **4.0157 ± 1.2366** | **150 / 156 (96.15%)** | **0.8699 ± 0.3708** | **1.6742** | 92 / 1092 |
| **120** | **1.8756 ± 0.6429** | **3.5891 ± 1.2806** | **146 / 156 (93.59%)** | **1.3509 ± 0.1662** | **1.6869** | 409 / 1092 |
| **126** | **1.6616 ± 0.6463** | **3.1737 ± 1.2860** | **137 / 156 (87.82%)** | **0.1082 ± 0.2343** | **1.4927** | 864 / 1092 |
| 128 | 1.5932 ± 0.6457 | 3.0414 ± 1.2847 | 135 / 156 (86.54%) | 0.0000 ± 0.0000 | 0.0000 | 907 / 1092 |

The competing $N = 178$ maximum increases monotonically with $Z$ (from `0 / 156` at $Z = 100$–$106$ to `19 / 156` at $Z = 126$ and `21 / 156` at $Z = 128$). Simultaneously, the small $N = 182$ gap grows monotonically from `0.012 MeV` ($Z = 100$) to `0.130 MeV` ($Z = 128$).

For protons in this spherical Woods–Saxon parameterization, **$Z = 120$** exhibits the largest and narrowest spherical proton gap (`1.3509 ± 0.1662 MeV`), followed by **$Z = 114$** (`0.8699 ± 0.3708 MeV`) and **$Z = 100$** (`0.5808 ± 0.2996 MeV`), while **$Z = 126$** is weak on average (`0.1082 ± 0.2343 MeV`, `max = 1.4927 MeV`). However, proton Fermi energies become increasingly positive above $Z = 114$ (up to `864 / 1,092` at $Z = 126$ and `907 / 1,092` at $Z = 128$), reflecting the Coulomb barrier above threshold in a finite spherical box.

### 3.3 Orbital Identity and Parameter Sensitivity of $\Delta_n(Z, 184)$

- **Last occupied neutron orbital at $N = 184$:**
  - $s_{1/2}$ ($\ell = 0, 2j = 1$): `1,325 / 2,340` (`56.62%`), mean gap `1.6633 MeV` (higher mean $Z = 116.9$, lower mean $V_{so} = 20.67\text{ MeV}\cdot\text{fm}^2$)
  - $d_{3/2}$ ($\ell = 2, 2j = 3$): `1,009 / 2,340` (`43.12%`), mean gap `2.6264 MeV` (lower mean $Z = 110.3$, higher mean $V_{so} = 24.23\text{ MeV}\cdot\text{fm}^2$)
  - $j_{15/2}$ ($\ell = 7, 2j = 15$): `6 / 2,340` (`0.26%`), mean gap `2.6245 MeV`
- **First occupied neutron orbital at $N = 186$:**
  - $j_{13/2}$ ($\ell = 7, 2j = 13$): `2,004 / 2,340` (`85.64%`)
  - $h_{11/2}$ ($\ell = 5, 2j = 11$): `254 / 2,340` (`10.85%`)
  - $p_{3/2}$ ($\ell = 1, 2j = 3$): `82 / 2,340` (`3.50%`)
- **Pearson correlations with $\Delta_n(Z, 184)$ across all `2,340` records:**
  - $r_0$: `-0.5288`, diffuseness $a$: `+0.5029`, $Z$: `-0.4386`, $V_{so}$: `+0.2925`, depth $D$: `-0.1233`.

Thus, at fixed Woods–Saxon parameters, the weakening of the spherical $N = 184$ gap with $Z$ is **not** driven by the $s_{1/2}$–$d_{3/2}$ crossing below the gap: across the 156 parameter draws, the **33 draws** that keep $s_{1/2}$ as the last occupied orbital from $Z = 100$ through $Z = 128$ (zero crossing) still lose **1.110 MeV** on average (range `0.946–1.322 MeV`), compared with **1.037 MeV** across the **94 draws** that transition monotonically from $d_{3/2}$ to $s_{1/2}$. With $j_{13/2}$ above the gap (selecting fixed-orbital steps with $\Delta\Delta_n < -0.05\text{ MeV}$), the mean change per step of $\Delta Z = +2$ is nearly identical for $d_{3/2}$ (**$-0.0838\text{ MeV}$**, `n = 573`) and $s_{1/2}$ (**$-0.0811\text{ MeV}$**, `n = 1,196`); thus the $Z$-weakening reflects the smooth shifting of the gap-bounding level spacing with proton number/symmetry depth (and $s_{1/2}$ vs $d_{3/2}$ labels primarily co-vary across draws).

---

## 4. Independent Solver Reproduction and Numerical Convergence

`verify.py` re-implements the tridiagonal Sturm-sequence bisection independently in pure Python standard library and checks four representative $(Z = 114, N = 184)$ rows (group 0, one per task):
- Maximum eigenvalue/Fermi-energy discrepancy (neutrons and protons): `max|δe_F| = 2.67e-09 MeV`
- Maximum gap discrepancy: `max|δΔ| = 6.18e-10 MeV`
- Maximum Hellmann–Feynman $\langle r^2 \rangle_n$ discrepancy: `max|δ⟨r²⟩_n| = 2.53e-07 fm²`
- Exact $(\ell, 2j)$ match for both neutrons and protons across all 4 tasks.

Holding the task-0, group-0 parameters fixed at $(Z = 114, N = 184)$, controlled refinement over $(h, R_{\mathrm{box}})$ yields:

| $h$ (fm) | $R_{\mathrm{box}}$ (fm) | $n_r$ | $e_{F,n}$ (MeV) | $\Delta_n$ (MeV) | $e_{F,p}$ (MeV) | $\Delta_p$ (MeV) |
|---:|---:|---:|---:|---:|---:|---:|
| 0.12 | 20 | 167 | -7.067493 | 1.425892 | -6.205199 | 1.206453 |
| 0.08 | 20 | 250 | -7.040863 | 1.401378 | -6.197951 | 1.206751 |
| 0.12 | 24 | 200 | -7.067509 | 1.425908 | -6.205199 | 1.206453 |
| 0.08 | 24 | 300 | -7.040882 | 1.401396 | -6.197951 | 1.206751 |
| 0.04 | 24 | 600 | -7.024921 | 1.386703 | -6.193604 | 1.206930 |

- **Box-size convergence:** `20 -> 24 fm` shifts $\Delta_n(184)$ by only `1.81e-05 MeV` (negligible for bound $N = 184$ states).
- **Second-order mesh convergence:** $[\Delta_n(0.12) - \Delta_n(0.08)] / [\Delta_n(0.08) - \Delta_n(0.04)] = 1.6684$, matching the theoretical $O(h^2)$ ratio $(0.12^2 - 0.08^2)/(0.08^2 - 0.04^2) = 5/3 = 1.6667$.

---

## 5. Comparison with Bender et al. (1999), Official AME2020 Masses, and Deformed Woods–Saxon + BCS Check

### 5.1 Quantitative Relation to Bender et al. (1999) (`Phys. Rev. C 60, 034304`, `nucl-th/9906030`)

Direct verification of Bender et al. (1999) (`shshells_pp.tex`, Tables I–III and Sec. on $^{298}_{184}114$ and $^{310}_{184}126$) confirms:
- All 11 self-consistent mean-field forces studied (`SkP`, `SkM*`, `SLy6`, `SLy7`, `SkI1`, `SkI3`, `SkI4`, `NL3`, `NL-Z`, `NL-Z2`, `NL-VT1`) display a gap in the spherical single-neutron spectrum at $N = 184$; **however**, the relativistic mean-field (RMF) gaps are smaller than the Skyrme gaps and decrease with increasing effective mass $m^*/m$, such that in **NL3** ($m^*/m = 0.595$ at $k=0$, $0.659$ at $k_F$, the largest $m^*/m$ among the four RMF forces) *"the major shell closure at $N = 184$ has vanished."*
- Proton closures split across forces: `SkI4` predicts doubly magic $^{298}_{184}114$ (while overestimating $^{208}\mathrm{Pb}$ proton spin-orbit splitting by $80\%$), `SkM*` and `SkP` predict $^{310}_{184}126$, and `SkI3` and most RMF forces predict $^{292}_{172}120$.
- **What our 156-draw spherical Woods–Saxon ensemble adds beyond Bender et al. (1999):** (i) systematic mapping over continuous geometric/spin-orbit parameter uncertainty $(r_0, a, D, V_{so})$ (`2,340` chains/closure), quantifying the monotonic weakening of $\langle\Delta_n(Z,184)\rangle$ at every even step $Z = 100 \to 128$ and proving at fixed parameters that it persists equally without the $s_{1/2}$–$d_{3/2}$ crossing (`-1.110 MeV` in 33 non-crossing $s_{1/2}$-only draws vs `-1.037 MeV` in 94 crossing draws); (ii) the exact frozen-potential identity $\delta_{2n}^{\mathrm{sp}} = 2\Delta_n$ and its $A$-dependence rearrangement offset ($-0.1706 \pm 0.0220\text{ MeV}$); (iii) explicit accounting of positive-energy box-continuum contamination ($0/2340$ at $N = 184$ vs $202\text{--}217/2340$ at $N \ge 186$ and up to $907/1092$ protons at $Z = 128$); and (iv) exact $O(h^2)$ mesh and box-size convergence verification. It does **not** include self-consistent density-functional rearrangement or effective-mass variation.

### 5.2 Comparison with Official AME2020 Experimental Masses (`data/ame2020_even_z98_118.json.gz`)

From the official IAEA/AMDC AME2020 mass table (`mass_1.mas20.txt`, Wang et al. 2021, *Chin. Phys. C* **45**, 030003), we extract all `77` even-even nuclides in $Z \in [98, 118]$ (`24` purely measured, `53` extrapolated `#` values). Separating purely measured masses from `#` extrapolations shows:
- The highest purely measured even-even $S_{2n}$ lies at $N = 158$ ($^{266}\mathrm{Hs}$, $Z = 108$, $S_{2n} = 14.566 \pm 0.040\text{ MeV}$), and the highest purely measured $\delta_{2n}$ lies at $N = 154$ ($^{252}\mathrm{Cf}$, $^{254}\mathrm{Fm}$), **26–30 neutrons below $N = 184$**. (For $Z = 110$, only $^{270}\mathrm{Ds}$ at $N = 160$ is measured without $N = 158$ or $162$; for $Z \ge 112$, all even-even entries in AME2020 are `#`-extrapolated.)
- Measured $\delta_{2n}$ peaks cleanly at the **deformed** neutron shell closure $N = 152$:

| Chain | $N = 150$ $\delta_{2n}$ (MeV) | **$N = 152$ $\delta_{2n}$ (MeV)** | $N = 154$ $\delta_{2n}$ (MeV) |
|:---|---:|---:|---:|
| $\mathrm{Cf}$ ($Z = 98$) | $0.785 \pm 0.010$ | **$0.932 \pm 0.006$** | $0.443 \pm 0.012$ |
| $\mathrm{Fm}$ ($Z = 100$) | $0.570 \pm 0.019$ | **$1.341 \pm 0.013$** | $0.496 \pm 0.007$ |
| $\mathrm{No}$ ($Z = 102$) | — | **$1.248 \pm 0.023$** | — |

The empirical deformed $N = 152$ indicator ($0.93\text{--}1.34\text{ MeV}$) is substantially smaller than the bare spherical independent-particle proxy $\langle\delta_{2n}^{\mathrm{sp}}(Z, 184)\rangle$ ($4.81\text{ MeV}$ at $Z=100$, $4.02\text{ MeV}$ at $Z=114$, $3.59\text{ MeV}$ at $Z=120$, $3.17\text{ MeV}$ at $Z=126$), underscoring why pairing and quadrupole deformation must be evaluated explicitly.

### 5.3 Axially Deformed Woods–Saxon + BCS Pairing Sensitivity Check (`data/deformed_ws_scan.json.gz`)

Using a verified axially deformed Woods–Saxon solver (`data/deformed_ws_check.py.gz`) in the spherical harmonic-oscillator basis ($N_{\mathrm{sh}} = 14$, volume-conserving surface $R(\theta) = c(\beta_2) R_0 [1 + \beta_2 Y_{20}(\theta)]$, exact Hermitian deformed spin-orbit operator $V_{so}\,\mathbf{s}\cdot(\nabla w \times \mathbf{p})$) plus schematic constant-$G$ BCS pairing ($G_n = 19/A\text{ MeV}$ in an active window $[e_F - 6, e_F + 6]\text{ MeV}$), evaluated at the ensemble-mean parameters $(r_0, a, D, V_{so}) = (1.25\text{ fm}, 0.655\text{ fm}, 51.0\text{ MeV}, 22.0\text{ MeV}\cdot\text{fm}^2)$:
- **Verification benchmarks:** At $\beta_2 = 0$ on task-0, group-0 $(Z=114, N=184)$, the HO basis agrees with Sturm-bisection to $\delta e_{F,n} = 0.0881\text{ MeV}$, $\delta\Delta_n = 0.0511\text{ MeV}$, $\delta e_{F,p} = 0.0714\text{ MeV}$, $\delta\Delta_p = 0.0072\text{ MeV}$ (matrix asymmetry $5.33 \times 10^{-15}$). A rigid $z$-shift invariance test ($Z=20, N=20$, $\Delta z = 0.8\text{ fm}$, $N_{\mathrm{sh}}=12$) verifies the $\partial_\theta w$ spin-orbit term to $\max|\Delta E| = 0.001588\text{ MeV}$ (off-diagonal Hermiticity residual $1.18 \times 10^{-6}$). Algebraic consistency of $\delta_{2n}^{\mathrm{sp}}$ and $\delta_{2n}^{\mathrm{BCS}}$ holds to $0.00 \times 10^{0}\text{ MeV}$.
- **Deformed $N = 152$ test at $\mathrm{Fm}$ ($Z = 100$):** At $\beta_2 = 0$, the untuned central Woods–Saxon gives a spurious spherical gap at $N = 148$ ($1.988\text{ MeV}$) and **zero** gap at $N = 152$ ($\delta_{2n}^{\mathrm{BCS}} = 0.097\text{ MeV}$), failing against AME2020. Turning on prolate deformation $\beta_2 = 0.25$ opens $N = 152$ to $\Delta_n = 0.361\text{ MeV}$ and raises $\delta_{2n}^{\mathrm{BCS}}(152)$ by $4\times$ to $0.385\text{ MeV}$ (still below AME2020's $1.341\text{ MeV}$, reflecting omitted $\beta_4$ hexadecapole deformation, self-consistency, and dedicated parameter fitting).
- **Collapse and shift of $N = 184$ under quadrupole deformation:**

| $Z$ | $\beta_2 = -0.05$ ($\Delta_n / \delta_{2n}^{\mathrm{BCS}}$) | $\beta_2 = 0.00$ ($\Delta_n / \delta_{2n}^{\mathrm{BCS}}$) | $\beta_2 = +0.05$ ($\Delta_n / \delta_{2n}^{\mathrm{BCS}}$) | $\beta_2 = +0.10$ ($\Delta_n / \delta_{2n}^{\mathrm{BCS}}$) |
|---:|---:|---:|---:|---:|
| 114 | 0.450 / 0.678 | **2.116 / 2.689** | 1.101 / 1.366 | 0.008 / 0.219 |
| 120 | 0.200 / 0.386 | **1.858 / 2.355** | 0.846 / 0.952 | 0.239 / 0.246 |
| 126 | 0.026 / 0.315 | **1.625 / 2.017** | 0.615 / 0.578 | 0.320 / 0.263 |

All entries are in MeV. Even at $\beta_2 = 0$, schematic BCS pairing reduces $\delta_{2n}(114, 184)$ from $4.055\text{ MeV}$ ($\delta_{2n}^{\mathrm{sp}}$) to $2.689\text{ MeV}$ (pairing gap collapses to $\Delta_{\mathrm{BCS}} = 0$ at $N = 184$, $\beta_2 = 0, +0.05$). Most striking, a small oblate deformation $\beta_2 = -0.05$ at $Z = 114$ already **shifts the shell-gap peak from $N = 184$ to $N = 182$** ($\Delta_n(182) = 0.802 > \Delta_n(184) = 0.450\text{ MeV}$; $\delta_{2n}^{\mathrm{BCS}}(182) = 1.189 > \delta_{2n}^{\mathrm{BCS}}(184) = 0.678\text{ MeV}$). At $\beta_2 = +0.10$, $\delta_{2n}^{\mathrm{BCS}}(184) \le 0.263\text{ MeV}$; across the full scanned prolate range $\beta_2 \in [+0.10, +0.25]$, the maximum is **$0.329\text{ MeV}$** (`Z = 120, \beta_2 = +0.20`, followed by `0.308 MeV` at `Z = 126, \beta_2 = +0.20`).

---

## 6. Open Limitations (What Remains Unproved)

1. **No self-consistent potential-energy surface or triaxial 5DCH dynamics:** While Sec. 5.3 quantifies the sensitivity of $\Delta_n$ and $\delta_{2n}^{\mathrm{BCS}}$ to fixed $\beta_2$, it does not minimize a macroscopic–microscopic or self-consistent HFB total energy over $(\beta_2, \gamma, \beta_4)$ or solve the five-dimensional collective Hamiltonian (5DCH); recent 5DCH calculations show that dynamical shape fluctuations shift binding-energy signatures from $N = 184$ toward $N = 182$ [Yang et al. 2026].
2. **Schematic pairing and non-self-consistency:** Independent-particle Woods–Saxon potentials omit self-consistent rearrangement, effective-mass effects ($m^*/m$), density-dependent spin-orbit/tensor couplings, and realistic state-dependent pairing.
3. **Experimental gap:** Direct AME2020 mass measurements terminate at $N = 158$ for $S_{2n}$ ($^{266}\mathrm{Hs}$) and $N = 154$ for $\delta_{2n}$ ($^{252}\mathrm{Cf}, ^{254}\mathrm{Fm}$), leaving a 26–30 neutron experimental gap to $N = 184$ [Minaya Ramirez et al. 2012; Wang et al. 2021; Ackermann 2025].
4. **Continuum states:** Positive-energy neutron levels at $N \ge 186$ (`8.6%–9.3%`) and proton levels at large $Z$ (up to `83.1%` at $Z = 128$) are box-discretized rather than true resonant/scattering states.

---

## 7. Verified References

1. M. Bender, K. Rutz, P.-G. Reinhard, J. A. Maruhn, and W. Greiner, *Shell structure of superheavy nuclei in self-consistent mean-field models*, Phys. Rev. C **60**, 034304 (1999), doi:[10.1103/PhysRevC.60.034304](https://doi.org/10.1103/PhysRevC.60.034304) (arXiv:nucl-th/9906030).
2. M. Wang, W. J. Huang, F. G. Kondev, G. Audi, and S. Naimi, *The AME 2020 atomic mass evaluation (II). Tables, graphs and references*, Chin. Phys. C **45**, 030003 (2021); IAEA AMDC data table `mass_1.mas20.txt`.
3. E. Minaya Ramirez et al., *Direct Mapping of Nuclear Shell Effects in the Heaviest Elements*, Science **337**, 1207–1210 (2012), doi:[10.1126/science.1225636](https://doi.org/10.1126/science.1225636).
4. E. M. Holmbeck, T. M. Sprouse, and M. R. Mumpower, *Nucleosynthesis and observation of the heaviest elements*, Eur. Phys. J. A **59** (2023), doi:[10.1140/epja/s10050-023-00927-7](https://doi.org/10.1140/epja/s10050-023-00927-7).
5. D. Ackermann, *Decay spectroscopy of heavy and superheavy nuclei*, arXiv:[2501.04053](https://arxiv.org/abs/2501.04053) (2025).
6. X. Q. Yang, R. Y. Hu, R. N. Mao, J. Xiang, and Z. P. Li, *Systematic study of superheavy nuclei within a microscopic collective Hamiltonian: Impact of quantum shape fluctuations*, arXiv:[2603.10361](https://arxiv.org/abs/2603.10361) (2026).
