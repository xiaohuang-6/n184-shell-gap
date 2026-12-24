#!/usr/bin/env python3
"""Pure-stdlib verifier for PC-012455 (spherical N = 184 Woods-Saxon ensemble)."""

import gzip
import hashlib
import json
import math
import os
import statistics
import sys
from collections import Counter

REPO_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(REPO_DIR, "data")
EXPECTED_PC = 12455
EXPECTED_ROWS_PER_FILE = 4096
EXPECTED_COLS = 19
GROUP_SIZE = 105
FULL_GROUPS_PER_FILE = 39
ZS = list(range(100, 130, 2))
NS = [178, 180, 182, 184, 186, 188, 190]


def verify_manifest(manifest):
    if manifest.get("schema") != "pc-data-manifest-v1":
        raise ValueError("manifest schema mismatch")
    if manifest.get("problem_id") != "PC-012455":
        raise ValueError("manifest problem_id mismatch")
    artifacts = manifest.get("artifacts", {})
    expected_names = [
        "problem.json.gz",
        "solve.cpp.gz",
        "results_0.json.gz",
        "results_1.json.gz",
        "results_2.json.gz",
        "results_3.json.gz",
        "ame2020_even_z98_118.json.gz",
        "deformed_ws_check.py.gz",
        "deformed_ws_scan.json.gz",
    ]
    if sorted(artifacts.keys()) != sorted(expected_names):
        raise ValueError("manifest artifact set mismatch")
    for name, meta in artifacts.items():
        path = os.path.join(DATA_DIR, name)
        with open(path, "rb") as f:
            blob = f.read()
        sha = hashlib.sha256(blob).hexdigest()
        if sha != meta["sha256"]:
            raise ValueError(f"SHA-256 mismatch for {name}: {sha} != {meta['sha256']}")
        if len(blob) != meta["bytes"]:
            raise ValueError(f"byte length mismatch for {name}: {len(blob)} != {meta['bytes']}")
    return len(artifacts)


def load_tasks():
    tasks = {}
    for t in range(4):
        path = os.path.join(DATA_DIR, f"results_{t}.json.gz")
        with gzip.open(path, "rt", encoding="utf-8") as f:
            d = json.load(f)
        if d.get("pc") != EXPECTED_PC or d.get("task") != t:
            raise ValueError(f"header mismatch in results_{t}.json.gz")
        tasks[t] = d["rows"]
    return tasks


def validate_rows(tasks):
    total_rows = 0
    param_mismatches = 0
    for t, rows in tasks.items():
        if len(rows) != EXPECTED_ROWS_PER_FILE:
            raise ValueError(f"task {t}: expected {EXPECTED_ROWS_PER_FILE} rows, got {len(rows)}")
        for idx, r in enumerate(rows):
            if len(r) != EXPECTED_COLS:
                raise ValueError(f"task {t} row {idx}: expected {EXPECTED_COLS} cols, got {len(r)}")
            Z, N, r0, a, D, so, q = r[:7]
            if Z not in ZS or N not in NS:
                raise ValueError(f"task {t} row {idx}: unexpected (Z={Z}, N={N})")
            if q != 0:
                raise ValueError(f"task {t} row {idx}: expected q=0, got {q}")
            if not (1.2 <= r0 <= 1.3 and 0.57 <= a <= 0.74 and 48.0 <= D <= 54.0 and 16.0 <= so <= 28.0):
                raise ValueError(f"task {t} row {idx}: WS parameter out of range")
            e_n, gap_n, l_n, j_n, sum_n, rms2_n = r[7:13]
            e_p, gap_p, l_p, j_p, sum_p, rms2_p = r[13:19]
            if gap_n < 0 or gap_p < 0:
                raise ValueError(f"task {t} row {idx}: negative gap")
            if rms2_n <= 0 or rms2_p <= 0:
                raise ValueError(f"task {t} row {idx}: non-positive rms^2")
            if not (sum_n < 0 and sum_p < 0):
                raise ValueError(f"task {t} row {idx}: expected negative sumE")
            if not (0 <= l_n <= 12 and 0 <= l_p <= 12 and j_n in (2 * l_n - 1, 2 * l_n + 1) and j_p in (2 * l_p - 1, 2 * l_p + 1)):
                raise ValueError(f"task {t} row {idx}: invalid (l, 2j)")
            total_rows += 1
        for g in range(FULL_GROUPS_PER_FILE):
            sub = rows[g * GROUP_SIZE : (g + 1) * GROUP_SIZE]
            p0 = tuple(sub[0][2:7])
            zn = set()
            for r in sub:
                if tuple(r[2:7]) != p0:
                    param_mismatches += 1
                zn.add((r[0], r[1]))
            if param_mismatches:
                raise ValueError(f"task {t} group {g}: parameter mismatch")
            if len(zn) != GROUP_SIZE:
                raise ValueError(f"task {t} group {g}: incomplete (Z, N) grid")
    return total_rows


def solve_spectrum(Z, N, ptype, r0, a, D, so, h, nr, eps=0.0, q=0.0):
    R = r0 * ((Z + N) ** (1.0 / 3.0))
    kin = 20.735 / (h * h)
    kin2 = kin * kin
    count = Z if ptype else N
    asym = (1.0 if ptype else -1.0) * 0.63 * (N - Z) / (N + Z)
    levels = []
    for l in range(13):
        for s in (-1, 1):
            if l == 0 and s < 0:
                continue
            LS = 0.5 * l if s > 0 else -0.5 * (l + 1)
            diag = []
            for i in range(nr):
                r = h * (i + 1)
                w = 1.0 / (1.0 + math.exp((r - R) / a))
                v = -D * (1.0 + asym) * w - so * LS * w * (1.0 - w) / (a * r)
                if ptype:
                    v += 1.43996 * (Z - 1) * ((3.0 - (r * r) / (R * R)) / (2.0 * R) if r < R else 1.0 / r)
                diag.append(
                    2.0 * kin + v + 20.735 * l * (l + 1) / (r * r)
                    + eps * (math.sin(q * r) / (q * r) if q > 0 else r * r)
                )

            def sturm(E):
                d = 1.0
                ct = 0
                for i in range(nr):
                    d = diag[i] - E - (kin2 / d if i else 0.0)
                    if abs(d) < 1e-15:
                        d = -1e-15
                    if d < 0:
                        ct += 1
                return ct

            top = sturm(18.0)
            for k in range(top):
                lo, hi = -110.0, 18.0
                for _ in range(40):
                    m = 0.5 * (lo + hi)
                    if sturm(m) > k:
                        hi = m
                    else:
                        lo = m
                levels.append((hi, 2 * l + s + 1, l, 2 * l + s))
    levels.sort(key=lambda x: x[0])
    s_e = 0.0
    for i, (e, mult, l, twoj) in enumerate(levels):
        take = min(count, mult)
        s_e += take * e
        count -= mult
        if count <= 0:
            gap = (levels[i + 1][0] - e) if (count == 0 and i + 1 < len(levels)) else 0.0
            return e, gap, l, twoj, s_e, levels
    raise RuntimeError("missing levels")


def check_frozen_potential_identity(levels, n_closed):
    """For fixed single-particle levels, delta_{2n}^sp(N) == 2 * gap_n(N) identically."""
    def sum_e(n):
        rem = n
        tot = 0.0
        for e, mult, _, _ in levels:
            take = min(rem, mult)
            tot += take * e
            rem -= mult
            if rem <= 0:
                return tot
        raise ValueError("insufficient levels")

    def gap_at(n):
        rem = n
        for i, (e, mult, _, _) in enumerate(levels):
            rem -= mult
            if rem == 0:
                return levels[i + 1][0] - e
            if rem < 0:
                return 0.0
        raise ValueError("insufficient levels")

    s2n_lo = sum_e(n_closed - 2) - sum_e(n_closed)
    s2n_hi = sum_e(n_closed) - sum_e(n_closed + 2)
    d2n = s2n_lo - s2n_hi
    gap = gap_at(n_closed)
    err = abs(d2n - 2.0 * gap)
    if err > 1e-9:
        raise ValueError(f"frozen-potential identity violated: |d2n - 2*gap| = {err}")
    return d2n, gap, err


def pearson(xs, ys):
    mx = statistics.mean(xs)
    my = statistics.mean(ys)
    sx = statistics.stdev(xs)
    sy = statistics.stdev(ys)
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / ((len(xs) - 1) * sx * sy)


def analyze(tasks):
    # Complete-group rows only (156 groups x 105 = 16380 rows)
    complete = []
    for t in range(4):
        complete.extend(tasks[t][: FULL_GROUPS_PER_FILE * GROUP_SIZE])

    gap_by_N = {}
    for N in NS:
        vals = [r[8] for r in complete if r[1] == N]
        gap_by_N[N] = (
            statistics.mean(vals),
            statistics.stdev(vals),
            statistics.median(vals),
            sum(1 for v in vals if v > 0),
            len(vals),
        )

    # Check strictly bound at N=184
    unbound_by_N = {
        N: sum(1 for r in complete if r[1] == N and r[7] > 0) for N in NS
    }
    if unbound_by_N[184] != 0:
        raise ValueError(f"expected 0 unbound N=184 records, got {unbound_by_N[184]}")

    # Argmax N across all 2340 chains
    argmax_counts = Counter()
    argmax_by_Z = {Z: Counter() for Z in ZS}
    d2n_184_by_Z = {Z: [] for Z in ZS}
    gap_184_by_Z = {Z: [] for Z in ZS}
    diff_d2n_2gap = []
    for t in range(4):
        rows = tasks[t]
        for g in range(FULL_GROUPS_PER_FILE):
            sub = rows[g * GROUP_SIZE : (g + 1) * GROUP_SIZE]
            byZN = {(r[0], r[1]): r for r in sub}
            for Z in ZS:
                best_N = max(NS, key=lambda N: byZN[(Z, N)][8])
                argmax_counts[best_N] += 1
                argmax_by_Z[Z][best_N] += 1
                gap_184_by_Z[Z].append(byZN[(Z, 184)][8])
                d2n = (byZN[(Z, 182)][11] - byZN[(Z, 184)][11]) - (byZN[(Z, 184)][11] - byZN[(Z, 186)][11])
                d2n_184_by_Z[Z].append(d2n)
                diff_d2n_2gap.append(d2n - 2.0 * byZN[(Z, 184)][8])

    # Monotonic weakening of mean gap_n(Z, 184) from Z=100 to Z=128
    mean_gap_Z = [statistics.mean(gap_184_by_Z[Z]) for Z in ZS]
    for i in range(len(mean_gap_Z) - 1):
        if not (mean_gap_Z[i] > mean_gap_Z[i + 1]):
            raise ValueError(f"mean gap_n(184) not strictly decreasing at Z={ZS[i]}->{ZS[i+1]}")

    # Proton gaps by Z
    pgap_by_Z = {}
    for Z in ZS:
        vals = [r[14] for r in complete if r[0] == Z]
        pgap_by_Z[Z] = (statistics.mean(vals), statistics.stdev(vals), max(vals))

    # Orbitals at N=184 and N=186
    orb_184 = Counter((r[9], r[10]) for r in complete if r[1] == 184)
    orb_186 = Counter((r[9], r[10]) for r in complete if r[1] == 186)

    # Pearson correlations at N=184
    recs_184 = [r for r in complete if r[1] == 184]
    ys = [r[8] for r in recs_184]
    corrs = {
        name: pearson([r[col] for r in recs_184], ys)
        for name, col in [("Z", 0), ("r0", 2), ("a", 3), ("D", 4), ("so", 5)]
    }

    return {
        "gap_by_N": gap_by_N,
        "unbound_by_N": unbound_by_N,
        "argmax_counts": argmax_counts,
        "argmax_by_Z": argmax_by_Z,
        "gap_184_by_Z": gap_184_by_Z,
        "d2n_184_by_Z": d2n_184_by_Z,
        "diff_d2n_2gap": diff_d2n_2gap,
        "pgap_by_Z": pgap_by_Z,
        "orb_184": orb_184,
        "orb_186": orb_186,
        "corrs": corrs,
    }


def verify_solver_reproduction(tasks):
    max_de = 0.0
    max_dgap = 0.0
    max_drms2 = 0.0
    frozen_levels = None
    for t in range(4):
        h = 0.08 if t % 2 else 0.12
        box = 20 + 4 * (t // 2)
        nr = round(box / h)
        r = tasks[t][52]  # group 0, Z=114, N=184
        Z, N, r0, a, D, so, q = r[:7]
        e_n, gap_n, l_n, j_n, sum_n, levels_n = solve_spectrum(Z, N, 0, r0, a, D, so, h, nr, 0.0, q)
        e_p, gap_p, l_p, j_p, sum_p, _ = solve_spectrum(Z, N, 1, r0, a, D, so, h, nr, 0.0, q)
        sp = solve_spectrum(Z, N, 0, r0, a, D, so, h, nr, 1e-5, q)[4]
        sm = solve_spectrum(Z, N, 0, r0, a, D, so, h, nr, -1e-5, q)[4]
        rms2_n = (sp - sm) / (2e-5 * N)
        max_de = max(max_de, abs(e_n - r[7]), abs(e_p - r[13]))
        max_dgap = max(max_dgap, abs(gap_n - r[8]), abs(gap_p - r[14]))
        max_drms2 = max(max_drms2, abs(rms2_n - r[12]))
        if (l_n, j_n, l_p, j_p) != (r[9], r[10], r[15], r[16]):
            raise ValueError(f"task {t}: (l, 2j) mismatch")
        if t == 0:
            frozen_levels = levels_n
    if max_de > 1e-6 or max_dgap > 1e-6 or max_drms2 > 1e-5:
        raise ValueError(f"Sturm reproduction exceeded tolerance: de={max_de}, dgap={max_dgap}, drms2={max_drms2}")

    # Controlled (h, box) convergence check on task 0 group 0 Z=114 N=184
    Z, N, r0, a, D, so, _ = tasks[0][52][:7]
    g_12_20 = solve_spectrum(Z, N, 0, r0, a, D, so, 0.12, round(20 / 0.12))[1]
    g_08_20 = solve_spectrum(Z, N, 0, r0, a, D, so, 0.08, round(20 / 0.08))[1]
    g_12_24 = solve_spectrum(Z, N, 0, r0, a, D, so, 0.12, round(24 / 0.12))[1]
    g_08_24 = solve_spectrum(Z, N, 0, r0, a, D, so, 0.08, round(24 / 0.08))[1]
    g_04_24 = solve_spectrum(Z, N, 0, r0, a, D, so, 0.04, round(24 / 0.04))[1]
    box_shift = max(abs(g_12_24 - g_12_20), abs(g_08_24 - g_08_20))
    mesh_ratio = (g_12_24 - g_08_24) / (g_08_24 - g_04_24)
    if box_shift > 1e-4:
        raise ValueError(f"box shift too large: {box_shift}")
    if not (1.60 < mesh_ratio < 1.75):
        raise ValueError(f"O(h^2) convergence ratio out of range: {mesh_ratio}")

    d2n_fz, gap_fz, err_fz = check_frozen_potential_identity(frozen_levels, 184)
    return max_de, max_dgap, max_drms2, box_shift, mesh_ratio, err_fz, d2n_fz, gap_fz


def run_tamper_tests(manifest, tasks, frozen_levels):
    def expect_fail(fn):
        try:
            fn()
        except ValueError:
            return True
        return False

    rejected = 0
    total = 12

    # 1. Manifest SHA-256 tamper
    m1 = json.loads(json.dumps(manifest))
    m1["artifacts"]["results_0.json.gz"]["sha256"] = "0" * 64
    rejected += expect_fail(lambda: verify_manifest(m1))

    # 2. Manifest byte-length tamper
    m2 = json.loads(json.dumps(manifest))
    m2["artifacts"]["results_0.json.gz"]["bytes"] += 1
    rejected += expect_fail(lambda: verify_manifest(m2))

    # 3. Manifest problem_id tamper
    m3 = json.loads(json.dumps(manifest))
    m3["problem_id"] = "PC-999999"
    rejected += expect_fail(lambda: verify_manifest(m3))

    # 4. Dropped row tamper
    t4 = {k: [list(r) for r in v] for k, v in tasks.items()}
    t4[0].pop()
    rejected += expect_fail(lambda: validate_rows(t4))

    # 5. Dropped column tamper
    t5 = {k: [list(r) for r in v] for k, v in tasks.items()}
    t5[0][0].pop()
    rejected += expect_fail(lambda: validate_rows(t5))

    # 6. Nonzero q tamper
    t6 = {k: [list(r) for r in v] for k, v in tasks.items()}
    t6[0][0][6] = 0.5
    rejected += expect_fail(lambda: validate_rows(t6))

    # 7. Group parameter inconsistency tamper
    t7 = {k: [list(r) for r in v] for k, v in tasks.items()}
    t7[0][1][2] += 0.001
    rejected += expect_fail(lambda: validate_rows(t7))

    # 8. Negative neutron gap tamper
    t8 = {k: [list(r) for r in v] for k, v in tasks.items()}
    t8[0][0][8] = -0.01
    rejected += expect_fail(lambda: validate_rows(t8))

    # 9. Non-positive rms^2 tamper
    t9 = {k: [list(r) for r in v] for k, v in tasks.items()}
    t9[0][0][12] = 0.0
    rejected += expect_fail(lambda: validate_rows(t9))

    # 10. Unbound N=184 Fermi-energy tamper
    t10 = {k: [list(r) for r in v] for k, v in tasks.items()}
    for r in t10[0]:
        if r[1] == 184:
            r[7] = 0.5
            break
    rejected += expect_fail(lambda: analyze(t10))

    # 11. Monotonic weakening violation tamper
    t11 = {k: [list(r) for r in v] for k, v in tasks.items()}
    for r in t11[0][: FULL_GROUPS_PER_FILE * GROUP_SIZE]:
        if r[0] == 128 and r[1] == 184:
            r[8] = 50.0
    rejected += expect_fail(lambda: analyze(t11))

    # 12. Frozen-potential identity tamper (non-closed N=183 violates delta_{2n}^sp == 2*gap_n)
    rejected += expect_fail(lambda: check_frozen_potential_identity(frozen_levels, 183))

    return rejected, total


def verify_ame2020_and_deformed():
    """Pure-stdlib verification of AME2020 even-even Z=98..118 subset and deformed Woods-Saxon + BCS scan."""
    with gzip.open(os.path.join(DATA_DIR, "ame2020_even_z98_118.json.gz"), "rt", encoding="utf-8") as f:
        am = json.load(f)
    if am.get("schema") != "pc-12455-ame2020-subset-v1":
        raise ValueError("AME2020 schema mismatch")
    entries = am["entries"]
    tab = {(e["Z"], e["N"]): e for e in entries}
    n_meas = sum(not e["estimated"] for e in entries)
    n_est = sum(bool(e["estimated"]) for e in entries)
    if len(entries) != 77 or n_meas != 24 or n_est != 53:
        raise ValueError(f"unexpected AME2020 counts: {len(entries)}, {n_meas}, {n_est}")
    max_meas_N_s2n = 0
    max_meas_N_d2n = 0
    d2n_out = {}
    for (Z, N), e in tab.items():
        if e["estimated"]:
            continue
        if (Z, N - 2) in tab and not tab[(Z, N - 2)]["estimated"]:
            max_meas_N_s2n = max(max_meas_N_s2n, N)
            if (Z, N + 2) in tab and not tab[(Z, N + 2)]["estimated"]:
                max_meas_N_d2n = max(max_meas_N_d2n, N)
                em, ep = tab[(Z, N - 2)], tab[(Z, N + 2)]
                d2n = 2.0 * e["B_MeV"] - em["B_MeV"] - ep["B_MeV"]
                dd2n = math.sqrt(4.0 * e["dB_MeV"] ** 2 + em["dB_MeV"] ** 2 + ep["dB_MeV"] ** 2)
                d2n_out[(Z, N)] = (d2n, dd2n)
    # Check peak at N=152 for Cf(98), Fm(100), No(102)
    if not (d2n_out[(98, 152)][0] > d2n_out[(98, 150)][0] and d2n_out[(98, 152)][0] > d2n_out[(98, 154)][0]):
        raise ValueError("AME2020 Cf N=152 peak check failed")
    if not (d2n_out[(100, 152)][0] > d2n_out[(100, 150)][0] and d2n_out[(100, 152)][0] > d2n_out[(100, 154)][0]):
        raise ValueError("AME2020 Fm N=152 peak check failed")

    with gzip.open(os.path.join(DATA_DIR, "deformed_ws_scan.json.gz"), "rt", encoding="utf-8") as f:
        dw = json.load(f)
    if dw.get("schema") != "pc-12455-deformed-ws-v1":
        raise ValueError("deformed WS schema mismatch")
    sb = dw["spherical_benchmark"]
    de_n = abs(sb["ho_b0"]["eF_n"] - sb["sturm"]["eF_n"])
    dg_n = abs(sb["ho_b0"]["gap_n"] - sb["sturm"]["gap_n"])
    de_p = abs(sb["ho_b0"]["eF_p"] - sb["sturm"]["eF_p"])
    dg_p = abs(sb["ho_b0"]["gap_p"] - sb["sturm"]["gap_p"])
    if max(de_n, dg_n, de_p, dg_p) > 0.15:
        raise ValueError(f"HO vs Sturm spherical benchmark drift too large: {de_n}, {dg_n}, {de_p}, {dg_p}")
    st = dw["shifted_sphere_so_test"]
    if st["max_abs_dE_MeV"] > 0.005 or st["max_Mpm_asym"] > 1e-4:
        raise ValueError(f"shifted-sphere SO test failed: {st}")
    # Check algebraic consistency of delta_2n_sp and delta_2n_bcs
    max_d2n_err = 0.0
    n184_lookup = {}
    for rec in dw["n184_scan"]:
        lv = rec["levels"]
        for N_c in (180, 182, 184, 186):
            em = lv[str(N_c - 2)]["sumE"]
            e0 = lv[str(N_c)]["sumE"]
            ep = lv[str(N_c + 2)]["sumE"]
            bm = lv[str(N_c - 2)]["e_bcs"]
            b0 = lv[str(N_c)]["e_bcs"]
            bp = lv[str(N_c + 2)]["e_bcs"]
            max_d2n_err = max(max_d2n_err, abs((em - 2 * e0 + ep) - lv[str(N_c)]["delta_2n_sp"]))
            max_d2n_err = max(max_d2n_err, abs((bm - 2 * b0 + bp) - lv[str(N_c)]["delta_2n_bcs"]))
        n184_lookup[(rec["Z"], rec["beta2"])] = lv
    if max_d2n_err > 1e-9:
        raise ValueError(f"deformed WS delta_2n algebraic mismatch: {max_d2n_err}")
    n152_lookup = {(rec["Z"], rec["beta2"]): rec["levels"] for rec in dw["n152_scan"]}
    return {
        "ame_counts": (len(entries), n_meas, n_est),
        "max_meas_N_s2n": max_meas_N_s2n,
        "max_meas_N_d2n": max_meas_N_d2n,
        "d2n_out": d2n_out,
        "ho_bench_err": (de_n, dg_n, de_p, dg_p, sb["ho_b0"]["max_asym"]),
        "so_shift": (st["max_abs_dE_MeV"], st["max_Mpm_asym"]),
        "max_d2n_err": max_d2n_err,
        "n184_lookup": n184_lookup,
        "n152_lookup": n152_lookup,
    }


def main():
    manifest_path = os.path.join(DATA_DIR, "manifest.json")
    with open(manifest_path, "r", encoding="utf-8") as f:
        manifest = json.load(f)

    n_art = verify_manifest(manifest)
    tasks = load_tasks()
    total_rows = validate_rows(tasks)
    stats = analyze(tasks)
    max_de, max_dgap, max_drms2, box_shift, mesh_ratio, err_fz, d2n_fz, gap_fz = verify_solver_reproduction(tasks)
    ext = verify_ame2020_and_deformed()

    # Obtain frozen levels for tamper test #12
    Z, N, r0, a, D, so, q = tasks[0][52][:7]
    _, _, _, _, _, frozen_levels = solve_spectrum(Z, N, 0, r0, a, D, so, 0.12, round(20 / 0.12), 0.0, q)
    rejected, total_tamper = run_tamper_tests(manifest, tasks, frozen_levels)
    if rejected != total_tamper:
        raise ValueError(f"only {rejected}/{total_tamper} tamper tests rejected")

    print("PC-012455 VERIFICATION PASS")
    print(f"manifest_artifacts_verified: {n_art}/9")
    print(f"rows_verified: {total_rows} (156 complete groups x 105 + 4 remainder rows, 0 schema/param errors)")
    print("neutron_gap_by_N (MeV):")
    for N_val in NS:
        m, s, med, npos, ntot = stats["gap_by_N"][N_val]
        print(f"  N={N_val}: mean={m:.4f} sd={s:.4f} median={med:.4f} frac_pos={npos}/{ntot} unbound={stats['unbound_by_N'][N_val]}/{ntot}")
    print(
        f"argmax_N_gap_n: N=184 {stats['argmax_counts'][184]}/2340 ({100*stats['argmax_counts'][184]/2340:.2f}%), "
        f"N=178 {stats['argmax_counts'][178]}/2340 ({100*stats['argmax_counts'][178]/2340:.2f}%)"
    )
    print("candidate_proton_closures_at_N184:")
    for Z_val in (100, 114, 120, 126, 128):
        g_vals = stats["gap_184_by_Z"][Z_val]
        d_vals = stats["d2n_184_by_Z"][Z_val]
        pm, ps, pmax = stats["pgap_by_Z"][Z_val]
        arg184 = stats["argmax_by_Z"][Z_val][184]
        print(
            f"  Z={Z_val}: gap_n={statistics.mean(g_vals):.4f}+/-{statistics.stdev(g_vals):.4f} "
            f"delta2n_sp={statistics.mean(d_vals):.4f}+/-{statistics.stdev(d_vals):.4f} "
            f"argmax184={arg184}/156 gap_p={pm:.4f}+/-{ps:.4f} (max={pmax:.4f})"
        )
    print(
        f"delta2n_sp(184)_minus_2gap_n(184): "
        f"{statistics.mean(stats['diff_d2n_2gap']):.4f}+/-{statistics.stdev(stats['diff_d2n_2gap']):.4f} MeV"
    )
    print(
        "orbitals_N184: "
        + ", ".join(f"(l={k[0]},2j={k[1]}):{v}" for k, v in stats["orb_184"].most_common())
    )
    print(
        "orbitals_N186: "
        + ", ".join(f"(l={k[0]},2j={k[1]}):{v}" for k, v in stats["orb_186"].most_common())
    )
    print(
        "correlations_gap_n184: "
        + ", ".join(f"{k}={v:+.4f}" for k, v in stats["corrs"].items())
    )
    print(
        f"sturm_reproduction: max|de|={max_de:.2e} max|dgap|={max_dgap:.2e} max|drms2|={max_drms2:.2e} "
        f"box_shift={box_shift:.2e} O(h2)_ratio={mesh_ratio:.4f}"
    )
    print(
        f"frozen_potential_identity: |delta2n_sp-2*gap_n|={err_fz:.2e} "
        f"(delta2n_sp={d2n_fz:.6f}, gap_n={gap_fz:.6f})"
    )
    nt, nm, ne = ext["ame_counts"]
    print(
        f"ame2020_even_z98_118: {nt} entries ({nm} measured, {ne} estimated); "
        f"max_meas_N_S2n={ext['max_meas_N_s2n']}, max_meas_N_d2n={ext['max_meas_N_d2n']}"
    )
    for key in [(98, 150), (98, 152), (98, 154), (100, 150), (100, 152), (100, 154), (102, 152)]:
        dv, dd = ext["d2n_out"][key]
        print(f"  AME2020 d2n(Z={key[0]},N={key[1]})={dv:.3f}+/-{dd:.3f} MeV")
    de_n, dg_n, de_p, dg_p, hasym = ext["ho_bench_err"]
    print(
        f"deformed_ws_benchmarks: HO_vs_Sturm(de_n={de_n:.4f},dgap_n={dg_n:.4f},de_p={de_p:.4f},dgap_p={dg_p:.4f} MeV, "
        f"H_asym={hasym:.2e}); shifted_sphere_SO(max|dE|={ext['so_shift'][0]:.6f} MeV, Mpm_asym={ext['so_shift'][1]:.2e}); "
        f"d2n_alg_err={ext['max_d2n_err']:.2e}"
    )
    for Z_c in (114, 120, 126):
        row_s = []
        for b2 in (-0.05, 0.0, 0.05, 0.10):
            lv = ext["n184_lookup"][(Z_c, b2)]
            row_s.append(f"b2={b2:+.2f}:gap={lv['184']['gap']:.3f}/d2n_bcs={lv['184']['delta_2n_bcs']:.3f}")
        print(f"  Z={Z_c}_N184: " + " | ".join(row_s))
    print(
        f"  Z=114_b2=-0.05_N182_vs_N184: gap=({ext['n184_lookup'][(114,-0.05)]['182']['gap']:.3f},"
        f"{ext['n184_lookup'][(114,-0.05)]['184']['gap']:.3f}) "
        f"d2n_bcs=({ext['n184_lookup'][(114,-0.05)]['182']['delta_2n_bcs']:.3f},"
        f"{ext['n184_lookup'][(114,-0.05)]['184']['delta_2n_bcs']:.3f})"
    )
    for b2 in (0.0, 0.25):
        lv = ext["n152_lookup"][(100, b2)]
        d152 = (lv["150"]["e_bcs"] - lv["152"]["e_bcs"]) - (lv["152"]["e_bcs"] - lv["154"]["e_bcs"])
        print(f"  Z=100_Fm_b2={b2:.2f}: gap148={lv['148']['gap']:.3f} gap152={lv['152']['gap']:.3f} d2n_bcs152={d152:.3f}")
    print(f"tamper_tests_rejected: {rejected}/{total_tamper}")


if __name__ == "__main__":
    main()
