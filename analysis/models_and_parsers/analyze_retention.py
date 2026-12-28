#!/usr/bin/env python3
"""Analyze the CFC_NV_*_HOLD.log files from commutator_nonvolatility_campaign.in.

Usage: python3 -I analyze_retention.py <folder with CFC_NV_*_HOLD.log>

For each section it extracts the end-of-dwell topX current of every 20 ns READ
pulse (the same A1/A2 convention as the Commutator characterization) against the
time since the programming/RESET pulse was released, then reports:
  * read current vs time           (does the stored state fade?)
  * tau_63 = time for the read current to move 63% of the way to its 1 ms value
  * Arrhenius activation energy from R2/R3/R4 (LOW state at 300/350/400 K)
  * read window HIGH/LOW vs time   (R1 vs R2, same conditions)
  * pair section P: A and B read currents at each time (crosstalk / retention)
"""
import sys, os, math, re

def load(path):
    names, rows = [], []
    for line in open(path, errors="ignore"):
        if line.startswith("f "): names = [n.lower() for n in re.findall(r'"([^"]+)"', line)]
        elif line.startswith("d "): rows.append([float(x) for x in line.split()[1:]])
    return names, rows

def reads(path, vcol_name="topx", jcol_name=None, thr=0.45):
    names, rows = load(path)
    k = names.index(vcol_name) if vcol_name in names else 1
    v = 1 + 3 * k; j = v + 2
    t_rel = rows[0][0] - 5e-11
    out, win = [], []
    for r in rows:
        if r[v] > thr: win.append(r)
        elif win: out.append((win[-1][0] - t_rel - 2e-8, win[-1][j])); win = []
    if win: out.append((win[-1][0] - t_rel - 2e-8, win[-1][j]))
    return out

def tau63(series):
    i0, iN = series[0][1], series[-1][1]
    if i0 == iN: return None
    tgt = i0 + 0.63 * (iN - i0)
    for (t0, a), (t1, b) in zip(series, series[1:]):
        if (a - tgt) * (b - tgt) <= 0 and a != b:
            f = (tgt - a) / (b - a)
            return math.exp(math.log(max(t0, 1e-9)) + f * (math.log(t1) - math.log(max(t0, 1e-9))))
    return None

def main(folder):
    res = {}
    for fn in sorted(os.listdir(folder)):
        m = re.match(r"(?:[0-9a-f]{8}-)?CFC_NV_([A-Z0-9]+)_HOLD\.log$", fn)
        if m and m.group(1) != "P":
            res[m.group(1)] = reads(os.path.join(folder, fn))
    print("Section | read current (A/um) at t after release")
    for s, ser in res.items():
        print(f"{s}: " + "  ".join(f"{t:.1e}s:{i:+.2e}" for t, i in ser) + f"   tau63={tau63(ser)}")
    temps = {"R2": 300, "R3": 350, "R4": 400}
    pts = [(1.0 / T, math.log(1 / tau63(res[s]))) for s, T in temps.items() if s in res and tau63(res[s])]
    if len(pts) >= 2:
        (x0, y0), (x1, y1) = pts[0], pts[-1]
        Ea = -8.617e-5 * (y1 - y0) / (x1 - x0)
        print(f"\nArrhenius activation energy from {len(pts)} temperatures: {Ea:.2f} eV (trap depth was 0.40 eV)")
    if "R1" in res and "R2" in res:
        print("\nread window |I_HIGH|/|I_LOW| vs time:")
        for (t, h), (_, l) in zip(res["R1"], res["R2"]):
            print(f"  {t:.1e} s: {abs(h/l) if l else float('inf'):.3g}")
    for fn in os.listdir(folder):
        if re.search(r"CFC_NV_P_HOLD\.log$", fn):
            a = reads(os.path.join(folder, fn), "topa"); b = reads(os.path.join(folder, fn), "topb")
            print("\nPair: topA / topB read currents")
            for (t, x), (_, y) in zip(a, b): print(f"  {t:.1e} s: A {x:+.2e}   B {y:+.2e}")

if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else ".")
