#!/usr/bin/env python3
"""Analyze CFC_MS_*.log from commutator_multistate_gate2_campaign.in.
Usage: python3 -I analyze_multistate.py <folder>
Convention: every READ is a 20 ns dwell at fixed bias; the value used is the last
point of the dwell (same as the A1/A2 characterization). Levels are 'distinguishable'
when adjacent read currents differ by more than 10 percent.
"""
import sys, os, re, math

def load(path):
    names, rows = [], []
    for line in open(path, errors="ignore"):
        if line.startswith("f "): names = [n.lower() for n in re.findall(r'"([^"]+)"', line)]
        elif line.startswith("d "): rows.append([float(x) for x in line.split()[1:]])
    return names, rows

def windows(path, min_dur=1.5e-8):
    names, rows = load(path)
    n = len(names); out = []; cur = []; key = None
    for r in rows:
        k = tuple(round(r[1 + 3 * i], 4) for i in range(n))
        if k != key:
            if cur and cur[-1][0] - cur[0][0] >= min_dur: out.append((dict(zip(names, key)), cur[-1], names))
            cur = []; key = k
        cur.append(r)
    if cur and cur[-1][0] - cur[0][0] >= min_dur: out.append((dict(zip(names, key)), cur[-1], names))
    return out

def cur(win, name):
    bias, row, names = win
    return row[1 + 3 * names.index(name) + 2]

def levels(vals, label):
    mags = [abs(v) for v in vals]
    dist = 1
    for a, b in zip(mags, mags[1:]):
        if abs(b - a) > 0.1 * max(a, b): dist += 1
    mono = all(b >= a for a, b in zip(mags, mags[1:])) or all(b <= a for a, b in zip(mags, mags[1:]))
    rng = max(mags) / min(mags) if min(mags) else float("inf")
    print(f"  {label}: {len(vals)} reads, {dist} distinguishable steps, monotonic={mono}, range={rng:.3g}x, ~{math.log2(max(dist,1)):.1f} bits")

def find(folder, tag):
    for fn in sorted(os.listdir(folder)):
        if re.search(rf"CFC_MS_{tag}\.log$", fn): return os.path.join(folder, fn)

def main(folder):
    p = find(folder, "M1")
    if p:
        w = [x for x in windows(p) if x[0].get("topx") == 0.5]
        v = [cur(x, "topx") for x in w]
        print("M1 SET-time staircase (cumulative SET 1,2,5,10,20,50,100 ns):")
        print("  read current:", ["%.2e" % x for x in v]); levels(v, "levels")
    p = find(folder, "M2")
    if p:
        w = [x for x in windows(p) if x[0].get("topx") == 0.5]
        v = [cur(x, "topx") for x in w]
        print("M2 SET-amplitude staircase (1.2,1.4,...,2.4 V, 30 ns):")
        print("  read current:", ["%.2e" % x for x in v]); levels(v, "levels")
    for tag in ("M3N", "M3P"):
        p = find(folder, tag)
        if p:
            w = [x for x in windows(p) if x[0].get("topx") == 0.5]
            v = [cur(x, "topx") for x in w]
            print(f"{tag} gate2 modulation (baseline, then gate pulses 0.5,1,2,3 V):")
            print("  read current:", ["%.2e" % x for x in v])
            print("  change vs baseline:", ["%+.1f%%" % (100 * (x - v[0]) / abs(v[0])) for x in v[1:]]); levels(v, "levels")
    p = find(folder, "M4")
    if p:
        w = [x for x in windows(p) if x[0].get("topx", 0) in (0.2, 0.4, 0.6, 0.8)]
        print("M4 one write, reads at 0.2/0.4/0.6/0.8 V at three delays:")
        for g in range(0, len(w), 4):
            print("  delay group", g // 4, ["%.2e" % cur(x, "topx") for x in w[g:g + 4]])
    p = find(folder, "P")
    if p:
        w = [x for x in windows(p) if x[0].get("link", 0) > 0 and x[0].get("topa") == 0.5]
        combos = ["A=HIGH,B=HIGH", "A=HIGH,B=LOW", "A=LOW,B=LOW", "A=LOW,B=HIGH"]
        print("P linked pair (link swept 0.1..0.5 V, topA 0.5 V). Floating-link voltage = where |I_A| = |I_B|:")
        for i, c in enumerate(combos):
            ws = w[5 * i:5 * i + 5]
            if len(ws) < 5: continue
            vl = [x[0]["link"] for x in ws]; d = [abs(cur(x, "topa")) - abs(cur(x, "drainb")) for x in ws]
            vstar = None
            for j in range(4):
                if d[j] * d[j + 1] <= 0 and d[j] != d[j + 1]:
                    vstar = vl[j] + (vl[j + 1] - vl[j]) * d[j] / (d[j] - d[j + 1])
            print(f"  {c}: I_topA={['%.1e' % cur(x,'topa') for x in ws]} I_drainB={['%.1e' % cur(x,'drainb') for x in ws]}  V*={'%.3f V' % vstar if vstar else 'no crossing'}")

if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else ".")
