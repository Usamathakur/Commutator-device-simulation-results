#!/usr/bin/env python3
"""Reads the ATLAS logs written by commutator_live_demo.in and prints a pass/fail summary + plots.
Usage:  python check_demo.py [folder_with_DEMO_logs]     (default: current folder)
Writes DEMO_SUMMARY.txt (paste this to Claude) and DEMO_*.png (for slides, if matplotlib is installed).
Log columns per row: d  time  [bottomX: V V I]  [topX: V V I]  [drainX: V V I]   (currents in A/um)"""
import sys, os, glob
W_UM = 0.1                     # assumed device width (um) for absolute energy
folder = sys.argv[1] if len(sys.argv) > 1 else '.'
out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)

def load(fn):
    R = []
    for l in open(fn, errors='ignore'):
        if l.startswith('d '):
            p = l.split()
            try: R.append([float(x) for x in p[1:11]])
            except ValueError: pass
    # the first row of every ATLAS log is the initial-step artefact (|I| ~ 1e10); drop it and any non-physical row
    return [r for r in R[1:] if max(abs(r[3]), abs(r[6]), abs(r[9])) < 1.0]     # [t, Vb,Vb2,Ib, Vt,Vt2,It, Vd,Vd2,Id]

def reads(R):
    """end-of-pulse topX read value for every contiguous window where topX is at 0.5 V"""
    W, cur = [], []
    for r in R:
        if r[4] > 0.4: cur.append(r)
        elif cur: W.append(cur); cur = []
    if cur: W.append(cur)
    return [(w[0][0], w[-1][0], w[-1][6]) for w in W]       # (start, end, current)

def energy(R, col_v, col_i):
    E = 0.0
    for a, b in zip(R, R[1:]):
        if abs(a[col_v]) > 0.05 or abs(b[col_v]) > 0.05:
            E += 0.5 * (abs(a[col_v] * a[col_i]) + abs(b[col_v] * b[col_i])) * (b[0] - a[0])
    return E                                                  # J per um of width

def fn(name):
    p = os.path.join(folder, name)
    return p if os.path.exists(p) else None

fig = {}
P('=== COMMUTATOR LIVE DEMO: CHECK SUMMARY ===')
# ---------------- section 1
f1 = fn('DEMO_1_cycles.log')
if f1:
    R = load(f1); rd = reads(R)
    P(f'\n[1] two-cycle test: {len(R)} log rows, {len(rd)} read windows found (expected 4)')
    if len(rd) >= 4:
        H1, L1, H2, L2 = (x[2] for x in rd[:4])
        P(f'    cycle 1: HIGH {H1:.4e}  LOW {L1:.4e}  A/um   ratio {abs(H1/L1):.0f}')
        P(f'    cycle 2: HIGH {H2:.4e}  LOW {L2:.4e}  A/um   ratio {abs(H2/L2):.0f}')
        dH = abs(H2/H1 - 1) * 100; dL = abs(L2/L1 - 1) * 100
        P(f'    cycle-to-cycle change: HIGH {dH:.3f} %   LOW {dL:.3f} %')
        ok1 = abs(H1/L1) > 20; ok2 = dH < 2 and dL < 2; ok3 = 1.5e-7 < H1 < 3.5e-7
        P(f'    CHECK ratio > 20 .............. {"PASS" if ok1 else "FAIL"}')
        P(f'    CHECK cycles repeat (<2 %) .... {"PASS" if ok2 else "FAIL"}')
        P(f'    CHECK HIGH near 2.3e-7 (paper)  {"PASS" if ok3 else "CHECK"}   (paper: HIGH 2.343e-7, LOW ~1.8e-9, ratio ~129)')
        fig['cycles'] = (R, rd)
    # SET and RESET energy of cycle 1
    t_reset = None
    for r in R:
        if abs(r[7]) > 0.05: t_reset = r[0]; break
    if t_reset:
        Rs = [r for r in R if r[0] < t_reset - 1e-9]; Rr = [r for r in R if t_reset - 1e-9 <= r[0] <= t_reset + 5e-9]
        Es = energy(Rs, 1, 3); Er = energy(Rr, 7, 9)
        P(f'    SET energy (cycle 1, bottomX V*I*t): {Es:.3e} J/um  = {Es*W_UM*1e15:.1f} fJ at {W_UM} um width  (paper 8.93e-13 J/um at 100 ns)')
        P(f'    RESET energy (cycle 1): {Er:.3e} J/um  = {Er*W_UM*1e15:.3f} fJ        (paper 4.9e-15 J/um)')
else:
    P('\n[1] DEMO_1_cycles.log not found')
# ---------------- section 2
f2 = fn('DEMO_2_recovery.log')
if f2:
    R = load(f2); rd = reads(R)
    t_r = max((r[0] for r in R if abs(r[7]) > 0.05), default=0.0)
    P(f'\n[2] recovery after RESET: {len(rd)} reads (expected 7: right after RESET, then 0.1,0.3,1,3,10,100 us)')
    pts = [(max(e - t_r, 1e-9), I) for s, e, I in rd]
    for t, I in pts: P(f'    {t*1e6:10.3f} us after RESET   read {I:+.4e} A/um')
    if len(pts) >= 2:
        P(f'    CHECK state recovers toward rest (last/first > 10): {"YES" if abs(pts[-1][1]/pts[0][1]) > 10 else "NO"}   (paper: ~1e-9 at 45 ns to ~2.5e-7 by 100 us)')
        fig['recov'] = pts
else:
    P('\n[2] DEMO_2_recovery.log not found (section may still be running)')
# ---------------- section 3
f3 = fn('DEMO_3_drainmap.log')
if f3:
    R = load(f3); rd = reads(R)
    V = [None, -0.2, -0.4, -0.8, -1.2, -1.6, -2.0]
    P(f'\n[3] drain RESET map (cumulative, exploratory): {len(rd)} reads (expected 7)')
    for i, (s, e, I) in enumerate(rd):
        P(f'    after {"SET" if i==0 else f"{V[i]:+.1f} V drain pulse"}:  {I:+.4e} A/um')
    fig['map'] = [(V[i], rd[i][2]) for i in range(1, min(len(rd), 7))]
else:
    P('\n[3] DEMO_3_drainmap.log not found')
# ---------------- structures
sf = sorted(glob.glob(os.path.join(folder, 'DEMO_*.str')))
P('\nstructure files found:', ', '.join(os.path.basename(x) for x in sf) or 'none')
# ---------------- plots
try:
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    if 'cycles' in fig:
        R, rd = fig['cycles']; t = [r[0]*1e9 for r in R]
        a = plt.subplots(2, 1, figsize=(8, 6), sharex=True)[1]
        a[0].plot(t, [r[1] for r in R], 'C0', label='bottomX (SET)'); a[0].plot(t, [r[4] for r in R], 'C1', label='topX (READ)')
        a[0].plot(t, [r[7] for r in R], 'C2', label='drainX (RESET)'); a[0].set_ylabel('applied voltage (V)'); a[0].legend(fontsize=8)
        a[1].plot(t, [abs(r[6])+1e-13 for r in R], 'k', lw=0.8); a[1].set_yscale('log'); a[1].set_ylabel('|topX current| (A/um)')
        for k, (s, e, I) in enumerate(rd): a[1].plot(e*1e9, abs(I), 'ro'); a[1].annotate(('HIGH' if k % 2 == 0 else 'LOW'), (e*1e9, abs(I)), fontsize=8)
        a[1].set_xlabel('time (ns)'); plt.tight_layout(); plt.savefig(os.path.join(folder, 'DEMO_fig1_two_cycles.png'), dpi=180); plt.close()
    if 'recov' in fig:
        plt.figure(figsize=(6, 4)); t, I = zip(*fig['recov']); plt.loglog(t, [abs(x) for x in I], 'o-')
        plt.xlabel('time after RESET (s)'); plt.ylabel('|read current| (A/um)'); plt.grid(alpha=.3); plt.tight_layout()
        plt.savefig(os.path.join(folder, 'DEMO_fig2_recovery.png'), dpi=180); plt.close()
    if 'map' in fig:
        plt.figure(figsize=(6, 4)); v, I = zip(*fig['map']); plt.plot([-x for x in v], I, 'o-')
        plt.xlabel('drain RESET magnitude (V)'); plt.ylabel('read current (A/um)'); plt.grid(alpha=.3); plt.tight_layout()
        plt.savefig(os.path.join(folder, 'DEMO_fig3_drainmap.png'), dpi=180); plt.close()
    P('plots written: DEMO_fig1_two_cycles.png, DEMO_fig2_recovery.png, DEMO_fig3_drainmap.png (those with data)')
except ImportError:
    P('matplotlib not installed: numbers only (pip install matplotlib for plots)')
open(os.path.join(folder, 'DEMO_SUMMARY.txt'), 'w').write('\n'.join(out) + '\n')
print('\nsaved DEMO_SUMMARY.txt')
