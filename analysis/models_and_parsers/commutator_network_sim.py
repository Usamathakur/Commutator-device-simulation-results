#!/usr/bin/env python3
"""
Commutator 100-device network simulation (behavioral model built from TCAD logs).

WHAT IS MEASURED (TCAD, your logs)            WHAT IS ASSUMED (flagged in output)
- write voltage -> read level   (M2, C1)      - wires are ideal; cell-to-cell cross-talk is NOT modelled
- gate-2 pulse -> level change  (M3P, C1)      (the linked-pair TCAD run did not apply its bias)
- state drift with time         (R1)           - device-to-device variability (sigma, swept)
- read current at 0.5 V         (all)          - retention scale 's' (1 = TCAD trap surrogate; >1 = what
- READ energy per ns            (A1/A2)          a real vacancy filament MIGHT do; swept, not claimed)

Run:  python3 commutator_network_sim.py [outdir]
"""
import sys, os, json
import numpy as np

OUT = sys.argv[1] if len(sys.argv) > 1 else "network_results"
os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(7)

# ----------------------------------------------------------------- TCAD data
V_READ = 0.5
I_EQ = 2.52e-7                      # A/um, resting level (R1 plateau, 111 us - 1.1 ms)
# R1: LOW state after RESET, read at 0.5 V (time since write, current)
R1_T = np.array([45e-9, 167e-9, 1.189e-6, 11.21e-6, 111.2e-6, 1.111e-3])
R1_I = np.array([1.51e-9, 1.56e-8, 2.26e-7, 2.46e-7, 2.52e-7, 2.52e-7])
# M2/C1: write amplitude (30 ns / 20 ns) -> read current right after write
W_V = np.array([1.2, 1.4, 1.6, 1.8, 2.0, 2.2, 2.4])
W_I = np.array([2.44e-7, 2.45e-7, 2.48e-7, 2.28e-7, 1.23e-7, 4.51e-8, 3.77e-9])
# C1 gate-2 steps: mean change in log10(I) per pulse (0.5,1,2,3 V), from the 1.6 V and 2.0 V starts
G_V = np.array([0.0, 0.5, 1.0, 2.0, 3.0])
G_DLOG = np.array([0.0, -0.10, -0.06, -0.31, -0.60])
# 8 levels reachable in the C1 run (A/um at 0.5 V): 3 bits, >=30% apart
LEVELS8 = np.array([2.48e-7, 1.61e-7, 1.22e-7, 6.1e-8, 1.55e-8, 1.04e-8, 7.3e-9, 3.7e-9])
I_FLOOR = 3.0e-9
E_READ_PER_NS = 8.76e-16            # J/um per ns of READ (A1/A2)
WIDTH_UM = 0.1                      # assumed device width (same assumption as the doc)

# ----------------------------------------------------------------- compact model
_logT = np.log10(R1_T); _logI = np.log10(R1_I)

def write_level(v):
    """Read current right after a write pulse of amplitude v."""
    return 10 ** np.interp(v, W_V, np.log10(W_I))

def gate2_pulse(I, vg):
    return max(10 ** (np.log10(I) + np.interp(vg, G_V, G_DLOG)), I_FLOOR)

def drift(I0, dt, s=1.0):
    """State after waiting dt seconds. Uses the measured R1 recovery curve as a universal path;
    s>1 slows it by that factor (assumed retention scale)."""
    I0 = np.clip(I0, R1_I[0], I_EQ)
    t_eff = 10 ** np.interp(np.log10(I0), _logI, _logT)       # where on the curve this level sits
    t_new = t_eff + dt / s
    return 10 ** np.interp(np.log10(t_new), _logT, _logI)

def nearest_level(I, levels):
    return np.argmin(np.abs(np.log10(I)[..., None] - np.log10(levels)), axis=-1)

# ----------------------------------------------------------------- tests
res = {}

# T0: how long can the 8 levels be told apart? (no variability)
def sep_time(s):
    for dt in np.logspace(-9, 3, 400):
        L = drift(LEVELS8, dt, s)
        if np.any(nearest_level(L, LEVELS8) != np.arange(8)):
            return dt
    return np.inf
res["T0_level_lifetime_s"] = {str(s): sep_time(s) for s in (1, 1e3, 1e6, 1e9, 1e12)}

# T1: 10x10 = 100 cells store 3-bit values; read after delay; symbol error rate
def storage_ser(delay, s, sigma):
    n = 20000
    sym = rng.integers(0, 8, size=(n // 100, 100))
    I0 = LEVELS8[sym] * 10 ** rng.normal(0, sigma, sym.shape)
    I = drift(I0, delay, s)
    return float(np.mean(nearest_level(I, LEVELS8) != sym))
delays = [1e-8, 1e-7, 1e-6, 1e-5, 1e-3, 1.0, 1e3, 1e5, 3e8]
res["T1_storage_ser"] = {f"s={s:g}": {f"{d:g}s": storage_ser(d, s, 0.03) for d in delays} for s in (1, 1e6, 1e12)}
res["T1_sigma_sweep_at_50ns_s1"] = {f"{sg}": storage_ser(5e-8, 1, sg) for sg in (0.0, 0.03, 0.06, 0.1, 0.15)}

# T2: binary logic with 100 cells (HIGH = 2.48e-7 level, LOW = 3.7e-9 level), read within 50 ns of write
def logic_trial(op, sigma, delay, s, n=2000):
    a = rng.integers(0, 2, n); b = rng.integers(0, 2, n); c = rng.integers(0, 2, n)
    def cell(bit):
        I0 = np.where(bit == 1, LEVELS8[0], LEVELS8[-1]) * 10 ** rng.normal(0, sigma, n)
        return drift(I0, delay, s)
    Ia, Ib, Ic = cell(a), cell(b), cell(c)
    # parallel lines add current (OR-like / threshold); series chain passes ~ the weakest (AND-like)
    if op == "OR":  y = (Ia + Ib) > 0.5 * LEVELS8[0]; t = a | b
    elif op == "AND": y = np.minimum(Ia, Ib) > 0.5 * LEVELS8[0]; t = a & b
    elif op == "NOR": y = ~((Ia + Ib) > 0.5 * LEVELS8[0]); t = 1 - (a | b)
    elif op == "NAND": y = ~(np.minimum(Ia, Ib) > 0.5 * LEVELS8[0]); t = 1 - (a & b)
    elif op == "MAJ3": y = (Ia + Ib + Ic) > 1.5 * LEVELS8[0]; t = ((a + b + c) >= 2).astype(int)
    elif op == "XOR":  # two-stage: (a OR b) AND NOT (a AND b), second stage re-thresholded to full levels
        o = (Ia + Ib) > 0.5 * LEVELS8[0]; an = np.minimum(Ia, Ib) > 0.5 * LEVELS8[0]; y = o & ~an; t = a ^ b
    return float(np.mean(y.astype(int) != t))
ops = ["OR", "AND", "NOR", "NAND", "MAJ3", "XOR"]
res["T2_logic_error"] = {op: {f"sigma={sg}": {f"delay={d:g}s": logic_trial(op, sg, d, 1) for d in (1e-8, 5e-8, 1e-7, 1e-6)}
                              for sg in (0.0, 0.1)} for op in ops}

# T3: analog matrix-vector multiply, 10x10 crossbar (100 cells) on a real 10-class task
from sklearn.datasets import load_digits
from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import train_test_split
X, y = load_digits(return_X_y=True)
Xtr, Xte, ytr, yte = train_test_split(X, y, test_size=0.4, random_state=1, stratify=y)
pca = PCA(10, random_state=0).fit(Xtr)
Ztr, Zte = pca.transform(Xtr), pca.transform(Xte)
zmin = Ztr.min(0); zmax = Ztr.max(0)
nrm = lambda Z: np.clip((Z - zmin) / (zmax - zmin), 0, 1)   # inputs 0..1 -> 0..0.5 V on the lines
Ztr, Zte = nrm(Ztr), nrm(Zte)
clf = LogisticRegression(max_iter=3000, C=10).fit(Ztr, ytr)
W = clf.coef_.T                                  # 10 inputs x 10 classes = 100 weights
acc_float = float((clf.predict(Zte) == yte).mean())

def quantize_to(W, levels_lin):
    """map each weight to the nearest available conductance level (scaled to the weight range)"""
    lo, hi = W.min(), W.max()
    lv = np.sort(levels_lin); lv = (lv - lv.min()) / (lv.max() - lv.min()) * (hi - lo) + lo
    idx = np.argmin(np.abs(W[..., None] - lv), -1)
    return idx, lv

def analog_acc(levels_phys, delay, s, sigma, trials=5, drift_on=True):
    """levels_phys: physical read currents (A/um) of the 8 programmable levels.
    Weights are quantized to the nearest available level (levels mapped linearly onto the weight range),
    cells drift/vary, then weights are read back from currents (reference-column subtraction)."""
    out = []
    lv_s = np.sort(levels_phys); lo, hi = W.min(), W.max()
    for _ in range(trials):
        idx, _lv = quantize_to(W, lv_s)
        I0 = lv_s[idx] * 10 ** rng.normal(0, sigma, idx.shape)
        I = drift(I0, delay, s) if drift_on else I0
        Wd = (I - lv_s.min()) / (lv_s.max() - lv_s.min()) * (hi - lo) + lo
        out.append(((Zte @ Wd + clf.intercept_).argmax(1) == yte).mean())
    return float(np.mean(out))

LIN8 = np.linspace(LEVELS8.min(), LEVELS8.max(), 8)      # same range, equally spaced (needs program-and-verify)
res["T3_float_accuracy"] = acc_float
res["T3_ideal_8level_no_drift_no_noise"] = analog_acc(LIN8, 0, 1, 0.0, drift_on=False)
res["T3_native_levels_as_measured"] = {
    f"wait={d:g}s,s={s:g}": analog_acc(LEVELS8, d, s, 0.03) for d, s in
    [(0, 1), (2e-8, 1), (1e-7, 1), (1e-6, 1), (1e-3, 1e6), (1e5, 1e12)]}
res["T3_calibrated_equal_spacing"] = {
    f"wait={d:g}s,s={s:g}": analog_acc(LIN8, d, s, 0.03) for d, s in
    [(0, 1), (2e-8, 1), (1e-7, 1), (1e-6, 1), (1e-3, 1e6), (1e5, 1e12)]}
res["T3_calibrated_sigma_sweep_fresh"] = {f"{sg}": analog_acc(LIN8, 0, 1, sg) for sg in (0.0, 0.03, 0.1, 0.2)}

# energy of one 10x10 MVM read: every cell conducts for t_read at V_read*input
t_read_ns = 20
I_cells = LEVELS8.mean() * np.ones((10, 10))
res["T4_MVM_energy_J_per_op"] = float(100 * (WIDTH_UM * I_cells[0, 0]) * 0.5 * 0.5 * t_read_ns * 1e-9)   # avg input 0.5 -> 0.25 V
res["T4_MACs_per_J"] = 100 / res["T4_MVM_energy_J_per_op"]

# T5: refresh cost if device keeps the TCAD behaviour (s=1): refresh interval to keep 8 levels, energy per refresh
res["T5_refresh_interval_s_at_s1"] = res["T0_level_lifetime_s"]["1"]

json.dump(res, open(os.path.join(OUT, "results.json"), "w"), indent=1, default=float)

# ----------------------------------------------------------------- figures
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
BLUE, ORANGE, GRAY = "#2a78d6", "#eb6834", "#8a8f98"
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})

fig, ax = plt.subplots(figsize=(6.4, 4))
for lv in LEVELS8:
    t = np.logspace(-8, 3, 200)
    ax.plot(t, [drift(lv, x, 1) for x in t], color=BLUE, lw=1.2)
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlabel("time after write (s)"); ax.set_ylabel("read current (A/µm)")
ax.set_title("8 levels drift to one resting level (TCAD trap model)", loc="left", fontsize=10)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig1_level_drift.png"), dpi=170); plt.close(fig)

fig, ax = plt.subplots(figsize=(6.4, 4))
for s, c, ls in [(1, BLUE, "-"), (1e6, ORANGE, "-"), (1e12, GRAY, "--")]:
    ax.plot(delays, [max(storage_ser(d, s, 0.03), 1e-5) for d in delays], color=c, ls=ls, marker="o", ms=3, label=f"retention scale s={s:g}")
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlabel("wait before read (s)"); ax.set_ylabel("symbol error rate (3-bit, 100 cells)")
ax.set_title("Storage error vs wait time (1e-5 = none seen)", loc="left", fontsize=10); ax.legend(frameon=False)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig2_storage_error.png"), dpi=170); plt.close(fig)

if __name__ == "__main__":
    print(json.dumps(res, indent=1, default=float))
