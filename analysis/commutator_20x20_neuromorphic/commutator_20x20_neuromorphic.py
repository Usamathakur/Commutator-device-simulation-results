#!/usr/bin/env python3
"""
20x20 Commutator crossbar: neuromorphic benchmarks driven by the TCAD numbers of this project.

TCAD-DERIVED (from your ATLAS logs, same tables as commutator_network_sim.py)       tag [TCAD]
  - 8 programmable read levels at 0.5 V (C1), uneven spacing; write-amplitude -> level (M2)
  - recovery of a written level toward the resting level I_EQ (R1)  -> drift model
  - SET / RESET / READ energy per um (earlier benchmark), device width 0.1 um [ASSUME]
LITERATURE ANCHORS (checked)                                                        tag [LIT]
  - Loihi 23.6 pJ per synaptic spike op (Davies et al., IEEE Micro 2018, Table 2)
  - TrueNorth 26 pJ per synaptic op (Rajendran et al., arXiv:1901.03690, Table I)
ASSUMPTIONS (flagged, swept where it matters)                                       tag [ASSUME]
  - I(V) is ohmic below 0.5 V (only 0.5 V was simulated). Amplitude-coded inputs rely on it.
  - reference column ideal; biases digital; wire resistance r_wire per segment
  - ADC/DAC energy = FOM*2^bits, FOM 30 fJ/step (Murmann-survey range 5-100 fJ swept in the report)
  - retention scale s: s=1 is the TCAD trap surrogate; s>1 is what a better trap MIGHT give (not claimed)
NOT A SPICE/LAYOUT SIMULATION. Device-to-device spread is injected as Gaussian noise on the stored level.
Run: python3 commutator_20x20_neuromorphic.py
"""
import os, json, math
import numpy as np
import scipy.sparse as sp, scipy.sparse.linalg as spla
from sklearn.datasets import load_digits
from sklearn.decomposition import PCA
from sklearn.model_selection import train_test_split

OUT = os.path.dirname(os.path.abspath(__file__))
rng0 = np.random.default_rng(2026)

# ------------------------------------------------------------------ TCAD tables [TCAD]
V_READ = 0.5; WIDTH = 0.1                       # V, um [width ASSUME]
I_EQ = 2.52e-7
R1_T = np.array([45e-9, 167e-9, 1.189e-6, 11.21e-6, 111.2e-6, 1.111e-3])
R1_I = np.array([1.51e-9, 1.56e-8, 2.26e-7, 2.46e-7, 2.52e-7, 2.52e-7])
LEV_NATIVE_A = np.array([3.7, 7.3, 10.4, 15.5, 61, 122, 161, 248]) * 1e-9   # A/um at 0.5 V (C1)
E_SET_J = 8.93e-13 * WIDTH; E_RESET_J = 4.9e-15 * WIDTH                      # J per device
T_READ = 20e-9                                  # s, read window used in TCAD
_logT, _logI = np.log10(R1_T), np.log10(R1_I)
def drift(I0, dt, s=1.0):
    I0 = np.clip(I0, R1_I[0], I_EQ)
    t_eff = 10 ** np.interp(np.log10(I0), _logI, _logT)
    return 10 ** np.interp(np.log10(t_eff + dt / s), _logT, _logI)

IMIN, IMAX = LEV_NATIVE_A.min(), LEV_NATIVE_A.max(); PTP = IMAX - IMIN
U_NATIVE = (LEV_NATIVE_A - IMIN) / PTP
DEVICES = {                                      # normalised levels, 0..1 (same as commutator_cim_benchmark.py)
    "SRAM digital (3-bit)": np.linspace(0, 1, 8),
    "RRAM (2-bit)": np.linspace(0, 1, 4),
    "FeFET (2-bit)": np.linspace(0, 1, 4),
    "FeFET (5-level)": np.linspace(0, 1, 5),
    "Commutator native (8 lv)": U_NATIVE,
    "Commutator calibrated (8 lv)": np.linspace(0, 1, 8),
}
NO_NOISE = {"SRAM digital (3-bit)"}

# ------------------------------------------------------------------ data
X, y = load_digits(return_X_y=True)
Xtr, Xte, ytr, yte = train_test_split(X / 16.0, y, test_size=0.4, random_state=1, stratify=y)
pca = PCA(20, random_state=0).fit(Xtr)
Ztr, Zte = pca.transform(Xtr), pca.transform(Xte)
lo, hi = Ztr.min(0), Ztr.max(0)
nrm = lambda Z: np.clip((Z - lo) / (hi - lo), 0, 1)
Ztr, Zte = nrm(Ztr), nrm(Zte)                     # 20 inputs in [0,1] -> 20 rows

# ------------------------------------------------------------------ hardware-aware training (numpy MLP 20-20-10)
def snap(W, levels, sigma, rng, noise=True, s=None):
    s = (np.max(np.abs(W)) + 1e-9) if s is None else s
    u = np.clip((W / s + 1) / 2, 0, 1)
    uq = levels[np.abs(u[..., None] - levels).argmin(-1)]
    if noise and sigma > 0: uq = np.clip(uq + sigma * rng.standard_normal(uq.shape), 0, 1)
    return (2 * uq - 1) * s, s, uq

def train(levels=None, sigma=0.0, seed=0, epochs=250, nh=20, init=None, lr=3e-3):
    rng = np.random.default_rng(seed)
    if init is None:
        P = dict(W1=rng.normal(0, .4, (20, nh)), b1=np.zeros(nh), W2=rng.normal(0, .4, (nh, 10)), b2=np.zeros(10))
    else: P = {k: v.copy() for k, v in init.items() if k in ("W1", "b1", "W2", "b2")}
    sc = (np.percentile(np.abs(P["W1"]), 99.5), np.percentile(np.abs(P["W2"]), 99.5)) if init is not None else (None, None)
    m = {k: np.zeros_like(v) for k, v in P.items()}; v2 = {k: np.zeros_like(v) for k, v in P.items()}; t = 0
    Y = np.eye(10)[ytr]
    for ep in range(epochs):
        idx = rng.permutation(len(Ztr))
        for b in range(0, len(idx), 64):
            ii = idx[b:b + 64]; x = Ztr[ii]
            if levels is None: W1q, W2q = P["W1"], P["W2"]
            else:
                W1q = snap(P["W1"], levels, sigma, rng, s=sc[0])[0]; W2q = snap(P["W2"], levels, sigma, rng, s=sc[1])[0]
            h = np.maximum(x @ W1q + P["b1"], 0); z = h @ W2q + P["b2"]
            p = np.exp(z - z.max(1, keepdims=True)); p /= p.sum(1, keepdims=True)
            dz = (p - Y[ii]) / len(ii); dh = (dz @ W2q.T) * (h > 0)
            G = dict(W2=h.T @ dz, b2=dz.sum(0), W1=x.T @ dh, b1=dh.sum(0))    # straight-through
            t += 1
            for k in P:
                m[k] = .9 * m[k] + .1 * G[k]; v2[k] = .999 * v2[k] + .001 * G[k] ** 2
                P[k] -= lr * (m[k] / (1 - .9 ** t)) / (np.sqrt(v2[k] / (1 - .999 ** t)) + 1e-8)
            if levels is not None:
                P["W1"] = np.clip(P["W1"], -sc[0], sc[0]); P["W2"] = np.clip(P["W2"], -sc[1], sc[1])
    P["s1"], P["s2"] = sc
    return P

def acc_digital(P, Z, ylab, levels, sigma, rng, trials=8):
    if levels is None:
        h = np.maximum(Z @ P["W1"] + P["b1"], 0); return float(((h @ P["W2"] + P["b2"]).argmax(1) == ylab).mean()), 0.0
    a = []
    for _ in range(trials):
        W1q = snap(P["W1"], levels, sigma, rng, s=P["s1"])[0]; W2q = snap(P["W2"], levels, sigma, rng, s=P["s2"])[0]
        h = np.maximum(Z @ W1q + P["b1"], 0); a.append(((h @ W2q + P["b2"]).argmax(1) == ylab).mean())
    return float(np.mean(a)), float(np.std(a))

# ------------------------------------------------------------------ physical crossbar (IR drop) [ASSUME wire R]
def network_solver(G, r):
    N, M = G.shape; g = 1.0 / r; n = N * M
    R = lambda i, j: i * M + j; C = lambda i, j: n + i * M + j
    rows, cols, vals = [], [], []
    def add(a, b, gv):
        rows.extend([a, b, a, b]); cols.extend([a, b, b, a]); vals.extend([gv, gv, -gv, -gv])
    for i in range(N):
        for j in range(M):
            add(R(i, j), C(i, j), G[i, j])
            if j < M - 1: add(R(i, j), R(i, j + 1), g)
            if i < N - 1: add(C(i, j), C(i + 1, j), g)
    for i in range(N): rows.append(R(i, 0)); cols.append(R(i, 0)); vals.append(g)
    for j in range(M): rows.append(C(N - 1, j)); cols.append(C(N - 1, j)); vals.append(g)
    A = sp.coo_matrix((vals, (rows, cols)), shape=(2 * n, 2 * n)).tocsc()
    return spla.splu(A), g, N, M, n

def mvm_phys(Icell, Iref, x, s, r_wire, adc_bits, fs):
    """Icell A/um (N x M), x in [0,1] (B x N). Returns y in weight domain (B x M)."""
    G = Icell * WIDTH / V_READ; Gref = Iref * WIDTH / V_READ; V = V_READ * x
    if r_wire > 0:
        lu, g, N, M, n = network_solver(G, r_wire)
        rhs = np.zeros((2 * n, len(V)))
        for i in range(N): rhs[i * M] = g * V[:, i]
        sol = lu.solve(rhs); Iout = (g * sol[n + (N - 1) * M: n + N * M]).T
    else:
        Iout = V @ G
    delta = Iout - Gref * V.sum(1, keepdims=True)
    if adc_bits:
        lv = 2 ** (adc_bits - 1) - 1; delta = np.clip(np.round(delta / fs * lv), -lv, lv) * fs / lv
    return delta / WIDTH * (2 * s / PTP)

def program(W, u_levels, sigma, rng, scale):
    """Weights -> physical cell currents (A/um)."""
    _, s, uq = snap(W, u_levels, sigma, rng, s=scale)
    return IMIN + uq * PTP, s

def acc_phys(P, Z, ylab, u_levels, sigma, rng, r_wire=10.0, adc_bits=8, dt=None, sret=1.0, trials=4):
    out = []
    for _ in range(trials):
        I1, s1 = program(P["W1"], u_levels, sigma, rng, P["s1"]); I2, s2 = program(P["W2"], u_levels, sigma, rng, P["s2"])
        Iref = IMIN + 0.5 * PTP
        if dt is not None:                         # reference column is the same device -> drifts too
            I1, I2, Iref = drift(I1, dt, sret), drift(I2, dt, sret), float(drift(np.array(Iref), dt, sret))
        # ADC full scale from ideal programmed weights on the train set (calibration)
        y1 = mvm_phys(I1, Iref, Z, s1, r_wire, adc_bits, fs=max(np.abs(Ztr @ (I1 - Iref) * WIDTH).max(), 1e-30))
        h = np.maximum(y1 + P["b1"], 0); hmax = max(np.maximum(Ztr @ snap(P["W1"], u_levels, 0, rng, False, s=P["s1"])[0] + P["b1"], 0).max(), 1e-9)
        x2 = np.clip(h / hmax, 0, 1)
        h_tr = np.clip(np.maximum(Ztr @ snap(P["W1"], u_levels, 0, rng, False, s=P["s1"])[0] + P["b1"], 0) / hmax, 0, 1)
        y2 = mvm_phys(I2, Iref, x2, s2, r_wire, adc_bits, fs=max(np.abs(h_tr @ (I2 - Iref) * WIDTH).max(), 1e-30)) * hmax
        out.append(((y2 + P["b2"]).argmax(1) == ylab).mean())
    return float(np.mean(out)), float(np.std(out))

# ------------------------------------------------------------------ Hopfield (20 neurons = 20x20 array)
def hopfield(u_levels, sigma, Pn, trials, rng, phys=False, r_wire=10.0):
    ok = 0
    for _ in range(trials):
        xi = rng.choice([-1, 1], (Pn, 20)); W = (xi.T @ xi) / 20.0; np.fill_diagonal(W, 0)
        if u_levels is None: Wq = W
        else:
            _, s, uq = snap(W, u_levels, sigma, rng); Wq = (2 * uq - 1) * s; np.fill_diagonal(Wq, 0)
        if phys: Icell, s_ = program(W, u_levels, sigma, rng, None); np.fill_diagonal(Icell, IMIN + 0.5 * PTP)
        k = rng.integers(Pn); st = xi[k].copy(); flip = rng.choice(20, 2, replace=False); st[flip] *= -1
        for _it in range(10):
            if phys:
                a = ((st + 1) / 2)[None, :]; one = np.ones((1, 20))
                yv = 2 * mvm_phys(Icell, IMIN + .5 * PTP, a, s_, r_wire, 0, 1)[0] - mvm_phys(Icell, IMIN + .5 * PTP, one, s_, r_wire, 0, 1)[0]
            else: yv = Wq @ st
            new = np.where(yv >= 0, 1, -1)
            if (new == st).all(): break
            st = new
        ok += int((st == xi[k]).all())
    return ok / trials

# ------------------------------------------------------------------ SNN (rate coded IF, 20-20-10)
def snn(P, u_levels, sigma, rng, Z, ylab, T=100, sret=None, tstep=30e-9, n=200):
    I1, s1 = program(P["W1"], u_levels, sigma, rng, P["s1"]); I2, s2 = program(P["W2"], u_levels, sigma, rng, P["s2"])
    Iref = IMIN + .5 * PTP
    h_tr = np.maximum(Ztr @ P["W1"] + P["b1"], 0); lam1 = h_tr.max(); lam2 = np.abs(h_tr @ P["W2"] + P["b2"]).max()
    Zs, ys = Z[:n], ylab[:n]
    v1 = np.zeros((len(Zs), 20)); v2 = np.zeros((len(Zs), 10)); sops = 0.0; e_cell = 0.0; hits = 0
    for t in range(T):
        if sret is None: A1, A2, Ir = I1, I2, Iref
        else: dt = t * tstep; A1, A2, Ir = drift(I1, dt, sret), drift(I2, dt, sret), float(drift(np.array(Iref), dt, sret))
        W1h = (A1 - Ir) * 2 * s1 / PTP; W2h = (A2 - Ir) * 2 * s2 / PTP
        sin = (rng.random(Zs.shape) < Zs).astype(float)
        v1 += (sin @ W1h + P["b1"]) / lam1
        sh = (v1 >= 1).astype(float); v1 -= sh
        v2 += (sh @ W2h) * lam1 / lam2 + P["b2"] / lam2
        sops += sin.sum() * 20 + sh.sum() * 10
        # physical energy: each spike drives its row at 0.5 V for one pulse through all its cells (+ reference column)
        e_cell += (sin @ (A1.sum(1) + Ir)).sum() * WIDTH * V_READ * 20e-9 + (sh @ (A2.sum(1) + Ir)).sum() * WIDTH * V_READ * 20e-9
    acc = float((v2.argmax(1) == ys).mean())
    return acc, sops / len(Zs), e_cell / len(Zs)

# ------------------------------------------------------------------ run everything
def main():
    res = {"notes": "see header; every parameter tagged TCAD / LIT / ASSUME"}
    rng = np.random.default_rng(5)
    P_float = train(None); a_f, _ = acc_digital(P_float, Zte, yte, None, 0, rng)
    res["float_baseline_acc"] = a_f
    print("float 20-20-10 MLP accuracy", round(a_f, 4))

    # B1: accuracy vs write/spread noise, hardware-aware training per device
    NOM = 0.025                                 # nominal spread = 2.5% of the level range [ASSUME]
    sig = [0.0, 0.01, 0.025, 0.05, 0.10, 0.15]
    res["B1_acc_vs_sigma"] = {}; nets = {}
    for name, lv in DEVICES.items():
        res["B1_acc_vs_sigma"][name] = []
        for sg in sig:
            sg_eff = 0.0 if name in NO_NOISE else sg
            ms = []
            for sd_ in (1, 2, 3):                      # 3 independent trainings: single-seed QAT varies by several points
                P = train(lv, sg_eff, seed=sd_, epochs=120, init=P_float, lr=1e-3)
                if sd_ == 1: nets[(name, sg)] = P
                ms.append(acc_digital(P, Zte, yte, lv, sg_eff, rng)[0])
            res["B1_acc_vs_sigma"][name].append((sg, float(np.mean(ms)), float(np.std(ms))))
        print(name, [round(v[1], 3) for v in res["B1_acc_vs_sigma"][name]])

    # B2: physical Commutator array (IR drop + 8-bit ADC), levels native and calibrated, sigma = 2.5% (NOM)
    res["B2_phys"] = {}
    for name in ("Commutator native (8 lv)", "Commutator calibrated (8 lv)"):
        lv = DEVICES[name]; P = nets[(name, NOM)]
        row = {}
        row["digital, no IR, no ADC"] = acc_digital(P, Zte, yte, lv, NOM, rng)[0]
        for r in (1.0, 10.0, 100.0, 1000.0, 10000.0):
            row[f"phys r_wire={r:g} ohm, ADC 8b"] = acc_phys(P, Zte, yte, lv, NOM, rng, r_wire=r, adc_bits=8)[0]
        for b in (4, 5, 6, 8):
            row[f"phys r_wire=10, ADC {b}b"] = acc_phys(P, Zte, yte, lv, NOM, rng, r_wire=10.0, adc_bits=b)[0]
        res["B2_phys"][name] = row; print(name, {k: round(v, 3) for k, v in row.items()})

    # B3: drift after programming (TCAD recovery curve), calibrated levels, sigma = 5%
    dts = np.logspace(-8.5, -3, 12); res["B3_dt_s"] = list(dts); res["B3_drift"] = {}
    Pc = nets[("Commutator calibrated (8 lv)", NOM)]; lvc = DEVICES["Commutator calibrated (8 lv)"]
    for sret in (1.0, 1e2, 1e4, 1e6):
        res["B3_drift"][str(sret)] = [acc_phys(Pc, Zte, yte, lvc, NOM, np.random.default_rng(123), r_wire=10.0, adc_bits=8, dt=d, sret=sret, trials=6)[0] for d in dts]
        print("drift s=", sret, [round(v, 2) for v in res["B3_drift"][str(sret)]])
    base_c = acc_phys(Pc, Zte, yte, lvc, NOM, np.random.default_rng(123), r_wire=10.0, adc_bits=8, dt=1e-10, sret=1e6, trials=6)[0]; res["B3_base"] = base_c
    t_ret = {}
    for sret, curve in res["B3_drift"].items():
        last = None
        for d, a in zip(dts, curve):
            if a < base_c - 0.03: break
            last = d
        t_ret[sret] = last if last is not None else 0.0
        if last == dts[-1]: t_ret[sret] = float(dts[-1])      # never failed inside the tested window (>= 1 ms)
    res["B3_retention_s_for_-3pt"] = t_ret; print("usable retention (accuracy within 3 pts, window limit 1 ms):", t_ret)

    # B4: energy per inference (tile 20x20 + 20x10), incl. refresh
    FOM = 30e-15; adc_e = lambda b: FOM * 2 ** b
    ncell = 20 * 20 + 20 * 10 + 40            # incl. reference column per layer
    e_refresh_tile = ncell * (E_SET_J + E_RESET_J)    # single set pulse per level, no verify [ASSUME]
    P = nets[("Commutator calibrated (8 lv)", NOM)]
    I1, s1 = program(P["W1"], lvc, NOM, rng, P["s1"]); I2, s2 = program(P["W2"], lvc, NOM, rng, P["s2"])
    h = np.clip(np.maximum(Zte @ snap(P["W1"], lvc, 0, rng, False, s=P["s1"])[0] + P["b1"], 0) / max(1e-9, np.maximum(Ztr @ P["W1"] + P["b1"], 0).max()), 0, 1)
    Iref = IMIN + .5 * PTP
    e_cells = (((V_READ * Zte) ** 2 @ (I1 + 0) * WIDTH / V_READ).sum(1).mean() + ((V_READ * h) ** 2 @ (I2 + 0) * WIDTH / V_READ).sum(1).mean()
               + (((V_READ * Zte) ** 2).sum(1).mean() + ((V_READ * h) ** 2).sum(1).mean()) * Iref * WIDTH / V_READ) * T_READ
    res["B4"] = {"E_cells_J": float(e_cells), "E_refresh_tile_J": float(e_refresh_tile), "ncell": ncell}
    t_inf = 2 * (T_READ + 10e-9)
    res["B4"]["t_inf_s"] = t_inf; res["B4"]["by_retention"] = {}
    for bits in (4, 6, 8):
        e_adc = 30 * adc_e(bits); e_dac = 40 * adc_e(bits)
        for sret, tr in t_ret.items():
            T_ref = max(tr, t_inf)                  # refresh no less than once per inference
            e_ref = e_refresh_tile * (t_inf / T_ref)
            tot = e_cells + e_adc + e_dac + e_ref
            res["B4"]["by_retention"][f"ADC/DAC {bits}b, s={sret}"] = dict(cells=e_cells, adc=e_adc, dac=e_dac, refresh=e_ref, total=tot, per_MAC_fJ=tot / 600 * 1e15)
    # reprogram-whole-tile energy for other device classes (assumed literature-class values from imc_arch_benchmark)
    res["B4"]["tile_program_energy_J"] = {
        "Commutator (TCAD SET+RESET, 1 pulse)": ncell * (E_SET_J + E_RESET_J),
        "FeFET (5 fJ x5 verify x2 diff, class value)": ncell * 5e-15 * 5 * 2,
        "RRAM (1 pJ x10 verify x2 diff, class value)": ncell * 1e-12 * 10 * 2,
        "PCM (15 pJ x5 verify x2 diff, class value)": ncell * 15e-12 * 5 * 2}
    print("energy/inf:", {k: (round(v['total'] * 1e12, 1), 'pJ') for k, v in list(res["B4"]["by_retention"].items())[:4]})

    # B5: Hopfield associative memory (20 neurons)
    res["B5_hopfield"] = {}
    for name in ("RRAM (2-bit)", "FeFET (5-level)", "SRAM digital (3-bit)", "Commutator native (8 lv)", "Commutator calibrated (8 lv)"):
        res["B5_hopfield"][name] = [hopfield(DEVICES[name], 0 if name in NO_NOISE else NOM, Pn, 150, rng) for Pn in range(1, 7)]
    res["B5_hopfield"]["float weights"] = [hopfield(None, 0, Pn, 150, rng) for Pn in range(1, 7)]
    res["B5_hopfield"]["Commutator calibrated, PHYSICAL (r=10, no ADC)"] = [hopfield(DEVICES["Commutator calibrated (8 lv)"], NOM, Pn, 60, rng, phys=True) for Pn in range(1, 7)]
    for k, v in res["B5_hopfield"].items(): print("Hopfield", k, [round(x, 2) for x in v])

    # B6: spiking network
    res["B6_snn"] = {}
    for name in ("Commutator calibrated (8 lv)", "Commutator native (8 lv)"):
        a, sops, ec = snn(nets[(name, NOM)], DEVICES[name], NOM, rng, Zte, yte)
        res["B6_snn"][name] = dict(acc=a, SOPs_per_inference=sops, array_energy_J=ec, energy_per_SOP_J=ec / sops,
                                   Loihi_equiv_J=sops * 23.6e-12, TrueNorth_equiv_J=sops * 26e-12)
    for sret in (1.0, 1e3, 1e6):
        a, sops, ec = snn(nets[("Commutator calibrated (8 lv)", NOM)], lvc, NOM, rng, Zte, yte, sret=sret)
        res["B6_snn"][f"calibrated, drifting, s={sret:g}"] = dict(acc=a, SOPs_per_inference=sops, array_energy_J=ec)
    res["B6_snn"]["runtime_s"] = 100 * 30e-9
    for k, v in res["B6_snn"].items(): print("SNN", k, v if not isinstance(v, dict) else {a: float(f"{b:.3g}") for a, b in v.items()})
    json.dump(res, open(os.path.join(OUT, "results_20x20.json"), "w"), indent=1, default=float)
    return res

if __name__ == "__main__":
    main()
