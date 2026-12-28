#!/usr/bin/env python3
"""
Vacancy-trap occupancy model for the Commutator filament (rate equation, tied to the TCAD surrogate).

Physics (your description): tunnelled electrons fill oxygen-vacancy traps (filament). With NO field on the drain,
an electron can only leave by thermal emission over the trap depth Et. A drain field lowers that barrier
(Poole-Frenkel) and sweeps the electron away.
    df/dt = c_n (1-f) - e_n f ,   e_n = nu * exp(-(Et - dPF)/kT) ,   nu = sigma * v_th * Nc
    dPF = sqrt(q E / (pi eps0 eps_r))        (E = drain field)
TCAD CHECK: Et=0.40 eV, sigma=1e-14, 300 K reproduces the ~1 us recovery seen in R1 (the ATLAS trap).
State is "kept" until occupancy has moved by DF (=6%): that is the change that moves a read current by one
30%-spaced level (d ln I = 0.26, ln(I_eq/I_full)=4.2 from the TCAD levels).
ASSUMPTIONS (swept, not claimed): Et, sigma, eps_r, drain distance. Not modelled: re-trapping, trap-assisted tunnelling,
vacancy (ion) motion, Joule heating. Run: python3 commutator_vacancy_trap_model.py [outdir]
"""
import sys, os, json
import numpy as np
OUT = sys.argv[1] if len(sys.argv) > 1 else "vacancy_results"; os.makedirs(OUT, exist_ok=True)
q, kB, eps0 = 1.602e-19, 8.617e-5, 8.854e-12
Nc, vth = 2.8e25, 2.0e5            # m^-3, m/s  (2.8e19 cm^-3, 2e7 cm/s)  -- same as the earlier tau estimate
DF = 0.26 / 4.2                    # tolerated occupancy change
YEAR = 3.15e7

def nu(sig_cm2): return sig_cm2 * 1e-4 * vth * Nc
def e_n(Et, T, sig, dPF=0.0): return nu(sig) * np.exp(-(Et - dPF) / (kB * T))
def t_keep(Et, T, sig, dPF=0.0): return -np.log(1 - DF) / e_n(Et, T, sig, dPF)
def dpf(E_Vm, epsr): return np.sqrt(q * E_Vm / (np.pi * eps0 * epsr))   # eV
def Et_needed(t, T, sig): return kB * T * np.log(nu(sig) * (-np.log(1 - DF)) / (1.0 / t) / 1.0) if False else kB * T * np.log(nu(sig) * (-np.log(1 - DF)) * t)

res = {}
res["tcad_check_tau_emit_us"] = 1e6 / e_n(0.40, 300, 1e-14)
Ets = [0.40, 0.56, 0.8, 1.0, 1.2, 1.4, 1.6, 1.8]
res["time_state_kept_s"] = {f"Et={E}": {f"{T}K": t_keep(E, T, 1e-14) for T in (300, 358)} for E in Ets}
res["Et_needed_for_10yr_eV"] = {f"sigma={s:g},T={T}K": Et_needed(10 * YEAR, T, s) for s in (1e-14, 1e-16, 1e-18) for T in (300, 358)}
res["Et_needed_for_1s_eV"] = {f"T={T}K": Et_needed(1.0, T, 1e-14) for T in (300, 358)}
# drain pull: how much does a drain field speed emission (Poole-Frenkel only)
res["PF_speedup"] = {}
for L_nm in (100, 20, 5, 2):
    for V in (0.5, 1.0, 2.0):
        E = V / (L_nm * 1e-9)
        d = dpf(E, 11.7)
        res["PF_speedup"][f"L={L_nm}nm,V={V}V"] = dict(E_MVcm=E / 1e8, dPF_eV=float(d), speedup=float(np.exp(d / (kB * 300))))
# field needed for a given barrier lowering (eps_r 11.7 and 25)
res["field_for_dPF_MVcm"] = {f"dPF={d}eV,epsr={er}": d ** 2 * np.pi * eps0 * er / q / 1e8 for d in (0.2, 0.5, 1.0) for er in (11.7, 25)}
json.dump(res, open(os.path.join(OUT, "results.json"), "w"), indent=1, default=float)

import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
E = np.linspace(0.3, 2.0, 200)
fig, ax = plt.subplots(figsize=(6.4, 4))
ax.plot(E, [t_keep(e, 300, 1e-14) for e in E], color="#2a78d6", label="300 K")
ax.plot(E, [t_keep(e, 358, 1e-14) for e in E], color="#eb6834", label="85 °C")
for t, lab in [(1e-6, "1 µs"), (1, "1 s"), (10 * YEAR, "10 years")]:
    ax.axhline(t, color="#8a8f98", lw=0.7, ls=":"); ax.text(0.31, t * 1.5, lab, fontsize=8, color="#555")
ax.axvline(0.40, color="k", lw=0.7); ax.text(0.41, 1e18, "ATLAS trap", fontsize=8)
ax.set_yscale("log"); ax.set_xlabel("trap depth Et (eV)"); ax.set_ylabel("time the state is kept (s)")
ax.set_title("Zero drain voltage: only heat can empty the filament", loc="left", fontsize=10); ax.legend(frameon=False)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig_retention_vs_trap_depth.png"), dpi=170)
if __name__ == "__main__": print(json.dumps(res, indent=1, default=float))
