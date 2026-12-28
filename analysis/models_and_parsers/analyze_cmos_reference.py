#!/usr/bin/env python3
"""Extract the same comparison-table metrics from the NMOS reference logs and
print a side-by-side table against the Commutator values (all per um width).

Usage:  python3 -I analyze_cmos_reference.py  <folder with REF_N_*.log>
Definitions are identical to those used for the Commutator logs:
  settling  = last time outside +-10% of the final value
  delay     = first sustained 50% crossing of the output change after the step
  C         = integral of (I - I_final) dt over a voltage step / step size,
              bounds = trapezoid (lower) and + first unlogged interval (upper)
  energy    = trapezoid integral of sum(V*I) dt, first logged point dropped
"""
import sys, os, re, math

def load(path):
    names, rows = [], []
    for line in open(path, errors="ignore"):
        if line.startswith("f "):
            names = [n.lower() for n in re.findall(r'"([^"]+)"', line)]
        elif line.startswith("d "):
            rows.append([float(x) for x in line.split()[1:]])
    n = len(names)
    timed = bool(rows) and len(rows[0]) == 1 + 3 * n
    off = 1 if timed else 0
    col = {nm: (off + 3 * k, off + 3 * k + 2) for k, nm in enumerate(names)}   # (V col, I col)
    return rows, col, timed

def dc_metrics(folder):
    out = {}
    def curve(fn):
        rows, col, _ = load(os.path.join(folder, fn))
        vg = [r[col["gate"][0]] for r in rows]
        idd = [abs(r[col["drain"][1]]) for r in rows]
        return vg, idd
    vg, idl = curve("REF_N_IDVG_LIN005.log")
    # Vth: linear extrapolation at max gm, Vd = 0.05 V
    gm = [(idl[i + 1] - idl[i]) / (vg[i + 1] - vg[i]) for i in range(len(vg) - 1)]
    k = max(range(len(gm)), key=lambda i: gm[i])
    vmid = 0.5 * (vg[k] + vg[k + 1]); imid = 0.5 * (idl[k] + idl[k + 1])
    out["Vth_V"] = vmid - imid / gm[k] - 0.05 / 2
    best = None
    for i in range(len(vg) - 1):
        if idl[i] > 1e-13 and idl[i + 1] > idl[i] and vg[i + 1] <= out["Vth_V"]:
            s = (vg[i + 1] - vg[i]) * 1000 / (math.log10(idl[i + 1]) - math.log10(idl[i]))
            best = s if best is None else min(best, s)
    out["SS_mV_dec"] = best
    for nm, tag in (("SAT050", "0.5V"), ("SAT100", "1.0V")):
        vg2, i2 = curve(f"REF_N_IDVG_{nm}.log")
        ion = i2[min(range(len(vg2)), key=lambda j: abs(vg2[j] - 1.0))]
        ioff = i2[min(range(len(vg2)), key=lambda j: abs(vg2[j] - 0.0))]
        out[f"Ion_{tag}"] = ion; out[f"Ioff_{tag}"] = ioff
        out[f"ratio_{tag}"] = ion / ioff if ioff else float("inf")
    return out

def trapz(T, Y):
    return sum(0.5 * (Y[i] + Y[i + 1]) * (T[i + 1] - T[i]) for i in range(len(T) - 1))

def step_metrics(folder):
    rows, col, timed = load(os.path.join(folder, "REF_N_TR_GATE_STEP.log"))
    res = {}
    def window(t0, t1):
        return [r for r in rows if t0 < r[0] <= t1][1:]       # drop first (artifact) point
    for nm, (t0, t1) in (("rise", (0.0, 2e-9)), ("fall", (2e-9, 4e-9))):
        w = window(t0, t1)
        T = [r[0] - t0 for r in w]
        Id = [abs(r[col["drain"][1]]) for r in w]
        start = Id[0]; fin = Id[-1]
        mid = start + 0.5 * (fin - start)
        d = None
        for i in range(1, len(Id)):
            if (Id[i - 1] - mid) * (Id[i] - mid) <= 0 and Id[i] != Id[i - 1]:
                d = T[i]
        st = None
        for i in range(len(Id)):
            if abs(Id[i] - fin) > 0.10 * abs(fin - start): st = T[i]
        res[f"{nm}_delay_s"] = d; res[f"{nm}_settle_s"] = st
        E = 0.0; Eg = 0.0
        P = [sum(r[col[n][0]] * r[col[n][1]] for n in col) for r in w]
        Pg = [r[col["gate"][0]] * r[col["gate"][1]] for r in w]
        res[f"E_{nm}_J"] = trapz([r[0] for r in w], P)
        res[f"Egate_{nm}_J"] = trapz([r[0] for r in w], Pg)
    res["E_cycle_J"] = res["E_rise_J"] + res["E_fall_J"]
    return res

def cap(folder, fn, term, steps):
    rows, col, _ = load(os.path.join(folder, fn))
    out = []
    for k, (v0, v1) in enumerate(steps):
        t0 = k * 1e-9
        w = [r for r in rows if t0 < r[0] <= t0 + 1e-9]
        T = [r[0] for r in w]; I = [r[col[term][1]] for r in w]
        Iinf = I[-1]
        lo = sum(0.5 * ((I[i] - Iinf) + (I[i + 1] - Iinf)) * (T[i + 1] - T[i]) for i in range(len(T) - 1))
        up = lo + (I[0] - Iinf) * (T[0] - t0)
        out.append((v0, v1, abs(lo) / abs(v1 - v0), abs(up) / abs(v1 - v0)))
    return out

def bv(folder):
    rows, col, _ = load(os.path.join(folder, "REF_N_BV.log"))
    last = rows[-1][col["drain"][0]]
    for r in rows:
        if abs(r[col["drain"][1]]) > 1e-6:       # 1 uA/um criterion
            return f"{r[col['drain'][0]]:.1f} V (I_D > 1 uA/um)"
    return f"> {last:.1f} V (no 1 uA/um crossing)"

def fmt(x, unit=""):
    return "n/a" if x is None else f"{x:.3g}{unit}"

if __name__ == "__main__":
    folder = sys.argv[1] if len(sys.argv) > 1 else "."
    dc = dc_metrics(folder); st = step_metrics(folder)
    cg = cap(folder, "REF_N_TC_GATE.log", "gate", [(0, .25), (.25, .5), (.5, .75)])
    cd = cap(folder, "REF_N_TC_DRAIN.log", "drain", [(0, .25), (.25, .5)])
    try: bvs = bv(folder)
    except Exception as e: bvs = f"not available ({e.__class__.__name__})"
    print("NMOS reference (simulated, per um width)")
    print(f"Vth {dc['Vth_V']:.3f} V | SS {fmt(dc['SS_mV_dec'])} mV/dec")
    for t in ("0.5V", "1.0V"):
        print(f"Vd={t}: Ion {dc['Ion_'+t]:.3e}  Ioff {dc['Ioff_'+t]:.3e}  ratio {dc['ratio_'+t]:.3e}")
    print({k: fmt(v) for k, v in st.items()})
    print("C_gate (lo, up) F/um:", [(a, b, f"{lo:.2e}", f"{up:.2e}") for a, b, lo, up in cg])
    print("C_drain (lo, up) F/um:", [(a, b, f"{lo:.2e}", f"{up:.2e}") for a, b, lo, up in cd])
    print("Breakdown:", bvs)
    print("\n| Metric | Commutator (sim) | NMOS (sim) |\n| --- | --- | --- |")
    rows = [
     ("Read/on current, 0.5 V", "2.25e-7 A/um (HIGH, 20 ns)", f"{dc['Ion_0.5V']:.2e} A/um (Vg=1 V)"),
     ("Off current, 0.5 V", "6.4e-11 A/um (RESET, 20 ns)", f"{dc['Ioff_0.5V']:.2e} A/um (Vg=0)"),
     ("Ion/Ioff, 0.5 V", "3.5e3 (time-dependent)", f"{dc['ratio_0.5V']:.2e}"),
     ("Switching slope", "~280 mV/dec at 0.5 V (best ~117)", f"{fmt(dc['SS_mV_dec'])} mV/dec"),
     ("Standby leakage", "6.6e-9 A/um (0.1 V, 1 ms)", f"{dc['Ioff_1.0V']:.2e} A/um (Vd=1 V, Vg=0)"),
     ("Settling, rise", "0.19 ns (READ out)", f"{fmt(st['rise_settle_s'])} s"),
     ("Delay, 50%", "<~25 ps", f"{fmt(st['rise_delay_s'])} s"),
     ("Fall, settling", "~2 ps (+ us relaxation)", f"{fmt(st['fall_settle_s'])} s"),
     ("Capacitance (low bias)", "4e-17 to 1e-16 F/um", f"gate {cg[0][2]:.1e}-{cg[0][3]:.1e} F/um"),
     ("Switching energy / cycle", "E_RESET 1.2e-14 J/um (1 ns pulse)", f"{st['E_cycle_J']:.2e} J/um (rise+fall)"),
     ("Breakdown", "> 8 V (no breakdown)", bvs),
    ]
    for r in rows: print("| " + " | ".join(r) + " |")
