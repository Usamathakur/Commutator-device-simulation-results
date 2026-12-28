"""Usage: python3 analyze_deck8.py <folder with CFC_E8_*.log> [process_spread=0.05]
1) ohmic test: I/V normalised to the 0.5 V value per written level (1.00 = ohmic).
2) variability: sensitivity of ln(I_read) to each parameter; spread = RSS of (sensitivity x assumed relative spread)."""
import sys, os, json, math
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
from analyze_multistate import windows, cur
man = json.load(open(os.path.join(here, 'manifest.json'))); folder = sys.argv[1]; spread = float(sys.argv[2]) if len(sys.argv) > 2 else 0.05
def val(k, vr):
    p = os.path.join(folder, f'CFC_E8_{k}.log')
    if not os.path.exists(p): return None
    r = [abs(cur(w, 'topx')) for w in windows(p, 1.5e-8) if abs(w[0].get('topx', 0) - vr) < 1e-3]
    return r[-1] if r else None
print('OHMIC TEST  (I/V normalised to the 0.5 V value; 1.00 = ohmic)')
for A in (1.2, 1.6, 2.0, 2.4):
    row = {m['Vr']: val(k, m['Vr']) for k, m in man.items() if m['kind'] == 'ohmic' and m['A'] == A}
    if row.get(0.5):
        print(f'  write {A} V: ' + ', '.join(f'{v:.1f}V: I={x:.3e} ratio {(x/v)/(row[0.5]/0.5):.2f}' for v, x in sorted(row.items()) if x))
print('\nVARIABILITY  (relative spread assumed for each process parameter = %.0f%%; trap level +-20 meV)' % (100 * spread))
for A in (1.6, 2.0):
    nom = next((val(k, 0.5) for k, m in man.items() if m['kind'] == 'var' and m['A'] == A and m['param'] == 'nom'), None)
    if not nom: continue
    tot = 0.0; print(f' write {A} V, nominal I = {nom:.3e} A/um')
    for par in ('dop5', 'dop4', 'ntrap', 'etrap'):
        pts = [(m['factor'], val(k, 0.5)) for k, m in man.items() if m['kind'] == 'var' and m['A'] == A and m['param'] == par]
        pts = sorted((f, x) for f, x in pts if x)
        if len(pts) < 2: continue
        (f1, x1), (f2, x2) = pts[0], pts[-1]
        if par == 'etrap': slope = (math.log(x2) - math.log(x1)) / (f2 - f1) * 0.02
        else: slope = (math.log(x2) - math.log(x1)) / (math.log(f2) - math.log(f1)) * spread
        tot += slope ** 2; print(f'   {par:6s}: I x{x1/nom:.2f} / x{x2/nom:.2f}  -> sigma(ln I) = {abs(slope):.3f}')
    print(f'   combined sigma(ln I) = {math.sqrt(tot):.3f}  (about {100*math.sqrt(tot):.0f}% of the cell current)')
