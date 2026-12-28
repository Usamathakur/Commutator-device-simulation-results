"""Usage: python3 analyze_pin7.py <folder with CFC_E7_*.log>   (manifest.json + analyze_multistate.py next to this file)
Prints every read with its label, and for each block the ratio to the reference 'after RESET' read."""
import sys, os, re, json
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
from analyze_multistate import windows, cur
man = json.load(open(os.path.join(here, 'manifest.json')))
def reads(p):
    return [cur(w, 'topx') for w in windows(p, 1.5e-8) if abs(w[0].get('topx', 0) - 0.5) < 1e-3]
folder = sys.argv[1]
for k, labels in man.items():
    p = os.path.join(folder, f'CFC_E7_{k}.log')
    if not os.path.exists(p): print(f'\n{k}: no log yet'); continue
    v = reads(p); print(f'\n{k}: {len(v)}/{len(labels)} reads' + ('  (run incomplete)' if len(v) < len(labels) else ''))
    ref = next((abs(x) for l, x in zip(labels, v) if 'after RESET' in l), None)
    for l, x in zip(labels, v):
        sign = '(-)' if x < 0 else '   '
        print(f'  {l:42s} {sign}{abs(x):.3e}' + (f'   x{abs(x)/ref:.2f} vs after-RESET' if ref else ''))
print('\nNOTE: reads below ~1e-9 A have flipped sign in deck 5; treat the sign column as a displacement-current warning.')
# convergence check Q0 (4x finer) vs Q1 (standard steps), first 8 reads
def _r(k):
    p = os.path.join(folder, f'CFC_E7_{k}.log'); return reads(p) if os.path.exists(p) else None
a, b = _r('Q0'), _r('Q1')
if a and b:
    print('\nCONVERGENCE Q0 (fine) vs Q1 (standard):', ', '.join(f'{x:.2e}/{y:.2e} ({100*(x/y-1):+.1f}%)' for x, y in zip(a, b[:len(a)])))
