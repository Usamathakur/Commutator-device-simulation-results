"""Usage: python3 analyze_rewrite6.py <folder with CFC_E6_*.log>   (manifest.json + analyze_multistate.py next to this file)
Prints every read with its label, and for each block the ratio to the reference 'after RESET' read."""
import sys, os, re, json
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
from analyze_multistate import windows, cur
man = json.load(open(os.path.join(here, 'manifest.json')))
def reads(p):
    return [cur(w, 'topx') for w in windows(p, 1.5e-8) if abs(w[0].get('topx', 0) - 0.5) < 1e-3]
folder = sys.argv[1]
for k, labels in man.items():
    p = os.path.join(folder, f'CFC_E6_{k}.log')
    if not os.path.exists(p): print(f'\n{k}: no log yet'); continue
    v = reads(p); print(f'\n{k}: {len(v)}/{len(labels)} reads' + ('  (run incomplete)' if len(v) < len(labels) else ''))
    ref = next((abs(x) for l, x in zip(labels, v) if 'after RESET' in l), None)
    for l, x in zip(labels, v):
        sign = '(-)' if x < 0 else '   '
        print(f'  {l:42s} {sign}{abs(x):.3e}' + (f'   x{abs(x)/ref:.2f} vs after-RESET' if ref else ''))
print('\nNOTE: reads below ~1e-9 A have flipped sign in deck 5; treat the sign column as a displacement-current warning.')
