"""Usage: python3 analyze_endurance.py <folder with CFC_E5_*.log> [width_um=0.1]
Reads each log, takes the end-of-pulse topX current of every 0.5 V read (>=15 ns), and reports:
 A0*: fine-vs-coarse and continuous-vs-save/load agreement (must be <~2%)
 A1/A2/A3: per-cycle HIGH (after SET) and LOW (after RESET) read, window ratio, drift per decade of cycles,
           and the retention probe after cycling
 E*/T*: the ordered read sequence (low, after erase, after 2nd SET, then holds)
"""
import sys, os, re, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from analyze_multistate import windows, cur
def reads(path):
    out = []
    for w in windows(path, 1.5e-8):
        if abs(w[0].get('topx', 0) - 0.5) < 1e-3: out.append(abs(cur(w, 'topx')))
    return out
def main(folder):
    logs = {re.search(r'CFC_E5_(.+)\.log$', f).group(1): os.path.join(folder, f)
            for f in sorted(os.listdir(folder)) if re.match(r'CFC_E5_.+\.log$', f)}
    R = {k: reads(p) for k, p in logs.items()}
    for k, v in R.items(): print(f'{k}: {len(v)} reads')
    def cmp(a, b, ia=None, ib=None):
        x, y = R.get(a), R.get(b)
        if not x or not y: return
        ia = ia if ia is not None else range(len(x)); ib = ib if ib is not None else range(len(y))
        print(f'  {a} vs {b}: ' + ', '.join(f'{x[i]:.3e}/{y[j]:.3e} ({100*(x[i]/y[j]-1):+.1f}%)' for i, j in zip(ia, ib)))
    print('\nCHECK 1 (step size): A0F vs A0C'); cmp('A0F', 'A0C')
    print('CHECK 2 (save/load): A0K cycle 2 vs A0S2'); cmp('A0K', 'A0S2', [2, 3], [0, 1])
    for k in sorted(R):
        if k[:2] in ('A1', 'A2') or k.startswith('A3'):
            v = R[k]; n = (len(v) - 4) // 2 if k[:2] != 'A3' else len(v) // 2
            hi = v[0:2 * n:2]; lo = v[1:2 * n:2]
            print(f'\n{k}: {n} cycles')
            for c in sorted({0, 1, 9, 49, 99, n - 1} & set(range(n))):
                print(f'  cycle {c+1:4d}: HIGH {hi[c]:.3e}  LOW {lo[c]:.3e}  ratio {hi[c]/lo[c]:.3g}')
            print(f'  HIGH drift first->last: {100*(hi[-1]/hi[0]-1):+.1f}%   LOW drift: {100*(lo[-1]/lo[0]-1):+.1f}%')
            print(f'  min window ratio over all cycles: {min(h/l for h,l in zip(hi,lo)):.3g}')
            if k[:2] != 'A3': print('  retention probe after cycling (post-SET read, then +1us,+10us,+100us,+1ms):', ['%.3e' % x for x in v[2*n:]])
    for k in sorted(R):
        if k[0] in 'ET': print(f'\n{k} read sequence:', ['%.3e' % x for x in R[k]])
        # E: [after SET, after RESET(low), after erase, after 2nd SET, then holds]
    print('\nGuide for E*: success = read after ERASE (3rd value) climbs back toward the first (post-SET) value AND a second SET works.')
    print('Guide for T*: tau(T) from the hold decay -> Ea from ln(tau) vs 1/kT.')
if __name__ == '__main__': main(sys.argv[1])
