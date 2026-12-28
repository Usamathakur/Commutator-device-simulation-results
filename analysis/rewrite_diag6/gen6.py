import os,json,zipfile
src=open('./gen5.py').read()
exec(src[:src.index('S={}')])
DIR6=f'{OUT}/rewrite_diag6'; os.makedirs(DIR6,exist_ok=True)
MAN={}
class DL(D):
    def __init__(s,L,name): super().__init__(L); s.name=name; MAN[name]=[]
    def read(s,label='read'): MAN[s.name].append(label); super().read()
    def hold_to(s,tm,label=None):
        d=tm-s.t-2e-8
        if d>1e-9: s.sv(0,0,0,d)
        s.read(label or f'hold to {tm-s.t0:.0e}s' if hasattr(s,'t0') else 'hold')
def rd_hold(d,t0,marks,pref):
    for m in marks:
        dd=(t0+m)-d.t-2e-8
        if dd>1e-9: d.sv(0,0,0,dd)
        d.read(f'{pref} +{m:.0e}s')
MK=(1e-6,1e-5,1e-4,1e-3,1e-2)
def base(d):                       # SET, READ (new reference), RESET -3.5 V, READ
    d.set(); d.read('after SET (reference)'); d.drain(-3.5,1e-8); d.read('after RESET -3.5V')
    d.sv(0,0,0,1e-8)
S6={}
def mk(name,desc,head,fn):
    def b(L): fn(DL(L,name))
    S6[name]=(desc,head,b)
def f0(d): base(d); rd_hold(d,d.t,MK,'hold after RESET')
mk('F0','REFERENCE (no erase): SET, read, RESET -3.5 V, read, hold to 10 ms',WG,f0)
def erase(v,dur):
    def fn(d):
        base(d); d.pulse(-v,0,0,dur); d.read(f'after ERASE bottomX -{v} V {dur:.0e}s'); t0=d.t
        rd_hold(d,t0,MK,'hold after erase (NO second SET)')
    return fn
for i,(v,dur) in enumerate([(2.5,3e-8),(3,1e-8),(3,3e-8),(3,1e-7),(4,1e-8),(4,3e-8)],1):
    mk(f'S{i}',f'ERASE THRESHOLD SWEEP: bottomX -{v} V for {dur:.0e} s after RESET, then hold WITHOUT a second SET to 10 ms',WG,erase(v,dur))
def topx(v,withset):
    def fn(d):
        base(d); d.pulse(0,v,0,1e-7); d.read(f'after topX +{v} V 100ns'); 
        if withset: d.sv(0,0,0,1e-8); d.set(); d.read('after 2nd SET')
        rd_hold(d,d.t,MK,'hold')
    return fn
mk('P1','topX +2 V 100 ns, NO second SET, hold to 10 ms (is E4 flat state real without SET?)',WG,topx(2,False))
mk('P2','topX +1 V 100 ns, then 2nd SET, hold (amplitude dependence of E4)',WG,topx(1,True))
mk('P3','topX +3 V 100 ns, then 2nd SET, hold (amplitude dependence of E4)',WG,topx(3,True))
def loop5(d):
    for c in range(1,6):
        d.set(); d.read(f'c{c} after SET'); d.drain(-3.5,1e-8); d.read(f'c{c} after RESET'); d.sv(0,0,0,1e-8)
        d.pulse(-4,0,0,1e-7); d.read(f'c{c} after ERASE'); d.sv(0,0,0,1e-8)
mk('L1','WIDE-GAP 5-cycle loop: SET, RESET -3.5 V, ERASE bottomX -4 V 100 ns (reads after every step)',WG,loop5)
def canon10(d):
    for c in range(1,11):
        d.set(2.0); d.read(f'c{c} HIGH'); d.drain(-0.8,1e-9); d.read(f'c{c} LOW')
mk('C10','CANONICAL device, 10 cycles (SET 2 V, RESET -0.8 V), reads every step',CAN,canon10)
def therm(T):
    def fn(d): base(d); rd_hold(d,d.t,MK,f'hold {T}K')
    return fn
for T,k in ((350,'T1'),(400,'T2'),(450,'T3')):
    mk(k,f'WIDE-GAP at {T} K: SET, read, RESET -3.5 V, hold to 10 ms (activation energy; skip if T1-T3 of deck 5 already finished)',withT(WG,T),therm(T))
txt={}
for k,(ds,h,b) in S6.items():
    L=[f'# SECTION {k}: {ds}',f'log outf=CFC_E6_{k}.log','solve init']; b(L); L+=['log off','quit']
    txt[k]=h+'\n'.join(L)+'\n'; open(f'{DIR6}/e6_section_{k}.in','w').write(txt[k])
order=list(S6)
out='# REWRITE DIAGNOSTIC 6 (single deck). Order: F0 reference, S1-S6 erase threshold, P1-P3 topX, L1 5-cycle loop, C10 canonical 10 cycles, T1-T3 temperature. Logs CFC_E6_<name>.log. Cheap blocks first.\n'
for i,k in enumerate(order):
    s=txt[k].rstrip()
    if i<len(order)-1: s=s[:-4].rstrip()
    out+=s+'\n\n'
open(f'{OUT}/commutator_rewrite_diagnostic6.in','w').write(out)
json.dump(MAN,open(f'{DIR6}/manifest.json','w'),indent=0)
for k in txt: print(k,txt[k].count('\nsolve '),len(MAN[k]),'reads')
