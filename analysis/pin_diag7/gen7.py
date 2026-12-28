import os,json,zipfile
src=open('./gen6.py').read()
exec(src[:src.index('S6={}')])
MAN.clear()
DIR7=f'{OUT}/pin_diag7'; os.makedirs(DIR7,exist_ok=True)
class DL2(DL):                     # 4x finer plateau stepping (convergence check)
    def sv(s,v1,v2,v3,dur):
        n=4 if dur>1e-8 else 1
        for _ in range(n): D.sv(s,v1,v2,v3,dur/n)
MK=(1e-6,1e-5,1e-4,1e-3,1e-2); MK1=MK+(1e-1,1.0)
S7={}
def mk(name,desc,head,fn,cls=DL):
    def b(L): fn(cls(L,name))
    S7[name]=(desc,head,b)
def pin(v,dur,marks=MK,setafter=False,cls_marks=None):
    def fn(d):
        base(d); d.pulse(0,v,0,dur); d.read(f'after PIN topX +{v} V {dur:.0e}s'); 
        if setafter: d.sv(0,0,0,1e-8); d.set(); d.read('after 2nd SET')
        rd_hold(d,d.t,marks,'hold')
    return fn
mk('F1','CONTROL: no pin, SET, RESET -3.5 V, hold to 1 s (relaxed reference to 1 s)',WG,lambda d:(base(d),rd_hold(d,d.t,MK1,'hold')))
mk('Q0','CONVERGENCE: pin +2 V 100 ns, hold to 10 ms with 4x finer steps (compare to deck 6 P1 and Q1)',WG,pin(2,1e-7),DL2)
mk('Q1','HEADLINE: pin topX +2 V 100 ns, no SET, hold to 1 s',WG,pin(2,1e-7,MK1))
mk('Q2','PIN AMPLITUDE: +1.5 V 100 ns, hold to 10 ms',WG,pin(1.5,1e-7))
mk('Q3','PIN AMPLITUDE: +2.5 V 100 ns, hold to 10 ms',WG,pin(2.5,1e-7))
mk('Q4','PIN DURATION: +2 V 10 ns, hold to 10 ms (speed)',WG,pin(2,1e-8))
mk('Q5','PIN DURATION: +2 V 30 ns, hold to 10 ms',WG,pin(2,3e-8))
def unpin(op,desc):
    def fn(d):
        base(d); d.pulse(0,2,0,1e-7); d.read('after PIN +2 V'); d.sv(0,0,0,1e-8)
        op(d); d.read(f'after UNPIN {desc}'); rd_hold(d,d.t,MK,'hold after unpin')
    return fn
mk('U1','UNPIN: after pin, topX -2 V 100 ns (opposite polarity)',WG,unpin(lambda d:d.pulse(0,-2,0,1e-7),'topX -2 V'))
mk('U2','UNPIN: after pin, bottomX -4 V 30 ns',WG,unpin(lambda d:d.pulse(-4,0,0,3e-8),'bottomX -4 V'))
mk('U3','UNPIN: after pin, drainX +3 V 100 ns',WG,unpin(lambda d:d.pulse(0,0,3,1e-7),'drainX +3 V'))
mk('U4','UNPIN: after pin, topX -1 V 100 ns (gentler)',WG,unpin(lambda d:d.pulse(0,-1,0,1e-7),'topX -1 V'))
def rdis(d):
    base(d); d.pulse(0,2,0,1e-7); d.read('after PIN +2 V'); d.sv(0,0,0,1e-6)
    for i in range(1,11):
        d.sv(0,.5,0,1e-4); MAN[d.name].append(f'read-stress {i} (cumulative {i*0.1:.1f} ms at 0.5 V)'); d.sv(0,0,0,1e-9)
mk('R1','READ DISTURB: after pin, 10 consecutive 100 us reads at 0.5 V (1 ms cumulative read stress)',WG,rdis)
def loop(d):
    for c in range(1,5):
        d.set(); d.sv(0,0,0,1e-8); d.pulse(0,-2,0,1e-7); d.read(f'c{c} after UNPIN/RESET'); d.sv(0,0,0,1e-5); d.read(f'c{c} +10us')
        d.pulse(0,2,0,1e-7); d.read(f'c{c} after PIN'); d.sv(0,0,0,1e-5); d.read(f'c{c} +10us')
mk('L2','LOOP (4 cycles): SET + topX -2 V (unpin), read, then topX +2 V (pin), read; endurance of the pin handle',WG,loop)
mk('T1','RELAXATION at 350 K (no pin): SET, RESET -3.5 V, hold to 10 ms',withT(WG,350),lambda d:(base(d),rd_hold(d,d.t,MK,'hold 350K')))
mk('T2','RELAXATION at 400 K (no pin)',withT(WG,400),lambda d:(base(d),rd_hold(d,d.t,MK,'hold 400K')))
mk('T3','RELAXATION at 450 K (no pin)',withT(WG,450),lambda d:(base(d),rd_hold(d,d.t,MK,'hold 450K')))
mk('T4','PIN RETENTION at 400 K: pin +2 V, hold to 10 ms',withT(WG,400),pin(2,1e-7))
mk('T5','PIN RETENTION at 450 K: pin +2 V, hold to 10 ms',withT(WG,450),pin(2,1e-7))
txt={}
for k,(ds,h,b) in S7.items():
    L=[f'# SECTION {k}: {ds}',f'log outf=CFC_E7_{k}.log','solve init']; b(L); L+=['log off','quit']
    txt[k]=h+'\n'.join(L)+'\n'; open(f'{DIR7}/e7_section_{k}.in','w').write(txt[k])
order=list(S7); out='# PIN DIAGNOSTIC 7 (single deck): F1 control, Q0 convergence, Q1-Q5 pin sweep, U1-U4 unpin, R1 read disturb, L2 pin loop, T1-T5 temperature. Logs CFC_E7_<name>.log. Each block restarts with "go atlas".\n'
for i,k in enumerate(order):
    s=txt[k].rstrip()
    if i<len(order)-1: s=s[:-4].rstrip()
    out+=s+'\n\n'
open(f'{OUT}/commutator_pin_diagnostic7.in','w').write(out)
json.dump(MAN,open(f'{DIR7}/manifest.json','w'),indent=0)
for k in txt: print(k,txt[k].count('\nsolve '),len(MAN[k]))
