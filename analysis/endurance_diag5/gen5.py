import os,re,zipfile
OUT='.'; DIR=f'{OUT}/endurance_diag5'
f=lambda v:f'{v:.4f}'
# ---------- heads
y1=open(f'{OUT}/widegap_diag4_sections/wgd4_section_Y1.in').read()
WG=y1[:y1.index('# SECTION')]                                   # wide-gap, 0.8 eV trap, ohmic topX/drainX
u=open(f'{OUT}/commutator_unification_v2_corrected.in').read()
CAN='go atlas\n\n'+u[u.index('mesh space.mult'):u.index('log outf=commutator_unification_v2.log')]
CAN=CAN.replace('models srh fermi conmob fldmob print','models srh fermi conmob fldmob print temp=300')
assert 'temp=300' in CAN and 'method' in CAN and 'temp=300' in WG
def withT(h,T): return h.replace('temp=300',f'temp={T}')
LOAD='mesh space.mult=1.0\n'  # placeholder, chained decks reuse the head and then load the saved state
# ---------- step builder: geometric start after every bias change, then plateau steps
class D:
    def __init__(s,L,t0=0.0): s.t=t0; s.L=L
    def sv(s,v1,v2,v3,dur):
        t_end=s.t+dur; el=0.0
        for dt,lim in ((1e-12,5e-12),(1e-11,5e-11),(1e-10,5e-10)):
            while el+1e-18<min(lim,dur):
                el+=dt; s.L.append(f'solve v1={f(v1)} v2={f(v2)} v3={f(v3)} tstep={dt:.3e} tstop={s.t+el:.10e}')
        rest=dur-el
        if rest>1e-15:
            ts=min(rest/ (40 if dur>1e-7 else 8), 2e-9 if dur<=1e-7 else rest)
            s.L.append(f'solve v1={f(v1)} v2={f(v2)} v3={f(v3)} tstep={ts:.3e} tstop={t_end:.10e}')
        s.t=t_end
    def set(s,v=2.0):
        for _ in range(5): s.sv(v,0,0,2e-8)
        s.sv(v,0,0,1e-8); s.sv(v/2,0,0,1e-9); s.sv(v*.15,0,0,1e-9); s.sv(0,0,0,3e-9)
    def drain(s,v,dur):
        s.sv(0,0,v,dur); s.sv(0,0,v/3,1e-9); s.sv(0,0,0,2e-9)
    def pulse(s,v1,v2,v3,dur):
        s.sv(v1,v2,v3,dur); s.sv(v1/3,v2/3,v3/3,1e-9); s.sv(0,0,0,2e-9)
    def read(s): s.sv(0,.5,0,2e-8); s.sv(0,0,0,1e-9)
    def hold_to(s,tm):
        d=tm-s.t-2e-8
        if d>1e-9: s.sv(0,0,0,d)
        s.read()
# fine mode: reuse the Y-deck style (1 ps everywhere except reads)
class F(D):
    def sv(s,v1,v2,v3,dur):
        ts=5e-11 if v2>0 else 1e-12
        s.t+=dur; s.L.append(f'solve v1={f(v1)} v2={f(v2)} v3={f(v3)} tstep={ts:.3e} tstop={s.t:.10e}')
def cycle(d,vs,vr,rdur,tag=None):
    d.set(vs); d.read(); d.drain(vr,rdur); d.read()
def sec(name,desc,head,body,logn,quit_=True):
    L=[f'# SECTION {name}: {desc}',f'log outf=CFC_E5_{name}.log','solve init']
    body(L); L+=['log off']
    if quit_: L.append('quit')
    return head+'\n'.join(L)+'\n'
S={}
# ---- Part A0: numerical checks (do these first)
def a0(cls,n):
    def b(L):
        d=cls(L)
        for _ in range(n): cycle(d,2.0,-0.8,1e-9)
    return b
S['A0F']=('CHECK 1: one canonical cycle, ORIGINAL fine 1 ps stepping (reference)',CAN,a0(F,1))
S['A0C']=('CHECK 1: same cycle, COARSE stepping used in all long runs. Reads must match A0F within ~2%',CAN,a0(D,1))
S['A0K']=('CHECK 2: two cycles, continuous (reference for the save/load test)',CAN,a0(D,2))
def a0s1(L):
    d=D(L); cycle(d,2.0,-0.8,1e-9); L.append('save outf=E5_A0S_state.str')
S['A0S1']=('CHECK 2: cycle 1 then save the full state',CAN,a0s1)
def a0s2(L):
    d=D(L); cycle(d,2.0,-0.8,1e-9)
S['A0S2']=('CHECK 2: load the state saved by A0S1, run cycle 2. Reads must match the 2nd cycle of A0K',CAN,a0s2)
# ---- Part A: canonical cycling
def cyc_tail(n,vs,vr,rdur,saves):
    def b(L):
        d=D(L)
        for i in range(1,n+1):
            cycle(d,vs,vr,rdur)
            if i in saves: L.append(f'save outf=E5_{b.tag}_cycle{i:04d}.str')
        d.set(vs); d.read(); t0=d.t-0
        for dly in (1e-6,1e-5,1e-4,1e-3): d.hold_to(t0+dly)
    return b
b1=cyc_tail(100,2.0,-0.8,1e-9,(1,10,50,100)); b1.tag='A1'
b2=cyc_tail(100,3.0,-1.5,1e-9,(1,10,50,100)); b2.tag='A2'
S['A1']=('CANONICAL device, nominal protocol (SET 2 V ~108 ns, read, RESET -0.8 V 1 ns, read) x100, then retention probe',CAN,b1)
S['A2']=('CANONICAL device, STRESS protocol (SET 3 V, RESET -1.5 V) x100, then retention probe: does stress age the cell?',CAN,b2)
# ---- Part B: wide-gap rewrite discovery (the real endurance blocker: the level can only go down)
def rewrite(op,desc):
    def b(L):
        d=D(L); d.set(); d.drain(-3.5,1e-8); d.read(); d.sv(0,0,0,1e-8)
        op(d); d.read(); d.sv(0,0,0,1e-8)
        d.set(); d.read()                                  # second SET after the erase attempt
        t0=d.t
        for dly in (1e-6,1e-5,1e-4,1e-3): d.hold_to(t0+dly)
    return b
ERASE={
 'E1':('bottomX -2 V 100 ns (reverse the p-i-n)',lambda d:d.pulse(-2,0,0,1e-7)),
 'E2':('bottomX -4 V 100 ns (harder reverse)',lambda d:d.pulse(-4,0,0,1e-7)),
 'E3':('bottomX -3 V 1 us (long reverse)',lambda d:d.pulse(-3,0,0,1e-6)),
 'E4':('topX +2 V 100 ns',lambda d:d.pulse(0,2,0,1e-7)),
 'E5':('drainX +3 V 1 us (Y3 was only 10 ns)',lambda d:d.pulse(0,0,3,1e-6)),
 'E6':('bottomX -2 V with drainX +2 V together, 100 ns',lambda d:d.pulse(-2,0,2,1e-7)),
}
for k,(ds,op) in ERASE.items():
    S[k]=(f'WIDE-GAP: SET, RESET -3.5 V, READ, then ERASE ATTEMPT {ds}, READ, second SET, READ, hold',WG,rewrite(op,ds))
def thermal(T,marks):
    def b(L):
        d=D(L); d.set(); d.drain(-3.5,1e-8); d.read()
        for tm in marks: d.hold_to(tm)
    return b
M=(1e-6,1e-5,1e-4,1e-3,1e-2)
S['T1']=('WIDE-GAP at 350 K: SET, RESET -3.5 V, hold to 10 ms (activation energy point 1)',withT(WG,350),thermal(350,M))
S['T2']=('WIDE-GAP at 400 K: same (activation energy point 2)',withT(WG,400),thermal(400,M))
S['T3']=('WIDE-GAP at 450 K: same (point 3; thermal erase if the level climbs back)',withT(WG,450),thermal(450,M))
# ---- Part A3: 1000 cycles chained, 10 decks of 100 cycles
def chain(i):
    def b(L):
        d=D(L)
        for _ in range(100): cycle(d,2.0,-0.8,1e-9)
        L.append(f'save outf=E5_chain{i:02d}.str')
    return b
CH={f'A3_{i:02d}':(f'CANONICAL chained block {i}/10 (100 cycles each, loads block {i-1})',CAN,chain(i)) for i in range(1,11)}
# ---------- write
os.makedirs(DIR,exist_ok=True); txt={}
def build(k,v):
    ds,h,b=v; t=sec(k,ds,h,b,k)
    if k=='A0S2':
        t=t.replace('solve init\n','load infile=E5_A0S_state.str master\n',1)
    if k.startswith('A3_') and int(k[3:])>1:
        t=t.replace('solve init\n','',1)
        t=t.replace('log outf=CFC_E5_'+k+'.log\n','log outf=CFC_E5_'+k+'.log\n'+f'load infile=E5_chain{int(k[3:])-1:02d}.str master\n',1)
    return t
for k,v in {**S,**CH}.items():
    txt[k]=build(k,v); open(f'{DIR}/e5_section_{k}.in','w').write(txt[k])
def combine(order,title,fn):
    out=title+'\n'
    for i,k in enumerate(order):
        s=txt[k].rstrip()
        if i<len(order)-1: s=s[:-4].rstrip()
        out+=s+'\n\n'
    open(f'{OUT}/{fn}','w').write(out)
combine(['A0F','A0C','A0K','A0S1','A0S2','A1','A2'],'# ENDURANCE DIAGNOSTIC 5, PART A (canonical device): checks A0*, then 100-cycle nominal (A1) and stress (A2). Logs CFC_E5_<name>.log','commutator_endurance_diagnostic5A.in')
combine(['E1','E2','E3','E4','E5','E6','T1','T2','T3'],'# ENDURANCE DIAGNOSTIC 5, PART B (wide-gap device): can the level be rewritten? E1-E6 erase attempts, T1-T3 temperature sweep. Logs CFC_E5_<name>.log','commutator_endurance_diagnostic5B.in')
with zipfile.ZipFile(f'{OUT}/endurance_diag5_sections.zip','w') as z:
    for fn in os.listdir(DIR): z.write(f'{DIR}/{fn}',fn)
for k in txt: print(k,txt[k].count('\nsolve '))
combine(['A0F','A0C','A0K','A0S1','A0S2','E1','E2','E3','E4','E5','E6','T1','T2','T3','A1','A2'],
 '# ENDURANCE DIAGNOSTIC 5 (single deck). Order: A0 checks, E1-E6 erase attempts, T1-T3 temperature, then A1/A2 (100-cycle runs, slowest, last). Logs CFC_E5_<name>.log. Each block restarts with "go atlas".',
 'commutator_endurance_diagnostic5.in')
