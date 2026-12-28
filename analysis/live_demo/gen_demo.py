import sys
OUT='.'
f=lambda v:f'{v:.4f}'
u=open(f'{OUT}/commutator_unification_v2_corrected.in').read()
CAN='go atlas\n\n'+u[u.index('mesh space.mult'):u.index('log outf=commutator_unification_v2.log')]
CAN=CAN.replace('models srh fermi conmob fldmob print','models srh fermi conmob fldmob print temp=300')
class D:   # identical to the validated step builder of deck 5 (coarse stepping, within 2.5% of 1 ps stepping)
    def __init__(s,L,t0=0.0): s.t=t0; s.L=L
    def sv(s,v1,v2,v3,dur):
        t_end=s.t+dur; el=0.0
        for dt,lim in ((1e-12,5e-12),(1e-11,5e-11),(1e-10,5e-10)):
            while el+1e-18<min(lim,dur):
                el+=dt; s.L.append(f'solve v1={f(v1)} v2={f(v2)} v3={f(v3)} tstep={dt:.3e} tstop={s.t+el:.10e}')
        rest=dur-el
        if rest>1e-15:
            ts=min(rest/(40 if dur>1e-7 else 8), 2e-9 if dur<=1e-7 else rest)
            s.L.append(f'solve v1={f(v1)} v2={f(v2)} v3={f(v3)} tstep={ts:.3e} tstop={t_end:.10e}')
        s.t=t_end
    def set(s,v=2.0):
        for _ in range(5): s.sv(v,0,0,2e-8)
        s.sv(v,0,0,1e-8); s.sv(v/2,0,0,1e-9); s.sv(v*.15,0,0,1e-9); s.sv(0,0,0,3e-9)
    def drain(s,v,dur):
        s.sv(0,0,v,dur); s.sv(0,0,v/3,1e-9); s.sv(0,0,0,2e-9)
    def read(s): s.sv(0,.5,0,2e-8); s.sv(0,0,0,1e-9)
    def hold_to(s,tm):
        d=tm-s.t-2e-8
        if d>1e-9: s.sv(0,0,0,d)
        s.read()
def sec(name,desc,body):
    L=[f'# ==== {desc}',f'log outf=DEMO_{name}.log','solve init']
    body(L); L.append('log off'); return '\n'.join(L)+'\n'
def s1(L):
    L.append('save outf=DEMO_0_equilibrium.str')
    d=D(L)
    for c in (1,2):
        d.set(2.0);  L.append(f'save outf=DEMO_1_cycle{c}_after_SET.str')
        d.read()                                   # read 1: HIGH
        d.drain(-0.8,1e-9); L.append(f'save outf=DEMO_1_cycle{c}_after_RESET.str')
        d.read()                                   # read 2: LOW
def s2(L):
    d=D(L); d.set(2.0); d.drain(-0.8,1e-9); tr=d.t; d.read()
    for m in (1e-7,3e-7,1e-6,3e-6,1e-5,1e-4): d.hold_to(tr+m)
def s3(L):
    d=D(L); d.set(2.0); d.read()
    for v in (-0.2,-0.4,-0.8,-1.2,-1.6,-2.0):
        d.drain(v,1e-9); d.read()
secs=[('1_cycles','SECTION 1: two SET/READ/RESET/READ cycles (core proof). Reads: HIGH, LOW, HIGH, LOW',s1),
      ('2_recovery','SECTION 2: SET, RESET, then reads 0.1 us to 100 us after RESET (how long the state lasts)',s2),
      ('3_drainmap','SECTION 3 (exploratory): SET, then cumulative drain RESET -0.2..-2.0 V with a read after each',s3)]
txt=['# COMMUTATOR LIVE DEMO. Canonical device. Each section writes its own log DEMO_<n>.log (and .str files in section 1).',
     '# You can stop after any section. Section 1 is the essential one.\n']+[CAN]
for i,(n,d,b) in enumerate(secs):
    txt.append(sec(n,d,b))
txt.append('quit\n')
open('commutator_live_demo.in','w').write('\n'.join(txt))
import re
t=open('commutator_live_demo.in').read(); print(t.count('\nsolve '),'solves;',[len(re.findall('^solve ',x,re.M)) for x in t.split('# ====')[1:]])
