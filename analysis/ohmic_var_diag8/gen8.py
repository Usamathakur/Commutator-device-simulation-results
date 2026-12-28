import os,json,zipfile
src=open('./gen5.py').read(); exec(src[:src.index('S={}')])
DIR8=f'{OUT}/ohmic_var_diag8'; os.makedirs(DIR8,exist_ok=True)
L5='doping region=5 n.type conc=1.0e15 uniform'; L4='doping region=4 n.type conc=1.0e19 uniform'
LT='trap region=5 acceptor density=5.0e19 e.level=0.40'
for l in (L5,L4,LT): assert l in CAN, l
def variant(kind,f):
    h=CAN
    if kind=='nom': return h
    if kind=='dop5': return h.replace(L5,f'doping region=5 n.type conc={1e15*f:.4e} uniform')
    if kind=='dop4': return h.replace(L4,f'doping region=4 n.type conc={1e19*f:.4e} uniform')
    if kind=='ntrap': return h.replace(LT,f'trap region=5 acceptor density={5e19*f:.4e} e.level=0.40')
    if kind=='etrap': return h.replace(LT,f'trap region=5 acceptor density=5.0e19 e.level={0.40+f:.3f}')
def body(A,Vr):
    def b(L):
        d=D(L); d.sv(A,0,0,3e-8); d.sv(A/2,0,0,1e-9); d.sv(0,0,0,1e-9); d.sv(0,Vr,0,2e-8)
    return b
S8={}; MAN={}
for A in (1.2,1.6,2.0,2.4):
    for Vr in (0.1,0.2,0.3,0.5):
        k=f'O_A{A}_V{Vr}'; S8[k]=(f'OHMIC TEST: write {A} V 30 ns, read at {Vr} V 20 ns',variant('nom',1),body(A,Vr)); MAN[k]=dict(kind='ohmic',A=A,Vr=Vr)
VAR=[('nom',1,'nominal'),('dop5',0.5,'n-region doping x0.5'),('dop5',2.0,'n-region doping x2'),('dop4',0.8,'n+ doping x0.8'),('dop4',1.25,'n+ doping x1.25'),
     ('ntrap',0.8,'trap density x0.8'),('ntrap',1.25,'trap density x1.25'),('etrap',-0.02,'trap level -20 meV'),('etrap',0.02,'trap level +20 meV')]
for A in (1.6,2.0):
    for i,(kd,fac,desc) in enumerate(VAR):
        k=f'V{i}_A{A}'; S8[k]=(f'VARIABILITY: {desc}, write {A} V 30 ns, read 0.5 V',variant(kd,fac),body(A,0.5)); MAN[k]=dict(kind="var",A=A,param=kd,factor=fac,desc=desc)
txt={}
for k,(ds,h,b) in S8.items():
    L=[f'# SECTION {k}: {ds}',f'log outf=CFC_E8_{k}.log','solve init']; b(L); L+=['log off','quit']
    txt[k]=h+'\n'.join(L)+'\n'; open(f'{DIR8}/e8_section_{k}.in','w').write(txt[k])
out='# DIAGNOSTIC 8 (canonical device): O_* = is I(V) ohmic below 0.5 V for four written levels; V* = level sensitivity to doping/trap variations (gives a TCAD-based cell spread). Logs CFC_E8_<name>.log. Cheap blocks (about 40 solves each).\n'
ks=list(S8)
for i,k in enumerate(ks):
    s=txt[k].rstrip()
    if i<len(ks)-1: s=s[:-4].rstrip()
    out+=s+'\n\n'
open(f'{OUT}/commutator_ohmic_variability_diagnostic8.in','w').write(out); json.dump(MAN,open(f'{DIR8}/manifest.json','w'),indent=0)
print(len(ks),'sections',sum(txt[k].count('\nsolve ') for k in ks),'solves')
