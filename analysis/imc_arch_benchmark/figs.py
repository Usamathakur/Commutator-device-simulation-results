import json, numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
r=json.load(open("imc_results.json"))
C={"RRAM (1T1R)":"#0072B2","PCM":"#D55E00","FeFET":"#009E73","Commutator (canonical)":"#999999",
   "Commutator (1b, 10-yr trap, 1e9 cyc)":"#CC79A7","Commutator (multilevel 2b, 1 s)":"#E69F00","GPU":"#222222"}
plt.rcParams.update({"font.size":10,"axes.spines.top":False,"axes.spines.right":False})
# 1 energy vs reuse
fig,ax=plt.subplots(1,2,figsize=(11,4.2),sharey=True)
for a,k in zip(ax,r["scen"]):
    s=r["scen"][k]
    for n in C:
        a.loglog(s["R"],s[n],label=n,color=C[n],lw=2,ls="--" if n=="GPU" else "-")
    a.set_title(f"Each weight used {float(k.split("=")[1].rstrip("/s")):g} times per second"); a.set_xlabel("Input vectors per weight write (reuse R)")
ax[0].set_ylabel("Energy per 8b MAC (fJ)"); ax[0].legend(fontsize=7,frameon=False)
plt.tight_layout(); plt.savefig("fig_energy_vs_reuse.png",dpi=200); plt.close()
# 2 breakeven retention
b=r["breakeven"]; fig,a=plt.subplots(figsize=(6.5,4.2))
for k,v in b["E_fJ"].items(): a.loglog(b["ret_s"],v,label=k.replace("f_use","use rate")+" /s",lw=2)
a.axhline(b["rram_comp_fJ"],color=C["RRAM (1T1R)"],ls=":",label="RRAM compute-only"); 
a.set_xlabel("Usable retention of Commutator state (s)"); a.set_ylabel("Energy per 8b MAC (fJ), R=1e4")
a.legend(frameon=False,fontsize=8); plt.tight_layout(); plt.savefig("fig_retention_breakeven.png",dpi=200); plt.close()
# 3 accuracy
fig,ax=plt.subplots(1,2,figsize=(10,3.8))
n=[k for k in r["accuracy"]]; ax[0].barh(n,[100*r["accuracy"][k]["acc"] for k in n],color="#56B4E9")
ax[0].set_xlim(90,99); ax[0].set_xlabel("Digits MLP accuracy (%)")
ax[1].plot([float(k) for k in r["acc_vs_sigma"]],[100*v for v in r["acc_vs_sigma"].values()],"o-")
ax[1].set_xlabel("Programming spread (fraction of range)"); ax[1].set_ylabel("Accuracy (%)")
plt.tight_layout(); plt.savefig("fig_accuracy.png",dpi=200); plt.close()
# 4 MC
m=r["mc_win_pct"]; keys=list(m); refs=["RRAM (1T1R)","PCM","FeFET","GPU"]
fig,a=plt.subplots(figsize=(9,4.5)); import itertools
M=np.array([[m[k][x] for x in refs] for k in keys]); im=a.imshow(M,cmap="viridis",vmin=0,vmax=100)
a.set_xticks(range(4),refs); a.set_yticks(range(len(keys)),[k.replace(" | "," | ") for k in keys],fontsize=6.5)
for i in range(len(keys)):
    for j in range(4): a.text(j,i,f"{M[i,j]:.0f}",ha="center",va="center",color="w" if M[i,j]<60 else "k",fontsize=8)
plt.colorbar(im,label="% of 4000 draws where Commutator uses less energy/MAC"); plt.tight_layout(); plt.savefig("fig_mc_win.png",dpi=200)
