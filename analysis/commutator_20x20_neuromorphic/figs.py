import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
r=json.load(open("results_20x20.json"))
plt.rcParams.update({"font.size":10,"axes.spines.top":False,"axes.spines.right":False})
C={"SRAM digital (3-bit)":"#222222","RRAM (2-bit)":"#0072B2","FeFET (2-bit)":"#56B4E9","FeFET (5-level)":"#009E73","Commutator native (8 lv)":"#E69F00","Commutator calibrated (8 lv)":"#D55E00"}
# 1 accuracy vs spread
fig,ax=plt.subplots(figsize=(6.5,4.2))
for n,v in r["B1_acc_vs_sigma"].items():
    ax.errorbar([100*a for a,_,_ in v],[100*m for _,m,_ in v],yerr=[100*e for _,_,e in v],fmt="o-",color=C[n],label=n,lw=2,capsize=2)
ax.axhline(100*r["float_baseline_acc"],color="gray",ls=":",label="float weights"); ax.set_xlabel("Cell-to-cell spread (% of level range) [assumed]"); ax.set_ylabel("Digits accuracy (%), mean of 3 trainings (bars: spread)"); ax.legend(fontsize=7,frameon=False)
plt.tight_layout(); plt.savefig("fig1_accuracy_vs_spread.png",dpi=200); plt.close()
# 2 drift
fig,ax=plt.subplots(figsize=(6.5,4.2)); d=r["B3_dt_s"]
for s,v in r["B3_drift"].items(): ax.semilogx(d,[100*x for x in v],"o-",label=f"retention scale s={float(s):g}")
ax.set_xlabel("Time between programming and inference (s)"); ax.set_ylabel("Accuracy (%)"); ax.legend(frameon=False,fontsize=8)
plt.tight_layout(); plt.savefig("fig2_accuracy_vs_time_after_write.png",dpi=200); plt.close()
# 3 hopfield
fig,ax=plt.subplots(figsize=(6.5,4.2)); P=list(range(1,7))
for n,v in r["B5_hopfield"].items(): ax.plot(P,[100*x for x in v],"o-",label=n,color=C.get(n),lw=2 if "Commutator" in n else 1.3,ls="--" if "float" in n else "-")
ax.set_xlabel("Stored patterns (20 neurons)"); ax.set_ylabel("Recall success, 2 of 20 bits flipped (%)"); ax.legend(fontsize=6.5,frameon=False)
plt.tight_layout(); plt.savefig("fig3_hopfield.png",dpi=200); plt.close()
# 4 energy breakdown
b=r["B4"]["by_retention"]; keys=[k for k in b if k.endswith("s=100.0") or k.endswith("s=1.0") or k.endswith("s=10000.0")]
fig,ax=plt.subplots(figsize=(8,4.2)); bot=np.zeros(len(keys))
for comp,col in (("cells","#009E73"),("adc","#0072B2"),("dac","#56B4E9"),("refresh","#D55E00")):
    v=np.array([b[k][comp]*1e12 for k in keys]); ax.bar(range(len(keys)),v,bottom=bot,label=comp,color=col); bot+=v
ax.set_xticks(range(len(keys)),[k.replace("ADC/DAC ","").replace(", s="," s=") for k in keys],rotation=40,ha="right",fontsize=7); ax.set_ylabel("Energy per inference (pJ)"); ax.legend(frameon=False)
plt.tight_layout(); plt.savefig("fig4_energy_breakdown.png",dpi=200)
