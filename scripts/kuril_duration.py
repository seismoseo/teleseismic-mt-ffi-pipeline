import numpy as np, math
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.family":"Helvetica","font.size":9,"axes.linewidth":0.8})

t,mr1,mr2=np.load('/tmp/kuril_mrf.npy')
mr1*=1e-7; mr2*=1e-7      # dyne-cm/s -> Nm/s
M0=np.trapz(mr1,t)

# SubMIT N=1: Gaussian, FW@10% = 3.1580 s, centroid 1.5807 s after the P-window origin
D=3.1580; sig=D/(2*math.sqrt(2*math.log(10)))
tc=t[np.argmax(mr1)]          # align peaks for shape comparison
g=np.exp(-(t-tc)**2/(2*sig**2)); g*= M0/np.trapz(g,t)

fig,(ax,ax2)=plt.subplots(1,2,figsize=(9.6,3.9))
fig.subplots_adjust(wspace=0.28)

ax.fill_between(t,mr1/1e19,color="#1f77b4",alpha=0.22,lw=0)
ax.plot(t,mr1/1e19,color="#1f77b4",lw=1.6,label="WISP NP1 (finite fault)")
ax.plot(t,mr2/1e19,color="#1f77b4",lw=1.1,ls=":",label="WISP NP2")
ax.plot(t,g/1e19,color="#d62728",lw=1.6,label="SubMIT N = 1 (Gaussian)")
ax.axhline(0.10*g.max()/1e19,color="0.6",lw=0.7,ls="--")
ax.text(16.3,0.10*g.max()/1e19,"10% of peak",fontsize=7.5,color="0.4",va="bottom",ha="right")
ax.set_xlim(0,16.5); ax.set_ylim(0,None)
ax.set_xlabel("Time after rupture onset (s)")
ax.set_ylabel("Moment rate (10$^{19}$ N m s$^{-1}$)")
ax.set_title("Same total moment, very different shapes",fontsize=9.5,pad=6)
ax.legend(fontsize=7.8,frameon=False,loc="upper right")

labels=["full support\n(>1% peak)","FW at 10%\nof peak\n(SubMIT's\nparameter)","FWHM"]
w=lambda y,fr:(lambda i:t[i[-1]]-t[i[0]])(np.where(y>=fr*y.max())[0])
W=[[w(mr1,0.01),w(mr1,0.10),w(mr1,0.50)],
   [2*D/1.5,     D,          2.3548*sig]]
x=np.arange(3); bw=0.36
ax2.bar(x-bw/2,W[0],bw,color="#1f77b4",label="WISP NP1",ec="k",lw=0.5)
ax2.bar(x+bw/2,W[1],bw,color="#d62728",label="SubMIT N = 1",ec="k",lw=0.5)
for xi,(a,b) in enumerate(zip(*W)):
    ax2.text(xi-bw/2,a+0.22,f"{a:.1f}",ha="center",fontsize=8)
    ax2.text(xi+bw/2,b+0.22,f"{b:.1f}",ha="center",fontsize=8)
ax2.set_xticks(x); ax2.set_xticklabels(labels,fontsize=8)
ax2.set_ylabel("Duration (s)"); ax2.set_ylim(0,19)
ax2.set_title("Part definition, part missing low-amplitude tails",fontsize=9.5,pad=6)
ax2.legend(fontsize=8,frameon=False)
for a in (ax,ax2):
    for s in a.spines.values(): s.set_visible(True)
fig.savefig('/home/msseo/works/teleseismic-mt-ffi-pipeline/reports/kuril_2026/fig_kuril_duration.png',
            dpi=200,bbox_inches="tight")
print("WISP  sup/FW10/FWHM = %.2f %.2f %.2f"%tuple(W[0]))
print("SubMIT sup/FW10/FWHM = %.2f %.2f %.2f"%tuple(W[1]))
