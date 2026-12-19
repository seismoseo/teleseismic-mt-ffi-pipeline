import numpy as np, math
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from obspy.imaging.beachball import beach
plt.rcParams.update({"font.family":"Helvetica","font.size":9,"axes.linewidth":0.8})

def mt(s,d,r):
    s,d,r=map(math.radians,(s,d,r))
    n=np.array([-math.sin(d)*math.sin(s),math.sin(d)*math.cos(s),-math.cos(d)])
    u=np.array([math.cos(r)*math.cos(s)+math.cos(d)*math.sin(r)*math.sin(s),
                math.cos(r)*math.sin(s)-math.cos(d)*math.sin(r)*math.cos(s),
                -math.sin(r)*math.sin(d)])
    return np.outer(n,u)+np.outer(u,n)
def frame(M):
    w,v=np.linalg.eigh(M); R=np.array([v[:,2],v[:,1],v[:,0]])
    return R if np.linalg.det(R)>0 else np.array([v[:,2],v[:,1],-v[:,0]])
def kagan(a,b):
    A,B=frame(mt(*a)),frame(mt(*b)); best=180.
    for F in (np.diag([1.,1,1]),np.diag([1.,-1,-1]),np.diag([-1.,1,-1]),np.diag([-1.,-1,1])):
        c=(np.trace(B@F@A.T)-1)/2; best=min(best,math.degrees(math.acos(max(-1.,min(1.,c)))))
    return best

mww=(152.05,35.87,-7.78)
models=[("USGS M$_{ww}$\n(W-phase)",mww,"#333333","the anchor everything else is compared to"),
        ("MTUQ\nDC grid search",(148.5,42.5,6.8),"#1f77b4","blind, independent"),
        ("WISP NP1\n(finite fault)",(152.05,35.87,-7.78),"#2ca02c","plane fixed to Mww"),
        ("SubMIT N = 1",(152.0,36.0,-8.0),"#d62728","anchored (CMTscaling = 3)")]
fig,axes=plt.subplots(1,4,figsize=(10.2,3.5))
for ax,(nm,sdr,c,note) in zip(axes,models):
    ax.add_collection(beach(list(sdr),xy=(0,0),width=190,facecolor=c,linewidth=0.8))
    ax.set_xlim(-110,110); ax.set_ylim(-110,110); ax.set_aspect(1); ax.axis("off")
    k=kagan(sdr,mww)
    ax.set_title(nm,fontsize=9,pad=4)
    lab="reference" if k==0 and nm.startswith("USGS") else f"Kagan {k:.1f}°"
    ax.text(0,-128,lab,ha="center",fontsize=8.5,fontweight="bold")
    ax.text(0,-152,note,ha="center",fontsize=7.0,color="0.35",style="italic")
    ax.text(0,-176,f"{sdr[0]:.0f}° / {sdr[1]:.0f}° / {sdr[2]:.0f}°",ha="center",fontsize=7.6,color="0.35")
fig.suptitle("Only MTUQ is an independent mechanism; SubMIT reproduces its own anchor",
             fontsize=10,y=1.02)
fig.savefig('/home/msseo/works/teleseismic-mt-ffi-pipeline/reports/kuril_2026/fig_kuril_mechanisms.png',
            dpi=200,bbox_inches="tight")
print("ok")
