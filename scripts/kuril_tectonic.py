import numpy as np, pandas as pd, math
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
plt.rcParams.update({"font.family":"Helvetica","font.size":9,"axes.linewidth":0.8})

ELAT,ELON,EDEP=44.0264,147.6085,79.744
d=pd.read_csv('/tmp/kuril_seis.csv'); d=d[d.type=="earthquake"].dropna(subset=["latitude","longitude","depth","mag"])
main=d[d.id=="us7000u727"]; d=d[d.id!="us7000u727"]

# trench-normal profile: Kuril trench strikes ~045, so normal is ~135 (SE-NW)
AZ=135.0; a=math.radians(AZ)
def proj(lat,lon):
    x=(lon-ELON)*111.195*math.cos(math.radians(ELAT)); y=(lat-ELAT)*111.195
    return x*math.sin(a)+y*math.cos(a), -x*math.cos(a)+y*math.sin(a)  # along, across
dist,across=proj(d.latitude.values,d.longitude.values)
md,ma=proj(np.array([ELAT]),np.array([ELON]))

fig=plt.figure(figsize=(8.6,8.2))
gs=fig.add_gridspec(2,1,height_ratios=[1.25,1.0],hspace=0.30)

# ---- map ----
ax=fig.add_subplot(gs[0])
sc=ax.scatter(d.longitude,d.latitude,c=d.depth,s=2+(d.mag-4.5)**2*2.2,cmap="plasma_r",
              vmin=0,vmax=500,lw=0.15,ec="0.25",alpha=0.85,zorder=2)
ax.plot(ELON,ELAT,marker="*",ms=20,mfc="#d62728",mec="k",mew=0.9,zorder=6,ls="none")
# profile swath
L=np.linspace(-420,420,2)
px=ELON+(L*math.sin(a))/(111.195*math.cos(math.radians(ELAT))); py=ELAT+(L*math.cos(a))/111.195
ax.plot(px,py,"k--",lw=1.1,zorder=5)
ax.text(px[0],py[0]," A",fontsize=9,fontweight="bold",va="center")
ax.text(px[1],py[1],"A' ",fontsize=9,fontweight="bold",va="center",ha="right")
ax.set_xlim(143,155); ax.set_ylim(40.5,48.5)
ax.set_aspect(1/math.cos(math.radians(44)));ax.set_box_aspect(0.62)
ax.set_xlabel("Longitude (°E)"); ax.set_ylabel("Latitude (°N)")
ax.set_title("Kuril subduction zone: M ≥ 4.5 seismicity, 1976–2026",fontsize=10,pad=7)
cb=fig.colorbar(sc,ax=ax,pad=0.02,fraction=0.045); cb.set_label("Depth (km)",fontsize=8.5)
cb.ax.tick_params(labelsize=8)
ax.legend(handles=[Line2D([],[],marker="*",ms=13,mfc="#d62728",mec="k",ls="none",
          label="2026-12-18 M$_w$ 7.1 (80 km)")],loc="upper left",fontsize=8,framealpha=0.95)
for s in ax.spines.values(): s.set_visible(True)

# ---- cross-section ----
ax2=fig.add_subplot(gs[1])
sel=np.abs(across)<150
sc2=ax2.scatter(dist[sel],d.depth.values[sel],c=d.depth.values[sel],s=2+(d.mag.values[sel]-4.5)**2*2.2,
                cmap="plasma_r",vmin=0,vmax=500,lw=0.15,ec="0.25",alpha=0.85)
ax2.plot(md,EDEP,marker="*",ms=20,mfc="#d62728",mec="k",mew=0.9,ls="none",zorder=6)
ax2.annotate("M$_w$ 7.1, 80 km\nintraslab, below the\nplate interface",
             xy=(float(md[0]),EDEP), xycoords="data",
             xytext=(0.30,0.52), textcoords="axes fraction",
             fontsize=8.5, ha="center", va="center",
             arrowprops=dict(arrowstyle="->",lw=0.9,color="0.15",
                             connectionstyle="arc3,rad=0.18"))
ax2.set_xlim(-420,420); ax2.set_ylim(560,-10); ax2.invert_xaxis()
ax2.set_xlabel("Distance along A–A′, trench-normal (km)")
ax2.set_ylabel("Depth (km)")
ax2.set_title("Wadati–Benioff zone (events within 150 km of profile)",fontsize=10,pad=7)
ax2.text(0.015,0.06,"A",transform=ax2.transAxes,fontweight="bold",fontsize=9)
ax2.text(0.975,0.06,"A′",transform=ax2.transAxes,fontweight="bold",fontsize=9,ha="right")
for s in ax2.spines.values(): s.set_visible(True)
fig.savefig('/home/msseo/works/teleseismic-mt-ffi-pipeline/reports/kuril_2026/fig_kuril_tectonic.png',
            dpi=200,bbox_inches="tight")
print("saved; profile events:",sel.sum())
