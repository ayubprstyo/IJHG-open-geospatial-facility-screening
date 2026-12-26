import geopandas as gpd, pandas as pd, numpy as np, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
A1=pd.read_csv('outputs/A1_final.csv'); A2=pd.read_csv('outputs/A2_final.csv')
g1=gpd.read_file('data/raw/geoboundaries_IDN_ADM1.geojson')[['shapeID','geometry']].merge(A1,on='shapeID')
g2=gpd.read_file('data/raw/geoboundaries_IDN_ADM2.geojson')[['shapeID','geometry']].merge(A2,on='shapeID')
for g in (g1,g2): g['geometry']=g.geometry.simplify(0.01,preserve_topology=True)
ne=gpd.read_file('data/raw/naturalearth/naturalearth_lowres.shp'); ne=ne[ne.name!='Indonesia']
SEA='#e9eef3'; LAND='#d6d4cf'; NODATA='#bdbbb5'; TXT='#0b0b0b'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9})
def base(ax):
    ax.set_facecolor(SEA); ne.plot(ax=ax,color=LAND,edgecolor='white',linewidth=0.3)
    ax.set_xlim(94.5,141.5); ax.set_ylim(-11.5,6.5); ax.set_xticks([]); ax.set_yticks([]); ax.set_xlabel(''); ax.set_ylabel('')
    for s in ax.spines.values(): s.set_color('#999'); s.set_linewidth(0.5)
    # scale bar ~ 500 km at equator ~ 4.5 deg
    ax.plot([96,100.5],[-10.6,-10.6],color=TXT,lw=2); ax.text(98.25,-10.35,'500 km',ha='center',fontsize=7)
    ax.annotate('N',xy=(140.3,5.6),xytext=(140.3,3.6),ha='center',fontsize=8,arrowprops=dict(arrowstyle='-|>',color=TXT,lw=1))
BLUES=['#cde2fb','#86b6ef','#3987e5','#1c5cab','#0d366b']
def choropleth(g,fname,lev):
    fig,ax=plt.subplots(figsize=(10,5.6)); base(ax)
    pos=g[g.facility_count>0].copy(); zero=g[g.facility_count==0]
    q=np.quantile(pos.FPR,[0,.2,.4,.6,.8,1.0]); q[0]=0; q[-1]=pos.FPR.max()+1e-9
    pos['cls']=pd.cut(pos.FPR,q,labels=False,include_lowest=True)
    for i,c in enumerate(BLUES): pos[pos.cls==i].plot(ax=ax,color=c,edgecolor='white',linewidth=0.15 if lev=='ADM2' else 0.4)
    h=[]
    if len(zero): zero.plot(ax=ax,color=NODATA,edgecolor='white',linewidth=0.15,hatch='////'); h.append(Patch(facecolor=NODATA,hatch='////',edgecolor='white',label=f'0 – no mapped facilities ({len(zero)})'))
    lo=q[:-1]; hi=q[1:]
    for i,c in enumerate(BLUES): h.append(Patch(facecolor=c,label=f'{lo[i] if i else pos.FPR.min():.2f} – {hi[i]:.2f}  ({(pos.cls==i).sum()})'))
    h.append(Patch(facecolor=LAND,label='Outside Indonesia'))
    ax.legend(handles=h,title='Facilities per 100,000\n(quintiles of units with ≥1 facility)',loc='upper center',bbox_to_anchor=(0.5,-0.02),ncol=4,fontsize=7,title_fontsize=7.5,frameon=False,framealpha=0.95,edgecolor='#ccc')
    ax.set_xlabel(''); ax.set_ylabel('')
    fig.savefig(fname,dpi=300,bbox_inches='tight'); plt.close(fig)
choropleth(g1,'figures/Figure3_FPR_ADM1.png','ADM1'); choropleth(g2,'figures/Figure4_FPR_ADM2.png','ADM2')
CAT=['#2a78d6','#eb6834','#1baf7a']
def clmap(g,labels,fname,lw):
    fig,ax=plt.subplots(figsize=(10,5.6)); base(ax); h=[]
    for c,(lab,col) in labels.items():
        s=g[g.cl==c]; s.plot(ax=ax,color=col,edgecolor={0:'white',1:'#9a3a12',2:'#0b6e4f'}[c],linewidth=(lw if c==0 else 0.5)); h.append(Patch(facecolor=col,label=f'{lab} (n = {len(s)})'))
    h.append(Patch(facecolor=LAND,label='Outside Indonesia'))
    ax.legend(handles=h,loc='upper center',bbox_to_anchor=(0.5,-0.02),ncol=2,fontsize=7.5,frameon=False,framealpha=0.95,edgecolor='#ccc')
    ax.set_xlabel(''); ax.set_ylabel('')
    fig.savefig(fname,dpi=300,bbox_inches='tight'); plt.close(fig)
clmap(g1,{0:('Mixed/low open-data availability',CAT[0]),1:('Referral-centred outlier (Maluku)',CAT[1]),2:('Facility-concentrated / high mapping intensity',CAT[2])},'figures/Figure5_clusters_ADM1.png',0.4)
clmap(g2,{0:('Lower open-data availability / higher distance proxy',CAT[0]),1:('Facility-concentrated / high mapping intensity',CAT[2])},'figures/Figure6_clusters_ADM2.png',0.15)
print('done')
