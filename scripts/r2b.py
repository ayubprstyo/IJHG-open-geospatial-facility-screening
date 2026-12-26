import pandas as pd, numpy as np, geopandas as gpd, json, warnings, glob
warnings.filterwarnings('ignore')
from sklearn.preprocessing import StandardScaler
from sklearn.cluster import KMeans
from sklearn.metrics import silhouette_score, davies_bouldin_score, calinski_harabasz_score, adjusted_rand_score as ARI, normalized_mutual_info_score as NMI
from scipy.stats import spearmanr
import libpysal, esda
F=['FPR','FAD','HPR','PCR','REF_RATIO','NFD_KM']; EA='EPSG:6933'
A1=pd.read_csv('outputs/A1.csv'); A2=pd.read_csv('outputs/A2.csv')
for d in (A1,A2):
    P=d.pop_cell_centre; d['FPR']=d.facility_count/P*1e5; d['HPR']=d.hospital_count/P*1e5; d['PCR']=d.primary_care_count/P*1e5
def kscan(d,ks=range(2,9)):
    X=StandardScaler().fit_transform(d[F].fillna(0)); rows=[];labs={}
    for k in ks:
        l=KMeans(k,n_init=30,random_state=42).fit_predict(X); labs[k]=l
        rows.append([k,silhouette_score(X,l),davies_bouldin_score(X,l),calinski_harabasz_score(X,l)])
    t=pd.DataFrame(rows,columns=['K','Silhouette','Davies_Bouldin','Calinski_Harabasz']); bk=int(t.sort_values(['Silhouette','K'],ascending=[False,True]).iloc[0].K)
    t['Selected']=t.K==bk; return t,bk,labs[bk]
R={}
T={}
for nm,d in [('ADM1',A1),('ADM2',A2)]:
    t,bk,l=kscan(d); d['cl_raw']=l; t.insert(0,'Level',nm); T[nm]=t
# align labels to original numbering (majority mapping)
for d in (A1,A2):
    mp=pd.crosstab(d.cl_raw,d.cluster).idxmax(axis=1).to_dict(); d['cl']=d.cl_raw.map(mp)
pd.concat(T.values()).to_csv('outputs/AppendixA_kscan.csv',index=False)
R['K']={nm:T[nm][T[nm].Selected].round(3).to_dict('records')[0] for nm in T}
R['ARI_vs_orig']={'ADM1':ARI(A1.cluster,A1.cl),'ADM2':ARI(A2.cluster,A2.cl)}
R['changed_adm2']=A2.loc[A2.cluster!=A2.cl,['unit_name','province','cluster','cl']].to_dict('records')
# descriptives
desc=[]
for nm,d in [('ADM1',A1),('ADM2',A2)]:
    for f in F:
        x=d[f]; desc.append([nm,f,x.mean(),x.std(),x.median(),x.quantile(.25),x.quantile(.75),x.min(),x.max()])
pd.DataFrame(desc,columns=['Level','Indicator','Mean','SD','Median','Q1','Q3','Min','Max']).to_csv('outputs/desc_cc.csv',index=False)
R['pop']={'ADM1':A1.pop_cell_centre.sum(),'ADM2':A2.pop_cell_centre.sum(),'ADM1_at':A1.pop_all_touched.sum(),'ADM2_at':A2.pop_all_touched.sum()}
# profiles
prof=[]
for nm,d in [('ADM1',A1),('ADM2',A2)]:
    for c,g in d.groupby('cl'):
        mem='; '.join(sorted(g.unit_name)) if nm=='ADM1' else '; '.join(f'{k} {v}' for k,v in g.island.value_counts().items())
        prof.append([nm,c,len(g),g.pop_cell_centre.sum()/1e6]+[g[f].mean() for f in F]+[int((g.facility_count==0).sum()),mem])
prof=pd.DataFrame(prof,columns=['Level','Cluster','Units','Pop_M']+F+['Zero_fac','Members']); prof.to_csv('outputs/profiles_cc.csv',index=False)
# cross-resolution using parent mapping (ADM1 cluster of parent province)
pc=dict(zip(A1.unit_name,A1.cl)); A2['parent_cl']=A2.province.map(pc)
R['cross_parent_all519']={'ARI':ARI(A2.parent_cl,A2.cl),'NMI':NMI(A2.parent_cl,A2.cl)}
# perturbation (cell-centre pop)
rng=np.random.default_rng(2026); pert=[]
for nm,d,k in [('ADM1',A1,3),('ADM2',A2,2)]:
    d=d.reset_index(drop=True); base=d.cl.values; oth=(d.facility_count-d.hospital_count-d.primary_care_count).values
    P=d.pop_cell_centre.values; A=d.area_km2.values
    for sc,lo,hi in [('±10%',0.9,1.1),('±20%',0.8,1.2),('Under-mapping −20% to 0%',0.8,1.0)]:
        ar=[];ks=[]
        for rep in range(200):
            f=rng.uniform(lo,hi,len(d))
            if hi<=1: h=rng.binomial(d.hospital_count.values,f); p=rng.binomial(d.primary_care_count.values,f); o=rng.binomial(oth,f)
            else: h=np.round(d.hospital_count.values*f); p=np.round(d.primary_care_count.values*f); o=np.round(oth*f)
            fac=h+p+o
            X=np.column_stack([fac/P*1e5,fac/A,h/P*1e5,p/P*1e5,np.where(p>0,h/np.maximum(p,1),0),d.NFD_KM.values])
            X=StandardScaler().fit_transform(X)
            ar.append(ARI(base,KMeans(k,n_init=10,random_state=rep).fit_predict(X)))
            s={kk:silhouette_score(X,KMeans(kk,n_init=10,random_state=rep).fit_predict(X)) for kk in range(2,9)}; ks.append(max(s,key=s.get))
        ar=np.array(ar); pert.append([nm,sc,np.median(ar),np.percentile(ar,5),(ar>=0.8).mean(),np.mean(np.array(ks)==k)])
pert=pd.DataFrame(pert,columns=['Level','Perturbation','ARI_median','ARI_p5','Share_ARI_ge_0.8','Share_same_K']); pert.to_csv('outputs/perturbation_cc.csv',index=False)
# benchmark
m=pd.read_csv('data/input/moh_counts_2022.csv'); b=A1.merge(m,left_on='unit_name',right_on='prov')
b['off_rate']=(b.hospitals+b.puskesmas)/b.pop_cell_centre*1e5; b['osm_rate']=(b.hospital_count+b.primary_care_count)/b.pop_cell_centre*1e5
b['hosp_cov']=b.hospital_count/b.hospitals; b['pc_ratio']=b.primary_care_count/b.puskesmas
B={'hosp_nat':b.hospital_count.sum()/b.hospitals.sum(),'pc_pusk_nat':b.primary_care_count.sum()/b.puskesmas.sum(),'pc_pusk_klinik_nat':b.primary_care_count.sum()/(10374+11460)}
for x,y,k in [('hospital_count','hospitals','counts_hosp'),('primary_care_count','puskesmas','counts_pc'),('osm_rate','off_rate','rates'),('FPR','off_rate','FPR_off'),('FPR','hosp_cov','FPR_cov')]:
    s=spearmanr(b[x],b[y]); B[k]=[s.statistic,s.pvalue]
B['cov_median']=b.hosp_cov.median(); B['cov_q']=[b.hosp_cov.quantile(.25),b.hosp_cov.quantile(.75)]; B['cov_over1']=b.loc[b.hosp_cov>1,'unit_name'].tolist()
B['cov_cluster']=b.groupby('cl').hosp_cov.median().to_dict(); B['pc_cluster']=b.groupby('cl').pc_ratio.median().to_dict()
R['bench']=B; b[['unit_name','hospital_count','hospitals','hosp_cov','primary_care_count','puskesmas','pc_ratio','FPR','off_rate','cl']].to_csv('outputs/bench_cc.csv',index=False)
# 38 provinces
NEW={'Papua Selatan':['Merauke','Boven Digoel','Mappi','Asmat'],
 'Papua Tengah':['Nabire','Puncak Jaya','Paniai','Mimika','Puncak','Dogiyai','Intan Jaya','Deiyai'],
 'Papua Pegunungan':['Jayawijaya','Pegunungan Bintang','Yahukimo','Tolikara','Mamberamo Tengah','Yalimo','Lanny Jaya','Nduga'],
 'Papua Barat Daya':['Sorong','Kota Sorong','Raja Ampat','Sorong Selatan','Maybrat','Tambrauw']}
nm2={n:p for p,v in NEW.items() for n in v}
A2['prov38']=[nm2.get(n,p) for n,p in zip(A2.unit_name,A2.province)]
g2=gpd.read_file('data/raw/geoboundaries_IDN_ADM2.geojson')[['shapeID','geometry']].merge(A2[['shapeID','prov38','facility_count','hospital_count','primary_care_count','pop_cell_centre','area_km2']],on='shapeID')
P38=g2.dissolve('prov38',aggfunc='sum').reset_index(); assert len(P38)==38
# NFD for 38 from current OSM points (classified as in original code)
fac=gpd.read_file(glob.glob('data/raw/hotosm_current/*.geojson')[0]); fac=fac[fac.geom_type=='Point'].to_crs(EA)
cen=P38.to_crs(EA).copy(); cen['geometry']=cen.centroid
nn=gpd.sjoin_nearest(cen[['prov38','geometry']],fac[['geometry']],distance_col='d').drop_duplicates('prov38')
P38['NFD_cur']=P38.prov38.map(dict(zip(nn.prov38,nn.d/1000)))
# check current-point NFD vs original NFD for 34 provinces (same method on ADM1)
g1=gpd.read_file('data/raw/geoboundaries_IDN_ADM1.geojson')[['shapeID','geometry']].to_crs(EA); g1['geometry']=g1.centroid
n1=gpd.sjoin_nearest(g1,fac[['geometry']],distance_col='d').drop_duplicates('shapeID'); cmp=A1.merge(n1[['shapeID','d']],on='shapeID')
R['nfd_check']={'spearman':spearmanr(cmp.NFD_KM,cmp.d/1000).statistic,'median_abs_diff_km':float((cmp.NFD_KM-cmp.d/1000).abs().median())}
orig_nfd=dict(zip(A1.unit_name,A1.NFD_KM))
P38['NFD_KM']=[orig_nfd.get(p,v) for p,v in zip(P38.prov38,P38.NFD_cur)]  # keep original NFD for unchanged provinces
P=P38.pop_cell_centre; P38['FPR']=P38.facility_count/P*1e5; P38['FAD']=P38.facility_count/P38.area_km2; P38['HPR']=P38.hospital_count/P*1e5; P38['PCR']=P38.primary_care_count/P*1e5
P38['REF_RATIO']=np.where(P38.primary_care_count>0,P38.hospital_count/P38.primary_care_count.clip(lower=1),0)
t38,k38,l38=kscan(P38); P38['cl38']=l38; t38.to_csv('outputs/kscan_38.csv',index=False)
same=P38.merge(A1[['unit_name','cl']],left_on='prov38',right_on='unit_name',how='inner')
A2['cl38_parent']=A2.prov38.map(dict(zip(P38.prov38,P38.cl38)))
R['p38']={'K':k38,'sil':float(t38[t38.Selected].Silhouette.iloc[0]),'sizes':pd.Series(l38).value_counts().to_dict(),
 'ARI_unchanged32_vs34':ARI(same.cl,same.cl38),'cross_ARI':ARI(A2.cl38_parent,A2.cl),'cross_NMI':NMI(A2.cl38_parent,A2.cl),
 'members':{int(c):sorted(g.prov38) for c,g in P38.groupby('cl38') if len(g)<10},
 'new_prov':P38[P38.prov38.isin(list(NEW)+['Papua','West Papua'])][['prov38','facility_count','FPR','NFD_KM','cl38']].round(2).to_dict('records')}
cen38=np.column_stack([cen.geometry.x,cen.geometry.y]); w=libpysal.weights.KNN(cen38,k=6); w.transform='r'
np.random.seed(7); R['p38']['moran_knn6']={v:[float(esda.Moran(P38[v].values,w,permutations=999).I),float(esda.Moran(P38[v].values,w,permutations=999).p_sim)] for v in ['FPR','NFD_KM']}
# corrected Queen Moran main values (seeded)
gg=gpd.read_file('data/raw/geoboundaries_IDN_ADM2.geojson')[['shapeID','geometry']].merge(A2[['shapeID','FPR','NFD_KM']],on='shapeID').reset_index(drop=True)
g1b=gpd.read_file('data/raw/geoboundaries_IDN_ADM1.geojson')[['shapeID','geometry']].merge(A1[['shapeID','FPR','NFD_KM']],on='shapeID').reset_index(drop=True)
np.random.seed(11); R['moran_queen_cc']={}
for nm,g in [('ADM1',g1b),('ADM2',gg)]:
    wq=libpysal.weights.Queen.from_dataframe(g,use_index=False,silence_warnings=True); wq.transform='r'
    for v in ['FPR','NFD_KM']:
        mm=esda.Moran(g[v].values,wq,permutations=999); R['moran_queen_cc'][f'{nm}_{v}']=[float(mm.I),float(mm.p_sim)]
A1.to_csv('outputs/A1_final.csv',index=False); A2.to_csv('outputs/A2_final.csv',index=False); P38.drop(columns='geometry').to_csv('outputs/P38.csv',index=False)
json.dump(R,open('outputs/final_numbers.json','w'),indent=1,default=lambda v: v.item() if hasattr(v,'item') else str(v))
print(json.dumps(R,indent=1,default=lambda v: round(float(v),4) if hasattr(v,'item') else str(v)))
print(prof.round(3).to_string()); print(pert.round(3).to_string()); print(pd.concat(T.values()).round(3).to_string())
