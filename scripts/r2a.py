import pandas as pd, numpy as np, geopandas as gpd, json, warnings
warnings.filterwarnings('ignore')
from sklearn.preprocessing import StandardScaler
from sklearn.cluster import KMeans
from sklearn.metrics import silhouette_score, davies_bouldin_score, calinski_harabasz_score, adjusted_rand_score as ARI, normalized_mutual_info_score as NMI
import libpysal, esda
F=['FPR','FAD','HPR','PCR','REF_RATIO','NFD_KM']; EA='EPSG:6933'
u=pd.read_excel('data/input/snapshot_unit_level.xlsx',sheet_name='Unit_level_labels')
g1=gpd.read_file('data/raw/geoboundaries_IDN_ADM1.geojson'); g2=gpd.read_file('data/raw/geoboundaries_IDN_ADM2.geojson')
p1=pd.read_csv('data/intermediate/population_ADM1.csv'); p2=pd.read_csv('data/intermediate/population_ADM2.csv')
def build(g,p,sc):
    d=g[['shapeID','geometry']].merge(u[u.scenario==sc],on='shapeID',how='inner').merge(p[['shapeID','pop_all_touched','pop_cell_centre']],on='shapeID')
    assert len(d)==len(g)
    assert np.allclose(d.pop_all_touched,d.population_wp2020,rtol=1e-6)
    return gpd.GeoDataFrame(d,geometry='geometry',crs=g.crs)
A1=build(g1,p1,'ADM1_province'); A2=build(g2,p2,'ADM2_district')
def recompute(d,pop):
    o=d.copy(); P=o[pop]
    o['FPR']=o.facility_count/P*1e5; o['HPR']=o.hospital_count/P*1e5; o['PCR']=o.primary_care_count/P*1e5
    return o
def kscan(d):
    X=StandardScaler().fit_transform(d[F].replace([np.inf,-np.inf],np.nan).fillna(0)); rows=[];labs={}
    for k in range(2,9):
        l=KMeans(k,n_init=30,random_state=42).fit_predict(X); labs[k]=l
        rows.append([k,silhouette_score(X,l),davies_bouldin_score(X,l),calinski_harabasz_score(X,l)])
    t=pd.DataFrame(rows,columns=['K','Sil','DB','CH']); bk=int(t.sort_values(['Sil','K'],ascending=[False,True]).iloc[0].K)
    return t,bk,labs[bk]
R={}
C1=recompute(A1,'pop_cell_centre'); C2=recompute(A2,'pop_cell_centre')
for nm,d,orig in [('ADM1',C1,A1),('ADM2',C2,A2)]:
    t,bk,l=kscan(d); d['cluster_cc']=l
    R[nm+'_cc']={'pop_total':float(d.pop_cell_centre.sum()),'K':bk,'sil':float(t.set_index('K').loc[bk,'Sil']),'db':float(t.set_index('K').loc[bk,'DB']),
      'ARI_vs_original':float(ARI(orig.cluster,l)),'sizes':pd.Series(l).value_counts().sort_index().tolist(),
      'unit_pop_change_median_pct':float(((d.pop_cell_centre/d.pop_all_touched-1)*100).median()),
      'unit_pop_change_p95_pct':float(((d.pop_cell_centre/d.pop_all_touched-1)*100).quantile(.05)),
      'FPR_mean':float(d.FPR.mean()),'FPR_median':float(d.FPR.median()),'FPR_max':float(d.FPR.max())}
    t.to_csv(f'outputs/kscan_cc_{nm}.csv',index=False)
    # rank stability
    from scipy.stats import spearmanr
    R[nm+'_cc']['rho_FPR_vs_orig']=float(spearmanr(d.FPR,orig.FPR).statistic)
# cross-resolution (centroid within)
def cross(a1,a2,c1,c2):
    cen=a2[['shapeID',c2,'geometry']].to_crs(EA); cen['geometry']=cen.centroid; cen=cen.to_crs(a1.crs)
    j=gpd.sjoin(cen,a1[[c1,'geometry']].rename(columns={c1:'p_cl'}),predicate='within',how='inner')
    return len(j),ARI(j.p_cl,j[c2]),NMI(j.p_cl,j[c2])
R['cross_orig']=cross(A1,A2,'cluster','cluster'); R['cross_cc']=cross(C1,C2,'cluster_cc','cluster_cc')
# parent province for ADM2 via largest overlap (representative point)
rp=A2[['shapeID','unit_name','cluster','geometry']].copy(); rp['geometry']=rp.representative_point()
par=gpd.sjoin(rp,A1[['unit_name','geometry']].rename(columns={'unit_name':'province'}),predicate='within',how='left')
par=par.drop_duplicates('shapeID'); print('no parent',par.province.isna().sum())
miss=par.province.isna()
if miss.any():
    near=gpd.sjoin_nearest(rp[rp.shapeID.isin(par[miss].shapeID)].to_crs(EA),A1[['unit_name','geometry']].rename(columns={'unit_name':'province'}).to_crs(EA))
    par.loc[miss,'province']=par.loc[miss,'shapeID'].map(dict(zip(near.shapeID,near.province)))
IG={'Sumatra':['Aceh','North Sumatra','West Sumatra','Riau','Jambi','South Sumatra','Bengkulu','Lampung','Bangka-Belitung Islands','Riau Islands'],
 'Java':['Jakarta Special Capital Region','West Java','Central Java','Special Region of Yogyakarta','East Java','Banten'],
 'Bali–Nusa Tenggara':['Bali','West Nusa Tenggara','East Nusa Tenggara'],'Kalimantan':['West Kalimantan','Central Kalimantan','South Kalimantan','East Kalimantan','North Kalimantan'],
 'Sulawesi':['North Sulawesi','Central Sulawesi','South Sulawesi','Southeast Sulawesi','Gorontalo','West Sulawesi'],'Maluku':['Maluku','North Maluku'],'Papua':['Papua','West Papua']}
ig={p:k for k,v in IG.items() for p in v}; par['island']=par.province.map(ig); assert par.island.notna().all()
par[['shapeID','unit_name','province','island']].to_csv('outputs/adm2_parent.csv',index=False)
A2=A2.merge(par[['shapeID','province','island']],on='shapeID')
R['adm2_cluster1_by_island']=A2[A2.cluster==1].island.value_counts().to_dict()
R['adm2_cluster1_by_prov']=A2[A2.cluster==1].province.value_counts().to_dict()
R['adm2_zero_by_island']=A2[A2.facility_count==0].island.value_counts().to_dict()
R['adm2_units_by_island']=A2.island.value_counts().to_dict()
# Moran sensitivity
def moran(d,var,w):
    w.transform='r'; m=esda.Moran(d[var].values,w,permutations=999,seed=1) if 'seed' in esda.Moran.__init__.__code__.co_varnames else esda.Moran(d[var].values,w,permutations=999)
    return float(m.I),float(m.p_sim)
np.random.seed(1)
mor=[]
for nm,d in [('ADM1',A1),('ADM2',A2),('ADM1_cc',C1),('ADM2_cc',C2)]:
    dd=d.reset_index(drop=True); cen=dd.to_crs(EA).centroid
    pts=np.column_stack([cen.x,cen.y])
    wq=libpysal.weights.Queen.from_dataframe(dd,use_index=False,silence_warnings=True)
    isl=len(wq.islands)
    ws={'Queen':wq}
    for k in ([4,6]): ws[f'kNN{k}']=libpysal.weights.KNN(pts,k=k)
    thr=libpysal.weights.min_threshold_distance(pts); ws['DistBand']=libpysal.weights.DistanceBand(pts,threshold=thr*1.0001,binary=True,silence_warnings=True)
    for wn,w in ws.items():
        for v in ['FPR','NFD_KM']:
            I,p=moran(dd,v,w); mor.append([nm,wn,v,I,p,isl if wn=='Queen' else 0, round(thr/1000,1) if wn=='DistBand' else None])
mor=pd.DataFrame(mor,columns=['level','weights','var','I','p','queen_islands','band_km']); mor.to_csv('outputs/moran_sens.csv',index=False)
print(mor.round(3).to_string())
A1.drop(columns='geometry').to_csv('outputs/A1.csv',index=False); A2.drop(columns='geometry').to_csv('outputs/A2.csv',index=False)
C1[['shapeID','cluster_cc','FPR','HPR','PCR']].to_csv('outputs/C1.csv',index=False); C2[['shapeID','cluster_cc','FPR','HPR','PCR']].to_csv('outputs/C2.csv',index=False)
json.dump(R,open('outputs/r2_numbers.json','w'),indent=1,default=float)
print(json.dumps(R,indent=1,default=float))
