import pandas as pd, numpy as np, json
from scipy.stats import spearmanr
u=pd.read_excel('data/input/snapshot_unit_level.xlsx',sheet_name='Unit_level_labels')
a=u[u.scenario=='ADM1_province'].copy()
m=pd.read_csv('data/input/moh_counts_2022.csv')
d=a.merge(m,left_on='unit_name',right_on='prov',how='left'); assert d.prov.notna().all()
d['hosp_cov']=d.hospital_count/d.hospitals
d['pc_vs_pusk']=d.primary_care_count/d.puskesmas
d['off_rate']=(d.hospitals+d.puskesmas)/d.population_wp2020*1e5
d['osm_rate']=(d.hospital_count+d.primary_care_count)/d.population_wp2020*1e5
r={}
r['national']={'osm_hosp':int(d.hospital_count.sum()),'moh_hosp':int(d.hospitals.sum()),'hosp_ratio':d.hospital_count.sum()/d.hospitals.sum(),
 'osm_pc':int(d.primary_care_count.sum()),'moh_pusk':int(d.puskesmas.sum()),'pc_ratio_pusk':d.primary_care_count.sum()/d.puskesmas.sum(),
 'moh_pusk_plus_klinik':10374+11460,'pc_ratio_pusk_klinik':d.primary_care_count.sum()/(10374+11460)}
r['prov_hosp_cov']={'median':d.hosp_cov.median(),'min':d.hosp_cov.min(),'max':d.hosp_cov.max(),'min_prov':d.loc[d.hosp_cov.idxmin(),'unit_name'],'max_prov':d.loc[d.hosp_cov.idxmax(),'unit_name']}
r['prov_pc_vs_pusk']={'median':d.pc_vs_pusk.median(),'min':d.pc_vs_pusk.min(),'max':d.pc_vs_pusk.max(),'min_prov':d.loc[d.pc_vs_pusk.idxmin(),'unit_name'],'max_prov':d.loc[d.pc_vs_pusk.idxmax(),'unit_name']}
for x,y,k in [('hospital_count','hospitals','rho_hosp_counts'),('primary_care_count','puskesmas','rho_pc_pusk_counts'),('osm_rate','off_rate','rho_rates'),('FPR','off_rate','rho_FPR_offrate'),('FPR','hosp_cov','rho_FPR_hospcov')]:
    s=spearmanr(d[x],d[y]); r[k]={'rho':s.statistic,'p':s.pvalue}
d[['unit_name','hospital_count','hospitals','hosp_cov','primary_care_count','puskesmas','pc_vs_pusk','FPR','off_rate','cluster']].sort_values('hosp_cov').to_csv('outputs/benchmark_province.csv',index=False)
json.dump(r,open('outputs/benchmark.json','w'),indent=1,default=float)
print(json.dumps(r,indent=1,default=lambda v: round(float(v),3)))
print(d[['unit_name','hospital_count','hospitals','hosp_cov','primary_care_count','puskesmas','pc_vs_pusk']].sort_values('hosp_cov').round(2).to_string())
