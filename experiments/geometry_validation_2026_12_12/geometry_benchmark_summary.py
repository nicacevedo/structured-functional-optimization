"""Aggregate immutable raw records, validate counts, and write checksums."""
import os, glob, hashlib, json, platform, sys, zipfile, base64
import numpy as np,pandas as pd,scipy,sklearn,lightgbm
from scipy.stats import beta
os.chdir(os.path.dirname(os.path.abspath(__file__)))
def metrics(x,keys):
    x=x.copy();x['cover']=x.U+1e-9>=x.true_gap;x['excess']=x.U-x.true_gap;x['p05']=x.U<=.05;x['p10']=x.U<=.1;x['p25']=x.U<=.25;x['false25']=x.p25 & (x.true_gap>.25);x['vacuous']=x.U>=1-1e-10
    if 'fallback' not in x:x['fallback']=False
    if 'sandwich_fail' not in x:x['sandwich_fail']=0
    a=x.groupby(keys,dropna=False).agg(reps=('U','size'),median_true=('true_gap','median'),median_U=('U','median'),p90_U=('U',lambda z:z.quantile(.9)),median_excess=('excess','median'),coverage=('cover','mean'),useful_005=('p05','mean'),useful_010=('p10','mean'),useful_025=('p25','mean'),false_cert_025=('false25','sum'),fallback=('fallback','mean'),vacuous=('vacuous','mean'),sandwich_fail=('sandwich_fail','sum')).reset_index()
    k=np.rint(a.coverage*a.reps).astype(int);a['coverage_CP95_low']=np.where(k>0,beta.ppf(.025,k,a.reps-k+1),0.)
    return a
main=pd.concat([pd.read_csv(f).assign(group=f.split('_')[2]) for f in sorted(glob.glob('geometry_validation_*_raw.csv'))]+[pd.read_csv('refinement_baseline_raw.csv')],ignore_index=True)
assert len(main)==190400 and main[['geometry','n','m','rep']].drop_duplicates().shape[0]==13600
assert not main.duplicated(['geometry','n','m','seed','rep','method']).any()
assert main.groupby(['geometry','n','m','seed','rep']).method.nunique().eq(14).all()
a=metrics(main,['group','geometry','n','m','method']);a.to_csv('geometry_validation_by_case.csv',index=False,float_format='%.8g')
metrics(main,['group','n','m','method']).to_csv('geometry_validation_group_summary.csv',index=False,float_format='%.8g')
alloc=pd.read_csv('geometry_allocation_raw.csv');assert len(alloc)==36800;assert not alloc.duplicated(['geometry','n','m','seed','rep','method']).any();metrics(alloc,['geometry','n','m','method']).to_csv('geometry_allocation_summary.csv',index=False,float_format='%.8g')
stress=pd.concat([pd.read_csv(f) for f in sorted(glob.glob('trained_residual_*.csv'))]);assert len(stress)==16800;assert not stress.duplicated(['geometry','n','m','seed','rep','method']).any();metrics(stress,['geometry','n','m','method']).to_csv('trained_residual_summary.csv',index=False,float_format='%.8g')
port=pd.concat([pd.read_csv(f) for f in sorted(glob.glob('portfolio_*.csv')) if 'summary' not in f]);assert len(port)==1500;assert not port.duplicated(['geometry','scenario','n','m','seed','rep']).any();metrics(port.assign(method='portfolio'),['geometry','scenario','n','m','method']).to_csv('portfolio_summary.csv',index=False,float_format='%.8g')
print('main',len(main),'alloc',len(alloc),'stress',len(stress),'portfolio',len(port));print('main minimum coverage by method',main.assign(covered=main.U+1e-9>=main.true_gap).groupby('method').covered.mean().to_dict());print('stress gap>.25 false cert',int(((stress.true_gap>.25)&(stress.U<=.25)).sum()))
scripts=['geometry_validation_benchmark.py','geometry_allocation_benchmark.py','refinement_baseline_benchmark.py','geometry_stress_verification.py','trained_residual_stress.py','portfolio_benchmark.py','geometry_benchmark_summary.py']
summaries=['geometry_validation_by_case.csv','geometry_validation_group_summary.csv','geometry_allocation_summary.csv','trained_residual_summary.csv','portfolio_summary.csv','geometry_spectral_stress.csv','geometry_rank_stress.csv','geometry_algebra_stress.csv']
raw=sorted(glob.glob('geometry_validation_*_raw.csv')+glob.glob('trained_residual_*.csv')+glob.glob('portfolio_*.csv')+['geometry_allocation_raw.csv','refinement_baseline_raw.csv']);raw=[f for f in raw if f not in summaries]
deps=['weighted_geometry_pilot.py','amplification_verification.py','frozen_tree_geometry_pilot.py','rare_cycle_verification.py']
files=scripts+summaries+raw+deps
manifest={'date':'2026-12-12','status':'exploratory, not preregistered or independently reviewed','python':sys.version,'platform':platform.platform(),'numpy':np.__version__,'pandas':pd.__version__,'scipy':scipy.__version__,'sklearn':sklearn.__version__,'lightgbm':lightgbm.__version__,'threads':1,'audit_datasets':{'main':13600,'allocation':9200,'trained_residual':1200,'portfolio':1500,'portfolio_reused':1200},'main_method_audit_evaluations':190400,'spectral_validation_draws':420000,'algebra_draws':1000,'rank_draws':500,'raw_and_source_sha256':{f:hashlib.sha256(open(f,'rb').read()).hexdigest() for f in files}}
with open('geometry_benchmark_manifest.json','w') as f:json.dump(manifest,f,indent=2)
with zipfile.ZipFile('geometry_validation_experiments.zip','w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
    for f in files+['geometry_benchmark_manifest.json']:z.write(f)
# CSV transport of small files only; exact base64 content; raw records remain in downloadable archive.
import csv
with open('geometry_repo_transfer.csv','w',newline='') as f:
    w=csv.writer(f);w.writerow(['path','base64']);
    for p in scripts+summaries+['geometry_benchmark_manifest.json']:
        w.writerow(['experiments/geometry_validation_2026_12_12/'+p,base64.b64encode(open(p,'rb').read()).decode()])
print('archive sha256',hashlib.sha256(open('geometry_validation_experiments.zip','rb').read()).hexdigest())
