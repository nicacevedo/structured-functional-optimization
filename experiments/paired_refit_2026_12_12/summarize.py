"""Summarize and validate completed checkpointed record sets; no timing inference."""
import pandas as pd,numpy as np
from pathlib import Path
P=Path(__file__).parent
x=pd.read_csv(P/'synthetic.csv');s=pd.read_csv(P/'sensitivity.csv');e=pd.read_csv(P/'exact_replay.csv');f=pd.read_csv(P/'finite.csv');q=pd.read_csv(P/'finite_sensitivity.csv');p=pd.read_csv(P/'public.csv');u=pd.read_csv(P/'public_sensitivity.csv')
assert [len(a) for a in [x,s,e,f,q,p,u]]==[12960,9720,48,132,528,30,60]
assert all(a.covered.all() for a in [x,s,e,f,q])
assert len(x[['case','n','rep']].drop_duplicates())==2160 and len(s[['case','n','rep']].drop_duplicates())==540
assert not x.duplicated(['case','n','rep','method']).any() and not s.duplicated(['case','n','rep','method']).any()
assert not q.duplicated(['seed','trees','n','rep','method']).any() and not u.duplicated(['case','seed','trees','method']).any()
for a,name in [(x,'synthetic'),(s,'sensitivity')]:
 a['favorable']=a.contrast<0
 a['separated']=a.expansion if name=='synthetic' else a.separated
 a.groupby(['favorable','n','method']).agg(reps=('bound','size'),median_bound=('bound','median'),coverage=('covered','mean'),expansion=('separated','sum')).reset_index().to_csv(P/(name+'_summary.csv'),index=False)
for a,name,keys in [(q,'finite',['n','method']),(u,'public',['case','method'])]:
 a['expansion']=a.paired<0;a['joint_expansion']=a.joint_upper<0;a['joint_refit']=a.joint_lower>0
 a.groupby(keys).agg(reps=('paired','size'),median_separate=('separate','median'),median_paired=('paired','median'),median_joint_upper=('joint_upper','median'),expansion=('expansion','sum'),joint_expansion=('joint_expansion','sum'),joint_refit=('joint_refit','sum')).reset_index().to_csv(P/(name+'_summary.csv'),index=False)
# The old-cap KL baseline is a replay of the earlier finite records, not new independent samples.
q0=q[q.method=='old_kl'].sort_values(['seed','trees','n','rep']);f0=f.sort_values(['seed','trees','n','rep']);assert np.allclose(q0.paired,f0.paired,atol=1e-12,rtol=0)
print('All seven record sets have the planned counts; scored records cover; old KL replay agrees.')
