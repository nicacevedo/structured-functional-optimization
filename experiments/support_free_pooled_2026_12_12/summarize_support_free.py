"""Join the two occupancy batches and summarize; validate method record counts."""
import pandas as pd
from pathlib import Path
p=Path('/mnt/data')
a=pd.concat([pd.read_csv(p/f'occupancy_joint_{g}_0_9.csv') for g in ('circuit','tree')],ignore_index=True);assert len(a)==5400 and not a.duplicated(['case','n','m','rep','method']).any();a.to_csv(p/'occupancy_joint_raw.csv',index=False)
a.groupby(['case','n','m','method']).agg(median_U=('U','median'),coverage=('coverage','mean'),useful=('useful','mean'),median_qmass=('qmass','median'),localized=('lam',lambda x:(x>0).mean()),geometry_coverage=('geometry_ok','mean')).reset_index().to_csv(p/'occupancy_joint_summary.csv',index=False)
for f,num in [('control_variate_raw.csv',4800),('aggregate_variance_raw.csv',3600),('overlap_consistency_raw.csv',2940),('observed_exact_basis.csv',90)]:assert len(pd.read_csv(p/f))==num,f
c=pd.read_csv(p/'control_variate_raw.csv');g=pd.read_csv(p/'aggregate_variance_raw.csv');keys=['case','n','m','t','rep'];assert set(map(tuple,c[keys].to_numpy()))==set(map(tuple,g[keys].to_numpy()))
