from pathlib import Path
import pandas as pd
P=Path(__file__).parent
x=pd.read_csv(P/'synthetic.csv');y=pd.read_csv(P/'public.csv');z=pd.read_csv(P/'finite_pool.csv');d=pd.read_csv(P/'dimension_summary.csv');v=pd.read_csv(P/'verification.csv')
assert len(x)==2160 and len(x.drop_duplicates(['case','n','m','rep']))==180
assert len(y)==360 and len(y.drop_duplicates(['case','seed','trees']))==30
assert len(z)==3240 and len(z.drop_duplicates(['case','replace','n','m','rep']))==720
assert x.covered.all() and z.covered.all() and v.ok.all() and len(v)==420
assert len(d)==72 and d.reps.sum()==144000
x.groupby(['corr','n','m','method']).agg(reps=('U','size'),median_U=('U','median'),coverage=('covered','mean'),separated=('separated','mean'),strict=('strict','mean')).reset_index().to_csv(P/'synthetic_summary.csv',index=False)
y.groupby(['case','method']).agg(reps=('U','size'),median_U=('U','median'),useful025=('U',lambda s:(s<=.025).mean()),useful05=('U',lambda s:(s<=.05).mean())).reset_index().to_csv(P/'public_summary.csv',index=False)
z.groupby(['replace','n','m','method']).agg(reps=('U','size'),median_U=('U','median'),coverage=('covered','mean'),useful025=('useful025','mean'),separated=('separated','mean')).reset_index().to_csv(P/'finite_summary.csv',index=False)
print('5400 scored learned-model evaluations; 900 unique draws; 360 unscored holdout evaluations; 144000 known-geometry evaluations')
