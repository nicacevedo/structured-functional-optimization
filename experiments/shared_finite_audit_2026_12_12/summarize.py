import pandas as pd
f=pd.read_csv('finite.csv');assert len(f)==2448 and len(f[['seed','trees','n','m','rep']].drop_duplicates())==306
f.groupby(['n','m','method']).agg(reps=('U','size'),median_U=('U','median'),useful025=('useful025','mean'),coverage=('covered','mean'),median_seconds=('seconds','median')).reset_index().to_csv('finite_summary.csv',index=False)
d=pd.read_csv('dimension.csv');assert len(d)==8000
d['mean_excess']=d.mean_U-d.Q;d['quad_excess']=d.quad_U-d.Q;d['iid_bias']=d['T']-d.Q;d['fp_bias']=d.Tfp-d.Q
d.groupby(['P','d','signal','n']).agg(reps=('Q','size'),Q=('Q','mean'),median_mean_excess=('mean_excess','median'),median_quad_excess=('quad_excess','median'),mean_iid_bias=('iid_bias','mean'),mean_fp_bias=('fp_bias','mean'),mean_coverage=('mean_cover','mean'),quad_coverage=('quad_cover','mean')).reset_index().to_csv('dimension_summary.csv',index=False)
