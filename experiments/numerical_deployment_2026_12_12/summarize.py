"""Summarize complete checkpointed experiment records, verify uniqueness/counts."""
from pathlib import Path
import pandas as pd,numpy as np,json,ast
P=Path(__file__).parent

def combine(pattern):return pd.concat([pd.read_csv(f) for f in sorted(P.glob(pattern))],ignore_index=True)
def agg(x,keys):
    x=x.copy();x['covered']=np.where(x.true_gap.notna(),x.U+1e-10>=x.true_gap,np.nan);x['width']=x.U-x.true_gap;x['useful025']=x.U<=.025;x['useful05']=x.U<=.05;x['useful01']=x.U<=.01;x['relative10']=np.where(x.risk.notna(),x.U<=.1*x.risk,np.nan) if 'risk' in x else np.nan
    return x.groupby(keys,dropna=False).agg(reps=('U','size'),median_U=('U','median'),median_width=('width','median'),coverage=('covered','mean'),useful025=('useful025','mean'),useful05=('useful05','mean'),useful01=('useful01','mean'),relative10_oracle=('relative10','mean'),median_seconds=('seconds','median') if 'seconds' in x else ('U',lambda u: np.nan)).reset_index()
def main():
    S=combine('synth_[0-9]*.csv');SP=combine('synthpop_[0-9]*.csv');P0=combine('public_[0-9]*.csv');PP=combine('publicpop_[0-9]*.csv');I=pd.read_csv(P/'interaction_raw.csv');D=combine('deep_leaf_stress_[0-9]*.csv');E=pd.read_csv(P/'adverse_verified_raw.csv');A=pd.concat([pd.read_csv(P/'action_raw.csv'),pd.read_csv(P/'action_allocation_raw.csv')]);PA=pd.read_csv(P/'public_action_onepass.csv');
    # Checkpoint files have disjoint case IDs, except intentionally repeated method rows.
    for x,key,num in [(S,['case','n','m','rep','method'],2232),(P0,['case','n','m','rep','split','method'],1140),(I,['case','n','m','rep','method'],12240),(D,['case','n','m','method'],40),(E,['k','scenario','n','m','rep','method'],4800),(A,['case','n','m','rep'],7200),(PA,['case'],30)]:assert len(x)==num and not x.duplicated(key).any(),(len(x),num)
    assert SP.case.nunique()==24 and PP.case.nunique()==30
    S['family']=S.case.str.extract(r'_(high|low)_');S['depth']=S.case.str.extract(r'_d(\d+)');P0['dataset']=P0.case.str.split('_d').str[0];I['depth']=I.case.str.extract(r'_d(\d+)');
    agg(S,['family','depth','n','m','method']).to_csv(P/'synthetic_summary.csv',index=False);agg(S,['case','n','m','method']).to_csv(P/'synthetic_by_case.csv',index=False);SP.to_csv(P/'synthetic_populations.csv',index=False);PP.to_csv(P/'public_populations.csv',index=False)
    agg(P0,['split','n','m','method']).to_csv(P/'public_summary.csv',index=False);agg(P0,['split','dataset','method']).to_csv(P/'public_by_dataset.csv',index=False);agg(P0,['case','split','n','m','method']).to_csv(P/'public_by_case.csv',index=False)
    agg(I,['depth','n','m','method']).to_csv(P/'interaction_summary.csv',index=False);agg(I,['case','n','m','method']).to_csv(P/'interaction_by_case.csv',index=False)
    D.to_csv(P/'deep_summary.csv',index=False);agg(E,['k','scenario','n','m','method']).drop(columns=['median_seconds','relative10_oracle']).to_csv(P/'adverse_summary.csv',index=False)
    for key,fn in [(['n','m'],'action_summary.csv'),(['case','n','m'],'action_by_case.csv')]:
        A.groupby(key).agg(reps=('rep','size'),median_U=('U_existing','median'),median_L=('L_candidate','median'),separation=('action_separated','mean'),strict=('strict_decision','mean'),joint_coverage=('joint_coverage','mean'),median_seconds=('seconds','median')).reset_index().to_csv(P/fn,index=False)
    PA.groupby('dataset').agg(models=('case','size'),n=('n','median'),median_risk=('risk','median'),median_energy=('energy_U','median'),median_pooled=('pooled_U','median'),median_portfolio=('portfolio_U','median'),median_empirical_gain=('candidate_empirical','median'),median_L=('candidate_L','median'),stop05=('stop05','sum'),stop025=('stop025','sum'),separated=('separated','sum')).reset_index().to_csv(P/'public_action_summary.csv',index=False)
    nfail=sum(int(((x.true_gap.notna())&(x.U+1e-10<x.true_gap)).sum()) for x in [S,P0,I,D,E]);nknown=sum(int(x.true_gap.notna().sum()) for x in [S,P0,I,D,E]);print('individual bounds',len(S)+len(P0)+len(I)+len(D)+len(E),'known target',nknown,'failure',nfail,'action pairs',len(A),'public portfolios',len(PA))
    print('public onepass',P0[P0.split=='onepass'].groupby('method').U.agg(['median',lambda x:sum(x<=.05)]));print('public replay',P0[P0.split=='empirical_replay'].groupby(['n','method']).U.median().unstack().round(5));print(PA[['stop05','stop025','separated','strict']].sum(), 'pooled tighter',sum(PA.pooled_U<PA.energy_U));print('action',pd.read_csv(P/'action_summary.csv').round(5).to_string(index=False));
    print('singleton paired changes')
    for label,x,key in [('synth',S,['case','n','m','rep']),('public',P0,['case','n','m','rep','split'])]:
        w=x.pivot(index=key,columns='method',values='U');d=w.pooled_single-w.pooled_exact;print(label,'improved',int((d< -1e-10).sum()),'worse',int((d>1e-10).sum()),'total',len(d),'median',d.median());print('redundancy', (w.pooled_raw-w.pooled_exact).dropna().median(),(w.pooled_raw-w.pooled_exact).dropna().gt(1e-10).mean())
    V=pd.concat([S,P0]).query("method=='verified64'");print('inflation',V.inflation.describe().to_dict(),'median timings',V.seconds.median());print('deep max matrix bytes',D.dense_bytes.max(),'tuple bytes',D.tuple_bytes.max(),'ratio median',(D.dense_bytes/D.tuple_bytes).median());print('known oracle defects', (SP.refinement_gap-SP.true_gap).median(),(PP.refinement_gap-PP.true_gap).median());print('depth3 fair defects',PP[PP.case.str.startswith('fair_d3')][['case','true_gap','refinement_gap']].to_string(index=False))
if __name__=='__main__':main()
