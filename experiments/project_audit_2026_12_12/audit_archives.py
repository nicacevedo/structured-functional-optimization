"""Read-only reconciliation of historical archives. Supply directory containing 8 ZIPs.
Check internal manifest hashes, primary record counts, and scored inequalities.
Not a rerun of historical training or confirmation of true-population calculations.
"""
import zipfile,hashlib,json,sys,re,io
from pathlib import Path
import pandas as pd,numpy as np
OUT=Path(__file__).parent; ROOT=Path(sys.argv[1]) if len(sys.argv)>1 else OUT.parent
files=['geometry_validation_experiments.zip','consistency_literature_benchmark.zip','support_free_pooled_benchmark.zip','numerical_deployment_benchmark_corrected.zip','factorized_leverage_benchmark.zip','frozen_frame_directional_benchmark.zip','shared_finite_audit_benchmark.zip','paired_refit_action_benchmark.zip']
patterns=[r'geometry_validation_.*_raw\.csv|refinement_baseline_raw\.csv|geometry_allocation_raw\.csv|trained_residual_(diabetes|tree_corr|tree_uniform)\.csv|portfolio_(diabetes|tree_corr|tree_uniform)\.csv',r'consistency_raw\.csv|pooled_consistency_raw\.csv|exponential_consistency_raw\.csv|saa_block_sensitivity_raw\.csv',r'occupancy_joint_raw\.csv|control_variate_raw\.csv|overlap_consistency_raw\.csv|aggregate_variance_raw\.csv',r'synth_\d+_\d+\.csv|public_\d+_\d+\.csv|interaction_raw\.csv|deep_leaf_stress_\d+_\d+\.csv|adverse_verified_raw\.csv|action_raw\.csv|action_allocation_raw\.csv|public_action_onepass\.csv',r'action_compare_raw\.csv|paired_saa_grid_raw\.csv|transfer_stress\.csv|public_stumps\.csv',r'finite_pool\.csv|synthetic\.csv|public\.csv',r'finite\.csv|dimension\.csv',r'synthetic\.csv|sensitivity\.csv|exact_replay\.csv|finite\.csv|finite_sensitivity\.csv|public\.csv|public_sensitivity\.csv']
def audit():
    archives=[];records=[]
    for fn,pat in zip(files,patterns):
      p=ROOT/fn
      with zipfile.ZipFile(p) as z:
        assert z.testzip() is None
        m=next(x for x in z.namelist() if x.endswith('manifest.json'));a=json.loads(z.read(m));hashes=a.get('sha256',a.get('hashes',a.get('raw_and_source_sha256',{})))
        assert hashes and all(hashlib.sha256(z.read(k)).hexdigest()==h for k,h in hashes.items())
        archives.append(dict(archive=fn,sha256=hashlib.sha256(p.read_bytes()).hexdigest(),entries=len(z.namelist()),checked_hashes=len(hashes)))
        for k in z.namelist():
          if not re.fullmatch(pat,k):continue
          d=pd.read_csv(io.BytesIO(z.read(k)));tol=1e-9
          if 'U' in d and 'true_gap' in d:
            scored=d.true_gap.notna()&d.U.notna();good=d.U+tol>=d.true_gap;control=(d.method=='empirical_not_U') if 'method' in d else pd.Series(False,index=d.index);failure=scored&~good
            rec=dict(scored=int(scored.sum()),fail=int((failure&~control).sum()),negative_control=int((scored&control).sum()),negative_control_fail=int((failure&control).sum()),flag_disagreement=0)
            if 'covered' in d or 'coverage' in d:
              col='covered' if 'covered' in d else 'coverage';rec['flag_disagreement']=int((scored&(d[col].astype(bool)!=good)).sum())
          elif 'U' in d and 'gap' in d and 'contrast_U' not in d:
            scored=d.gap.notna()&d.U.notna();good=d.U+tol>=d.gap
            if 'lower' in d and 'gain' in d:good &= d.lower-tol<=d.gain
            rec=dict(scored=int(scored.sum()),fail=int((scored&~good).sum()),negative_control=0,negative_control_fail=0,flag_disagreement=int((scored&(d.covered.astype(bool)!=good)).sum()) if 'covered' in d else 0)
          elif 'U_existing' in d:
            good=(d.U_existing+tol>=d.true_gap)&(d.L_candidate-tol<=d.true_gain);rec=dict(scored=len(d),fail=int((~good).sum()),negative_control=0,negative_control_fail=0,flag_disagreement=int((d.joint_coverage.astype(bool)!=good).sum()))
          elif 'contrast_U' in d:
            good=d.contrast_U+tol>=d.gap-d.gain
            if 'U' in d and 'L' in d:good &= (d.U.isna()| (d.U+tol>=d.gap)) & (d.L.isna() | (d.L-tol<=d.gain))
            rec=dict(scored=len(d),fail=int((~good).sum()),negative_control=0,negative_control_fail=0,flag_disagreement=int((d.covered.astype(bool)&~good).sum()) if 'covered' in d else 0)
          elif 'bound' in d and 'contrast' in d:
            good=d.bound+tol>=d.contrast
            if 'feasible_contrast' in d:good=np.where(d.method=='feasible_lower',d.bound-tol<=d.feasible_contrast,good)
            rec=dict(scored=len(d),fail=int((~good).sum()),negative_control=0,negative_control_fail=0,flag_disagreement=int((d.covered.astype(bool)!=good).sum()))
          elif 'joint_upper' in d and 'contrast' in d:
            good=(d.joint_upper+tol>=d.contrast)&(d.joint_lower-tol<=d.contrast)&(d.paired+tol>=d.contrast)&(d.separate+tol>=d.contrast);rec=dict(scored=len(d),fail=int((~good).sum()),negative_control=0,negative_control_fail=0,flag_disagreement=int((d.covered.astype(bool)!=good).sum()))
          elif 'mean_U' in d and 'quad_U' in d and 'Q' in d:
            good=(d.mean_U+tol>=d.Q)&(d.quad_U+tol>=d.Q);rec=dict(scored=len(d),fail=int((~good).sum()),negative_control=0,negative_control_fail=0,flag_disagreement=0)
          else:rec=dict(scored=0,fail=0,negative_control=0,negative_control_fail=0,flag_disagreement=0)
          records.append(dict(archive=fn,file=k,rows=len(d),**rec))
    pd.DataFrame(archives).to_csv(OUT/'archive_integrity.csv',index=False);r=pd.DataFrame(records);r.to_csv(OUT/'record_reconciliation.csv',index=False);print(pd.DataFrame(archives)[['archive','checked_hashes']].to_string(index=False));print(r.groupby('archive')[['rows','scored','fail','negative_control','negative_control_fail','flag_disagreement']].sum().to_string());print('discrepancies',r[(r.flag_disagreement>0)|(r.fail>0)].to_string(index=False))
if __name__=='__main__':audit()
