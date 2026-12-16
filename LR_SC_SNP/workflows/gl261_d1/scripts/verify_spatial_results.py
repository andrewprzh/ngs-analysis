"""Independently verify and summarize the D1 all-allele spatial result."""
from pathlib import Path
import numpy as np
import pandas as pd
import sqlite3

root=Path(__file__).resolve().parents[1]
out=root/'spatial/perm9999'
t=pd.read_csv(out/'bin8.spatial_sites.tsv',sep='\t',index_col='#variant_id')
with np.load(out/'screen.npz',allow_pickle=False) as a:
 ids=a['ids']
 assert (ids==t.index).all()
 n_eligible=len(a['eligible'])
 n_perm=len(a['checked'])
 assert n_eligible==162038 and n_perm==8020
 assert n_perm==t.status.isin(['tested','stopped_futility']).sum()
 assert n_eligible==t.status.ne('ineligible').sum()
 assert (t.covered_cells.to_numpy()==a['covered']).all()
 assert (t['cells_alt_fraction_gt_0.5'].to_numpy()==a['alt_cells']).all()
with sqlite3.connect(f"file:{out/'permutations.sqlite'}?mode=ro",uri=True) as db:
 assert db.execute('select count(*) from results').fetchone()[0]==n_perm
 assert db.execute('select sum(draws) from results').fetchone()[0]==t.permutations_done.sum()
eligible=t[t.status!='ineligible'].copy()
from statsmodels.stats.multitest import multipletests
q=multipletests(eligible.p_used_for_BH.to_numpy(),method='fdr_bh')[1]
np.testing.assert_allclose(q,eligible.final_qvalue.to_numpy(),atol=1e-14)
optimistic=eligible.p_used_for_BH.copy()
stopped=eligible.status=='stopped_futility'
optimistic[stopped]=eligible.loc[stopped,'perm_lower_bound']
assert np.array_equal(multipletests(optimistic.to_numpy(),method='fdr_bh')[1]<.05,eligible['pass'].astype(bool))
assert not t.index.has_duplicates and t['pass'].sum()==(t.final_qvalue<.05).sum()
tumor=pd.read_csv(root/'web_report/data/tumor_specific_sites.tsv',sep='\t').set_index('variant_id')
high=pd.read_csv(root/'web_report/data/highlighted_sites.tsv',sep='\t').set_index('variant_id')
print('status',t.status.value_counts().to_dict(), 'eligible',len(eligible),'positive',int(t['pass'].sum()))
print('draws',t.permutations_done.sum(),'zero extreme full',(t.perm_pvalue==.0001).sum())
print('tumor cohort',len(tumor),'eligible',(t.loc[tumor.index,'status']!='ineligible').sum(),'positive',t.loc[tumor.index,'pass'].sum())
print(high[['gene_name','aa_change']].join(t[['covered_cells','moransI','perm_pvalue','final_qvalue','status','pass']]).to_string())
print('max accepted p',t.loc[t['pass']==1,'perm_pvalue'].max(),'min q',t.final_qvalue.min())
print('PASS: independently verified BH and stopping bounds, row and checkpoint reconciliation.')
