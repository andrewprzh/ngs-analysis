"""Build the VAF cohort and reconcile revised-zone molecule counts used by the report."""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[2]
UP=ROOT.parent/'snv_a'
OUT=ROOT/'web_report/data'
ZONES=['core','border_in','border_out','ipsilateral','contralateral']
HIGHLIGHTS={
    'chr9:56845031:G:A':'Imp3 D81N','chr6:145192498:C:A':'Kras G12C',
    'chr11:69479281:G:C':'Trp53 R153P','chr4:134654070:G:A':'Rsrp1 A241T',
    'chr10:82458983:G:C':'Uqcc6','chr11:4654112:T:A':'Uqcr10'}

def main():
    df=pd.read_csv(ROOT/'regions/regional_evidence.tsv.gz',sep='\t').set_index('variant_id',verify_integrity=True)
    for count,unit in [('alt','alt_umis'),('depth','depth_umis')]:
        df['core_'+count]=df['primary_'+unit]
        df['contralateral_'+count]=df['contralateral_'+unit+'_rest']
        df['ipsilateral_'+count]=df['primary_'+unit+'_rest']-df['contralateral_'+count]
    eligible=(df.primary_qvalue.lt(.05)&df.contralateral_qvalue.lt(.05)&df.unreliable.eq('.')&
              (df.core_depth>=10)&(df.ipsilateral_depth>=10)&(df.contralateral_depth>=10))
    cohort=eligible & (df.core_alt*10>=df.core_depth) & (df.ipsilateral_alt*20<=df.ipsilateral_depth) & (df.contralateral_alt*20<=df.contralateral_depth)
    ids=set(df.index[cohort])|set(HIGHLIGHTS)
    small=df.loc[sorted(ids)].copy()
    ann=pd.read_csv(UP/'report/calls.annotation.tsv',sep='\t').set_index('variant_id',verify_integrity=True)
    small=small.join(ann[['consequence_gene','transcript','feature','aa_change','codon']])
    small['selected']=cohort.reindex(small.index)
    mask=pd.read_csv(ROOT/'border_revision/GL261.revised.bins8.tsv.gz',sep='\t',
                     usecols=['bin','x','y','zone']).set_index('bin',verify_integrity=True)
    # This upstream cache holds all covered bins of each listed allele.
    known=set((UP/'report/selected_for_maps.txt').read_text().split())
    if not ids<=known: raise ValueError(f'{len(ids-known)} alleles missing from the upstream per-bin cache')
    totals=[]; chart=[]
    for part in pd.read_csv(UP/'report/GL261.selected_bins.tsv.gz',sep='\t',chunksize=400000):
        part=part[part.variant_id.isin(ids)].join(mask,on='barcode',validate='many_to_one')
        captured=part[part.zone.isin(ZONES)]
        totals.append(captured.groupby(['variant_id','zone'])[['alt_umis','depth_umis']].sum())
        chart.append(captured.loc[captured.variant_id.isin(HIGHLIGHTS)])
    counts=pd.concat(totals).groupby(level=[0,1]).sum()
    assert set(counts.index.get_level_values(0))==ids
    for z in ZONES:
        tab=counts.xs(z,level='zone').reindex(small.index).fillna(0).astype(int)
        for column,source in [('alt','alt_umis'),('depth','depth_umis')]:
            key=z+'_'+column
            if key in small:
                np.testing.assert_array_equal(tab[source].values,small[key].values)
            small[key]=tab[source]
        small[z+'_vaf']=small[z+'_alt']/small[z+'_depth'].replace(0,np.nan)
    cols=['gene_name','type','ref','alt','consequence_gene','transcript','feature','aa_change','codon',
          'primary_qvalue','contralateral_qvalue','unreliable','selected']+[z+'_'+c for z in ZONES for c in ('alt','depth','vaf')]
    small.loc[small.selected,cols].sort_values(['core_vaf','core_depth'],ascending=False).to_csv(
        OUT/'tumor_specific_sites.tsv',sep='\t',na_rep='NA')
    small.loc[list(HIGHLIGHTS),cols].to_csv(OUT/'highlighted_sites.tsv',sep='\t',na_rep='NA')
    chart=pd.concat(chart)
    assert not chart.duplicated(['variant_id','barcode']).any()
    chart.to_csv(OUT/'highlighted_bins.tsv.gz',index=False,sep='\t')
    print('Tumor-specific cohort',cohort.sum())
    print(small[small.selected].groupby('type').size())
    for z in ZONES:
        q=small.loc[small.selected & (small[z+'_depth']>=10),z+'_vaf']
        print(z,len(q),q.quantile([.25,.5,.75]).tolist())
if __name__=='__main__':main()
