# SPDX-License-Identifier: MIT
"""Compare exact genus labels across releases without pooling unlike measurements."""
from model import D, R, read, np, pd
from scipy.stats import spearmanr
def compare(hits):
    m=read('midas_all.csv')
    c=read('midas_counts.csv').loc[m.index]
    k=pd.read_csv(D/'keren2020_otu_gtdb_taxonomy.csv')
    a=read('midas4_v4_metadata_subset.csv')
    b=read('midas4_v4_gtdb_genus_subset.csv').loc[a.index]
    assert np.array_equal(m.loc[a.index,'total_asv_reads'],a.total_reads)
    assert np.array_equal(m.loc[a.index,'brocadiales_reads'],a.brocadiales_reads)
    assert np.allclose(a.brocadiales_rel,a.brocadiales_reads/a.total_reads)
    assert (m.loc[a.index,'WWTP_id']==a.WWTP_id).all()
    cols=list(c.columns)
    assert np.allclose(c.loc[a.index,cols].div(a.total_reads,axis=0),b[cols])
    assert len(k)==137 and k.otu_id.is_unique
    m=m.join(c)
    eligible=m[(m.total_asv_reads>=5000)&m.Plant_type.isin(['Activated sludge','Biofilter','MBR','MBBR','Granules'])].copy()
    fields=['total_asv_reads','brocadiales_reads']+cols
    def sites(d):
        q=d.groupby('WWTP_id')[fields].sum()
        assert d.groupby('WWTP_id').Plant_type.nunique().max()==1
        q['Plant_type']=d.groupby('WWTP_id').Plant_type.first()
        return q
    full=sites(eligible)
    sample=sites(m.loc[a.index])
    one=sites(eligible.sort_values(['total_asv_reads','sample_id'],ascending=[False,True]).drop_duplicates('WWTP_id'))
    full.to_csv(R/'midas_plants.csv')
    checks=[]
    for g in hits.genus:
        for group,matrix in [('subset',sample),('all_eligible',full),('activated_sludge',full[full.Plant_type=='Activated sludge']),('deepest',one)]:
            rho=p=np.nan;nx=np.nan
            y=matrix.brocadiales_reads/matrix.total_asv_reads
            if g in cols:
                x=matrix[g]/matrix.total_asv_reads
                nx=(x>0).sum()
                if x.nunique()>1:rho,p=spearmanr(x,y)
            checks.append([g,group,len(y),int((y>0).sum()),nx,rho,p,int((k.Genus==g).sum())])
    z=pd.DataFrame(checks,columns=['genus','comparison','plants','plants_target_detected','plants_genus_detected','spearman_rho','p_nominal','keren_otus'])
    z['q_five']=np.nan
    from assoc import adjust
    ok=(z.comparison=='all_eligible')&z.p_nominal.notna()
    z.loc[ok,'q_five']=adjust(z.loc[ok,'p_nominal'])
    z.to_csv(R/'external.csv',index=False)
    print(len(eligible),len(full),z.loc[ok].to_string(index=False))
    print(z[z.genus=='Paracoccus'].to_string(index=False))
