"""Validate the actual model outputs, never seed the analysis with expected candidates."""
from model import ROOT, R, D, Z, np, pd, load, read, clr
from pathlib import Path
def audit():
    if not __debug__:raise RuntimeError('Do not use -O')
    m,x=load()
    src=read('samples_619.csv')
    assert len(src)==619 and len(m)==347 and m.study_id.nunique()==46
    included=src.index.isin(m.index)
    assert included.sum()==337 and src.loc[included,'system'].eq('Artificial').all()
    src['included']=included
    src['analysis_group']=m.study_id.reindex(src.index)
    src.to_csv(R/'wang_flow.csv')
    z=pd.read_csv(D/'zhang_asv.csv',keep_default_na=False)
    ids=m.index[m.study_id==Z]
    assert len(ids)==10
    assert np.array_equal(z.loc[z.Order=='Brocadiales',ids].sum(),m.loc[ids,'brocadiales_reads'])
    assert np.array_equal(z[ids].sum(),m.loc[ids,'total_asv_reads'])
    g=z.groupby('Genus')[ids].sum().T
    k=g.columns.intersection(x.columns)
    assert np.array_equal(g[k],x.loc[ids,k])
    assert not (set(z.loc[z.Order=='Brocadiales','Genus'])&set(x.columns))
    def table(file):return pd.read_csv(R/(file+'.csv'))
    a=table('associations')
    _,ix=clr(x.values,np.arange(len(m)))
    assert a.genus.is_unique and set(a.genus)==set(x.columns[ix])
    assert set(table('blocked/associations').genus)==set(a.genus)
    p=table('candidates')
    assert p.genus.is_unique and len(p)>0 and set(p.genus)==set(a.loc[a.supported,'genus'])
    b=table('omissions')
    assert len(b)==len(p)*46 and set(b.genus)==set(p.genus) and b.groupby('genus').excluded.nunique().eq(46).all()
    assert np.isfinite(b.beta).all()
    assert len(table('common'))==int(((x>0).mean()>=.8).sum())
    assert len(table('midas_annotation_audit'))==37983 and len(table('midas_plants'))==596
    assert len(table('itag_libraries'))==70 and len(table('keren_dates'))==55
    assert len(table('itag_r220'))==137+len(table('itag_variants'))
    q=table('audit_candidates')
    assert len(q)==len(p) and set(q.genus)==set(p.genus)
    assert q.rho.dropna().between(-1,1).all()
    for file in ('01_screen','02_stability','03_hybrid','04_midas'):
        for ext,header in [('pdf',b'%PDF'),('png',b'\x89PNG')]:
            f=ROOT/'figures'/(file+'.'+ext)
            assert f.stat().st_size>1000 and f.read_bytes().startswith(header)
    print('PASS:',len(a),'tests,',len(p),'selected,',len(b),'omissions, 596 plants, 55 dates, 4 PNG + 4 PDF.')
if __name__=='__main__':audit()

