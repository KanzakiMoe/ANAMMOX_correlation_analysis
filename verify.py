# SPDX-License-Identifier: MIT
"""Integrity and regression checks for the frozen 0.6.2 inputs and results."""
from model import ROOT, R, D, Z, np, pd, load, read
import hashlib, json
def inputs():
    m,x=load()
    assert len(m)==347 and m.study_id.nunique()==46
    src=read('samples_619.csv')
    src['included']=src.index.isin(m.index)
    assert src.included.sum()==337 and (src[src.included].system=='Artificial').all()
    src['analysis_group']=m.study_id.reindex(src.index)
    src.to_csv(R/'wang_flow.csv')
    a=pd.read_csv(D/'zhang_asv.csv',keep_default_na=False)
    ids=m.index[m.study_id==Z]
    counts=a.loc[a.Order=='Brocadiales',ids].sum()
    assert np.array_equal(counts,m.loc[ids,'brocadiales_reads'])
    assert np.array_equal(a[ids].sum(),m.loc[ids,'total_asv_reads'])
    g=a.groupby('Genus')[ids].sum().T
    k=g.columns.intersection(x.columns)
    assert np.array_equal(g[k],x.loc[ids,k])
    assert not (set(a.loc[a.Order=='Brocadiales','Genus'])&set(x.columns))
    g[['Brocadia','Kuenenia','Jettenia']].assign(Brocadiales=counts,total=a[ids].sum()).to_csv(R/'zhang_counts.csv')

def preflight():
    """Fail before writing results if a required input is absent or changed."""
    if not __debug__:
        raise RuntimeError('Run with assertions enabled (no -O or PYTHONOPTIMIZE).')
    manifest = json.loads((ROOT/'inputs.json').read_text(encoding='utf-8'))
    for name, expected in manifest.items():
        path = D / name.split('/',1)[1] if name.startswith('input/') else ROOT / name
        if not path.is_file():
            raise FileNotFoundError('Missing archived input: ' + name)
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError('SHA-256 mismatch: ' + name)
    print(f'PASS: {len(manifest)} input files verified.')


def audit():
    preflight()
    inputs()
    a=pd.read_csv(R/'associations.csv')
    p=pd.read_csv(R/'candidates.csv')
    b=pd.read_csv(R/'blocked/associations.csv')
    d=pd.read_csv(R/'omissions.csv')
    e=pd.read_csv(R/'external.csv')
    assert [len(a),a.pooled.sum(),(a.pooled&(a.beta>0)).sum()]==[494,137,66]
    assert len(p)==20 and set(p.genus)==set(a.genus[a.supported])==set((ROOT/'candidate_names.txt').read_text().splitlines())
    assert (p.beta<0).sum()==7 and p.blocked_same_sign_pass.sum()==19
    assert set(p.genus[p.both_fdr])=={'Tellurimicrobium','BRH-c54','Hyphomicrobium_A','Aquamicrobium_A_498489'}
    assert len(b)==494 and b.supported.sum()==23
    assert len(d)==920 and (d.beta*d.genus.map(p.set_index('genus').beta)>0).all() and (d.groupby('genus').excluded.nunique()==46).all()
    assert set(p.genus[p.beta_variable.isna()])==set(p.genus[p.beta_detected.isna()])=={'2-02-FULL-39-32','REDH01'}
    assert set(p.genus[p.beta*p.beta_common_reference<0])=={'Aquamicrobium_A_498489'}
    assert set(p.genus[p.beta*p.hybrid_gap<0])=={'Agriterribacter'}
    assert (p.beta-p.beta_omit_denominator).abs()[p.beta<0].max()<.0021
    assert len(pd.read_csv(R/'midas_plants.csv'))==596
    assert e.q_five.notna().sum()==5 and e.keren_otus.sum()==8
    row=e[(e.genus=='Paracoccus')&(e.comparison=='all_eligible')].iloc[0]
    assert np.isclose(row.spearman_rho,-.09849827,atol=1e-5)
    assert len(pd.read_csv(R/'evidence.csv'))==24
    assert len(pd.read_csv(R/'negative_evidence.csv')) == 7
    t=pd.read_csv(R/'audit20.csv').set_index('genus')
    assert len(t)==20 and set(t.index)==set(p.genus)
    assert list(t[['relaxed_rho','rho','strict_rho','accession_rho','keren_level']].count())==[7,5,4,2,2]
    assert set(t.index[t.q20<.05])=={'UBA5793'}
    assert np.isclose(t.loc['Agriterribacter','keren_level'],-.813665,atol=1e-5)
    r=pd.read_csv(R/'r220_sensitivity.csv')
    assert len(r)==6 and np.isclose(r[(r.genus=='Paracoccus')&(r.boot==50)].rho.item(),-.73961,atol=1e-5)
    assert len(pd.read_csv(R/'keren_dates.csv'))==55 and len(pd.read_csv(R/'common.csv'))==36
    assert len(pd.read_csv(R/'midas_annotation_audit.csv'))==37983
    print('PASS: 20 candidates, 7/5/4 cutoff estimates, 2 accession checks, 55 visits and 36 reference genera.')
    for ext in ['png', 'pdf']:
        for name in ['01_screen', '02_stability', '03_hybrid', '04_midas']:
            assert (ROOT/'figures'/f'{name}.{ext}').stat().st_size > 1000
    print('PASS: 494 tests, 13 positive and 7 negative labels, 920 omissions, 596 sites, external matches, evidence and four charts.')
if __name__=='__main__':audit()
