from model import *
from scipy.stats import spearmanr
def compare():
    z=pd.read_csv(R/'itag_r220.csv')
    v=pd.read_csv(R/'itag_variants.csv')
    t=pd.read_csv(ROOT/'reconstructed/keren2020_otu_gtdb_taxonomy.csv')
    assert (z.sequence.iloc[:137].values==t.sequence.values).all() and (z.sequence.iloc[137:].values==v.sequence.values).all()
    print('agreement',sum(z.Genus.iloc[:137].fillna('-').values==t.Genus.fillna('-').values))
    print(z.iloc[:137][z.Genus.iloc[:137].isin(['Agriterribacter','Brocadia','Paracoccus'])][['Genus','genus_boot']])
    z=z.iloc[137:].reset_index(drop=True)
    l=pd.read_csv(R/'itag_libraries.csv').set_index('file')
    assert list(l.index)==v.columns[2:].tolist()
    rows=[]
    for cutoff in [50,80]:
        d=v.iloc[:,2:].groupby(z.Genus.where(z.genus_boot>=cutoff)).sum().T.groupby(l.date).sum()
        den=l.groupby('date').usable.sum()
        print(cutoff,'Brocadia',d.Brocadia.sum(),v.total.sum())
        s=d.div(den,axis=0)
        for g in (ROOT/'candidate_names.txt').read_text().splitlines():
            if g not in d:continue
            u,w=s[g],s.Brocadia
            rows.append([g,cutoff,int(((z.Genus==g)&(z.genus_boot>=cutoff)).sum()),int(d[g].sum()),int((u>0).sum()),spearmanr(u,w)[0],spearmanr(u.diff()[1:],w.diff()[1:])[0]])
    r=pd.DataFrame(rows,columns='genus boot signatures reads dates rho delta_rho'.split())
    print(r.to_string(index=False))
    r.to_csv(R/'r220_sensitivity.csv',index=False)
if __name__=='__main__':compare()
