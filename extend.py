"""0.6.3. Run after the source reconstruction. Keep taxonomy tiers separate."""
from model import *
from screen import center
from assoc import adjust
from mixed import mixed_fit
import sys,re,zipfile,gzip,collections,tarfile
from scipy.stats import spearmanr
from pathlib import Path
raw=Path(sys.argv[1])
hits=pd.read_csv(R/'candidates.csv').set_index('genus')
m,x=load()
common=x.columns[x.gt(0).mean()>=.8]
print(len(common),list(common))
x[common].gt(0).sum().sort_values(ascending=False).rename('detections').to_csv(R/'common.csv')
vals=[]
for g in hits.index:
    ref=common.drop(g,errors='ignore')
    logs=np.log(x[ref].replace(0,.5)).mean(axis=1)
    u=center((np.log(x[g].replace(0,.5))-logs).values,m.study_id.values)
    fit=mixed_fit(response(m),np.column_stack([engineering(m),u]),m.study_id.values,m.study_id.values)
    assert abs(fit['beta']-hits.loc[g,'beta_common_reference'])<1e-6
    vals.append(dict(genus=g,reference_size=len(ref),**fit))
pd.DataFrame(vals).to_csv(R/'reference_refits.csv',index=False)

families=collections.defaultdict(set)
with tarfile.open(raw/'amx_dataset.tar.gz') as t:
    for line in t.extractfile('amx_dataset/asv_taxonomy.tsv'):
        a=line.decode().split('\t')
        families[a[6][3:]].add(a[5][3:])
assert 'Anammoxibacterium' not in families
r220=collections.defaultdict(set)
with gzip.open(next(raw.glob('*r220_fullTaxo.fa.gz')),'rt') as fh:
    for line in fh:
        if line.startswith('>'):
            fields=line.strip().split(';')
            code=re.search(r'GC[AF]_\d+',fields[-1])
            if code:r220[code[0]].add(fields[5])
z=zipfile.ZipFile(raw/'Dueholm2021a_data.zip')
def hits_at(rank,s):
    w=re.search(r'(?:^|,)'+rank+r':([^,(]+)\(([\d.]+)\)',s)
    return (w[1],float(w[2])) if w else ('',0.)
rows=[]
for line in z.open('V4ASV_vs_GTDB_SSU_r89.sintax'):
    i,s,*_=line.decode().split('\t')
    rows.append([i,*hits_at('o',s),*hits_at('f',s),*hits_at('g',s)])
tax=pd.DataFrame(rows,columns='id order oc family fc genus gc'.split()).set_index('id')
maps=[]
for line in z.open('V4ASV_vs_GTDB_SSU_r89.b6'):
    i,h,p,n,*_=line.decode().split('\t')
    code=re.search(r'GC[AF]_\d+',h)
    code=code[0] if code else ''
    gs=r220.get(code,set())
    maps.append((i,code,float(p),int(n),next(iter(gs)) if len(gs)==1 else ''))
tax=tax.join(pd.DataFrame(maps,columns='id accession pct length r220'.split()).set_index('id'),validate='1:1')
meta=pd.read_csv(ROOT/'reconstructed/midas_all.csv',index_col=0)
c=pd.read_csv(z.open('V4ASV.tab'),sep='\t',index_col=0,dtype={'#OTU ID':str}).astype('int32')
tax=tax.loc[c.index]
tax.to_csv(R/'midas_annotation_audit.csv')
assert (c.sum()==meta.total_asv_reads).all()
target=(tax.order=='Brocadiales')&(tax.oc>=.50)
assert (c[target].sum()==meta.brocadiales_reads).all()
meta=meta[(meta.total_asv_reads>=5000)&meta.Plant_type.isin(['Activated sludge','Biofilter','MBR','MBBR','Granules'])].copy()
print('MiDAS',len(c),len(meta),meta.WWTP_id.nunique())
def root(s):return s.split('_')[0]
rows=[]
for g in hits.index:
    f=next(iter(families[g])) if len(families[g])==1 else '<ambiguous>'
    masks={'relaxed':(tax.genus==g)&(tax.gc>=.30),'genus':(tax.genus==g)&(tax.gc>=.5),'strict':(tax.genus==g)&(tax.gc>=.8),
        'accession':(tax.genus==g)&(tax.gc>=.5)&(tax.r220==g)&(tax.pct>=99)&(tax.length>=240),
        'name_cluster':tax.genus.map(root).eq(root(g))&(tax.gc>=.5),
        'family_cluster':tax.family.map(root).eq(root(f))&(tax.fc>=.5)}
    for method,choose in masks.items():
        label={'name_cluster':root(g),'family_cluster':root(f)}.get(method,g)
        v=meta.assign(counts=c[choose].sum())
        for selection,s in [('all',v),('deepest',v.sort_values(['total_asv_reads','sample_id'],ascending=[False,True]).drop_duplicates('WWTP_id'))]:
            y=s.groupby('WWTP_id')[['counts','total_asv_reads','brocadiales_reads']].sum()
            xx=y.counts/y.total_asv_reads
            yy=y.brocadiales_reads/y.total_asv_reads
            rho,p=spearmanr(xx,yy) if xx.nunique()>1 else (np.nan,np.nan)
            rows.append([g,method,label,selection,int(choose.sum()),int((xx>0).sum()),rho,p,int((tax.genus==g).sum()),int((tax.r220==g).sum()),'|'.join(sorted(tax.genus[choose].unique()))])
q=pd.DataFrame(rows,columns='genus tier test_label sample n_asv plants rho p raw_label_asv mapped_asv r89_members'.split())
for _,block in q.groupby(['tier','sample']):
    u=block[block.p.notna()].drop_duplicates('test_label').set_index('test_label')
    if len(u):
        adj=pd.Series(adjust(u.p.values),index=u.index)
        q.loc[block.index,'q']=block.test_label.map(adj)
for _,block in q[q.tier.isin(['genus','relaxed','strict','accession'])].groupby(['tier','sample']):
    q.loc[block.index,'q20']=np.where(block.p.notna(),adjust(block.p.fillna(1).values),np.nan)
q.to_csv(R/'midas_all_levels.csv',index=False)
t=q[q['sample']=='all']
a=t.pivot(index='genus',columns='tier',values='rho')
print(a.round(3).to_string())
print(t[t.tier=='genus'][['genus','raw_label_asv','mapped_asv','plants','rho','p','q']].round(4).to_string(index=False))
a.to_csv(R/'midas_comparison.csv')

print('families',t[t.tier=='family_cluster'].drop_duplicates('test_label').dropna(subset=['rho'])[['test_label','plants','rho','q']])

