# SPDX-License-Identifier: MIT
"""Optional reconstruction of site-check input from the MiDAS 4 V4 release."""
from model import read, D, R, ROOT, np, pd
from pathlib import Path
import re,sys
def extract(base, out=ROOT/'reconstructed'):
    candidates=set((ROOT/'candidate_names.txt').read_text().splitlines())
    genus={};target=set()
    with open(base/'V4ASV_vs_GTDB_SSU_r89.sintax',encoding='utf8') as f:
        for line in f:
            a,b,*_=line.split('\t')
            ranks={s:g for s,g,c in re.findall(r'([og]):([^,(]+)\(([0-9.]+)\)',b) if float(c)>=.5}
            if ranks.get('o')=='Brocadiales':target.add(a)
            if ranks.get('g') in candidates:genus[a]=ranks['g']
    assert not set(genus)&target
    totals=0;broc=0;parts=[]
    for b in pd.read_csv(base/'V4ASV.tab',sep='\t',index_col=0,chunksize=1000):
        totals+=b.sum()
        broc+=b[b.index.isin(target)].sum()
        b=b.loc[b.index.isin(genus)]
        if len(b):parts.append(b.groupby(genus).sum())
    q=pd.concat(parts).groupby(level=0).sum().T
    d=pd.read_csv(out/'midas_all.csv',index_col='sample_id') if (out/'midas_all.csv').is_file() else read('midas_all.csv')
    assert set(q.index)==set(d.index)
    assert np.all(totals.loc[d.index]==d.total_asv_reads) and np.all(broc.loc[d.index]==d.brocadiales_reads)
    q.index.name='sample_id'
    out.mkdir(exist_ok=True)
    q.to_csv(out/'midas_counts.csv')
    print(q.shape,q.columns)
if __name__=='__main__':extract(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else ROOT/'reconstructed')
