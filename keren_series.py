"""Reconstruct date-level Keren iTag measurements from the deposited forward reads."""
import sys,csv,re,collections,tarfile,hashlib
from pathlib import Path
from zipfile import ZipFile
from xml.etree import ElementTree as ET
import pandas as pd
from scipy.stats import spearmanr
base=Path(__file__).resolve().parent
out=base/'results'
out.mkdir(exist_ok=True)
def catalog(book):
    with ZipFile(book) as z:
        strings=[''.join(si.itertext()) for si in ET.fromstring(z.read('xl/sharedStrings.xml'))]
        records={}
        for row in ET.fromstring(z.read('xl/worksheets/sheet1.xml')).findall('.//{*}row')[1:]:
            vals=[strings[int(c.findtext('{*}v'))] for c in row if c.get('t')=='s']
            if not vals:continue
            file,when=vals
            records[file.replace('.fq','.fastq')]=when.split()[0]
        return records
def main(root):
    files=catalog(root/'iTag_catalogue_anammox_bioreactor.xlsx')
    seq={}
    for line in (root/'16sp1.fasta').read_text(encoding='utf-8-sig').splitlines():
        if line.startswith('>'):
            key=line[1:].strip()
            assert key not in seq
            seq[key]=''
        elif line.strip():seq[key]+=line.strip().upper()
    tax=pd.DataFrame(list(seq.items()),columns=['otu_id','sequence'])
    tax.to_csv(out/'otu_sequences.csv',index=False)
    assert len(tax)==137 and len(files)==70
    seqs=tax.sequence.str.upper()
    full=collections.Counter()
    rows=[]
    with tarfile.open(root/'anammox_itags.tar.gz','r|gz') as t:
        for e in t:
            f=Path(e.name).name
            if not e.isfile() or f not in files:continue
            raw=t.extractfile(e).read()
            lines=raw.splitlines()
            assert len(lines)%4==0
            count=collections.Counter()
            for seq in lines[1::4]:
                # V4 515F begins after the variable-length spacer. Skip its 19 bases.
                k=seq.find(b'GTGCCAGC',0,19)
                if k<0:continue
                read=seq[k+19:k+159]
                if len(read)==140 and b'N' not in read:count[read]+=1
            full.update(count)
            rows.append((f,files[f],len(lines)//4,count))
    assert sorted(files)==sorted(r[0] for r in rows)
    print('libraries',len(rows),'unique',len(full),'usable',sum(full.values()),flush=True)
    # Generate an independent, pooled sequence catalogue for a secondary assignment.
    keys=[s for s,n in full.most_common() if n>=15]
    pd.DataFrame([[s.decode(),full[s],*[r[3][s] for r in rows]] for s in keys],
                 columns=['sequence','total',*[r[0] for r in rows]]).to_csv(out/'itag_variants.csv',index=False)
    pd.DataFrame([[f,d,n,sum(co.values())] for f,d,n,co in rows],columns=['file','date','raw','usable']).to_csv(out/'itag_libraries.csv',index=False)
    for length in (120,140):
        tags=[s[19:19+length].encode() for s in seqs]
        freq=collections.Counter(tags)
        hits=[]
        for f,d,n,co in rows:
            short=collections.Counter()
            for k,v in co.items():short[k[:length]]+=v
            hits.append([d,n,sum(co.values()),*[short[k] if freq[k]==1 else 0 for k in tags]])
        a=pd.DataFrame(hits,columns=['date','raw','usable',*tax.otu_id]).groupby('date').sum()
        a.to_csv(out/f'itag_otu{length}.csv')

def aggregate():
    tax=pd.read_csv(base/'reconstructed/keren2020_otu_gtdb_taxonomy.csv')
    for length in (120,140):
        a=pd.read_csv(out/f'itag_otu{length}.csv',index_col='date')
        q=a[tax.otu_id].T.groupby(tax.set_index('otu_id').Genus).sum().T
        q.div(a.usable,axis=0).to_csv(out/f'itag_relative{length}.csv')

if __name__=='__main__':main(Path(sys.argv[1]))
