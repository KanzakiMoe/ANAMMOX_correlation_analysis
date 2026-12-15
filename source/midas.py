# SPDX-License-Identifier: MIT
"""Extract every linked V4 library, without selecting on target abundance."""
import pandas as pd, numpy as np, re,sys
from pathlib import Path
d=Path(sys.argv[1])
out=Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).resolve().parents[1]/'reconstructed'
out.mkdir(exist_ok=True)
orders=set()
with open(d/'V4ASV_vs_GTDB_SSU_r89.sintax',encoding='utf8') as f:
    for line in f:
        a,b,*_=line.split('\t')
        hit=re.search(r'(?:^|,)o:Brocadiales\(([0-9.]+)\)',b)
        if hit and float(hit[1])>=.5:orders.add(a)
assert orders
total=target=0
for block in pd.read_csv(d/'V4ASV.tab',sep='\t',index_col=0,chunksize=500):
    total+=block.sum()
    target+=block[block.index.isin(orders)].sum()
m=pd.DataFrame({'total_asv_reads':total,'brocadiales_reads':target})
s=pd.read_csv(d/'2020-07-03_Sequencing_metadata.txt',sep='\t').dropna(subset=['V4_seq_id'])
p=pd.read_csv(d/'DataS1_210413.txt',sep='\t',low_memory=False)
p=p.dropna(subset=['WWTP_id','Plant_type']).drop_duplicates('WWTP_id')
m=m.join(s.set_index('V4_seq_id'),validate='1:1').join(p.set_index('WWTP_id'),on='WWTP_id',validate='m:1')
m.index.name='sample_id'
m[['total_asv_reads','brocadiales_reads','WWTP_id','Sample_id_original','Plant_type','Process_type']].to_csv(out/'midas_all.csv')
print(len(m),m.Plant_type.value_counts(dropna=False),m.WWTP_id.nunique())
