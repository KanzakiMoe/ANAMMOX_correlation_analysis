# SPDX-License-Identifier: MIT
"""ANAMMOX_correlation_analysis 0.6.1. Study-level association data and transformations."""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
import pandas as pd
from pathlib import Path
ROOT=Path(__file__).resolve().parent
D=ROOT/('reconstructed' if os.environ.get('ANAMMOX_REBUILT')=='1' else 'input')
R=ROOT/'results'

Z='10.6342/NTU202600468'
DROP=['Brocadia','Kuenenia','Jettenia','Scalindua','Anammoxoglobus','Anammoximicrobium','Unclassified']
def read(name):
    return pd.read_csv(D/name,index_col='sample_id',keep_default_na=False)
def load():
    m=read('merged_metadata_46studies_gtdb.csv')
    x=read('merged_genus_counts_46studies_gtdb.csv')
    if set(x.index) != set(m.index):
        raise ValueError('Sample IDs differ between counts and metadata')
    x=x.loc[m.index]
    assert m.index.is_unique and x.index.is_unique and (x.values>=0).all()
    return m,x.drop(columns=DROP,errors='ignore')
def response(m):
    a=m.brocadiales_reads.to_numpy(float)
    b=m.total_asv_reads.to_numpy(float)-a
    assert min(a)>=0 and min(b)>=0
    return np.log(np.where(a==0,.5,a)/np.where(b==0,.5,b))
def engineering(m):
    return np.column_stack([np.ones(len(m)),m.scale_or_salinity=='Pilot or full scale',
        *[m.sample_type==k for k in ['Flocculent sludge','Granular sludge','Planktonic cells']]])
def clr(a,t):
    keep=np.flatnonzero((a[t]>0).mean(0)>=.2)
    l=np.log(np.where(a[:,keep]==0,.5,a[:,keep]))
    l-=l.mean(1,keepdims=True)
    good=l[t].std(0)>1e-10
    return l[:,good],keep[good]
