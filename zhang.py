"""Full-length FASTQs to GTDB assignments. Stage in an ASCII directory for ShortRead."""
from pathlib import Path
import shutil, tempfile, subprocess, sys
def infer(fastq,rscript,threads,temp=None):
    out=Path('work/zhang')
    out.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='amx-',dir=temp) as tmp:
        t=Path(tmp).resolve()
        if not str(t).isascii():raise ValueError('Set TEMP to a writable ASCII path')
        (t/'reads').mkdir()
        for f in fastq:shutil.copyfile(f,t/'reads'/f.name)
        shutil.copyfile('source/zhang_reads.R',t/'reads.R')
        subprocess.run([rscript,'reads.R','--fastq_dir','reads','--out_dir','out','--threads',str(threads)],cwd=t,check=True)
        for f in ['zhang_counts_by_sequence.csv','R_session.txt']:shutil.copyfile(t/'out'/f,out/f)
def classify(ref,rscript,threads,temp=None):
    out=Path('work/zhang')
    with tempfile.TemporaryDirectory(prefix='gtdb-',dir=temp) as tmp:
        t=Path(tmp).resolve()
        if not str(t).isascii():raise ValueError('Set TEMP to a writable ASCII path')
        (t/'work/zhang').mkdir(parents=True)
        shutil.copyfile(ref,t/'ref.fa.gz')
        shutil.copyfile('classify_zhang.R',t/'classify_zhang.R')
        shutil.copyfile(out/'zhang_counts_by_sequence.csv',t/out/'zhang_counts_by_sequence.csv')
        subprocess.run([rscript,'classify_zhang.R','ref.fa.gz',str(threads)],cwd=t,check=True)
        shutil.copyfile(t/out/'classified.csv',out/'classified.csv')
    return out/'classified.csv'

def lookup(counts,reference,target):
    import pandas as pd
    a=pd.read_csv(counts,keep_default_na=False).set_index('Sequence',verify_integrity=True)
    b=pd.read_csv(reference,keep_default_na=False).set_index('Sequence',verify_integrity=True)
    if set(a.index)!=set(b.index) or not a.equals(b.loc[a.index,a.columns]):
        raise ValueError('Original ASVs or per-sample counts differ. Omit --taxonomy-from to classify de novo.')
    a.join(b[['ASV_ID','Phylum','Class','Order','Family','Genus']],validate='1:1').to_csv(target)


