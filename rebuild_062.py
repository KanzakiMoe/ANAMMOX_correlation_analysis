"""Reconstruct v0.6.2 using separately obtained local data. No network or Git operations."""
import argparse, os, sys, subprocess, hashlib, json
from pathlib import Path
ROOT=Path(__file__).resolve().parent
def digest(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for block in iter(lambda:f.read(1048576),b''):h.update(block)
    return h.hexdigest()
def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--raw',type=Path,required=True,help='Wang, MiDAS, 16sp1.fasta, GTDB and the Zhang ASV export')
    cli.add_argument('--itags',type=Path,required=True,help='Keren read archive and date catalogue directory')
    cli.add_argument('--workspace',type=Path,required=True,help='LAC_anammox.RData')
    cli.add_argument('--rscript',default='Rscript')
    cli.add_argument('--reuse-taxonomy',action='store_true',help='Use verified r220 and MAG results from the previous local run.')
    args=cli.parse_args()
    raw,itags,lac=[p.resolve() for p in (args.raw,args.itags,args.workspace)]
    env=dict(os.environ,ANAMMOX_REBUILT='1',ANAMMOX_RAW=str(raw))
    def call(*cmd):
        subprocess.run(list(map(str,cmd)),cwd=ROOT,env=env,check=True)
    out=ROOT/'results'
    ref=raw/'GTDB_bac120_arc53_ssu_r220_fullTaxo.fa.gz'
    files=[itags/'anammox_itags.tar.gz',itags/'iTag_catalogue_anammox_bioreactor.xlsx',lac,ref]
    for p in files:
        if not p.is_file():cli.error('Missing '+str(p))
    call(sys.executable,'preprocess.py','--raw',raw,'--zhang-export',raw/'zhang2026_asv_gtdb_taxonomy.csv')
    call(sys.executable,'keren_series.py',itags)
    files.extend([out/'itag_variants.csv',ROOT/'reconstructed/keren2020_otu_gtdb_taxonomy.csv',ROOT/'reclassify.R'])
    stamp=out/'taxonomy_hashes.json'
    if not args.reuse_taxonomy:
        call(args.rscript,'reclassify.R',lac,ref)
    files.extend([out/'itag_r220.csv',out/'mag_brocadia.csv'])
    hashes={p.name:digest(p) for p in files}
    if args.reuse_taxonomy:
        if not stamp.exists() or hashes!=json.loads(stamp.read_text()):
            cli.error('Taxonomy inputs or results changed. Omit --reuse-taxonomy and run again.')
    else:
        stamp.write_text(json.dumps(hashes,indent=2))
    call(sys.executable,'r220_check.py')
    call(sys.executable,'run.py')
if __name__=='__main__':main()

