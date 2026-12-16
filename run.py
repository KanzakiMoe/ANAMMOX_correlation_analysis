"""v0.6.3"""
import os, sys, hashlib, json, gzip, shutil, tempfile, subprocess, argparse, zipfile, urllib.request
from pathlib import Path
from sources import FILES, FASTQ_DIGESTS, EXPORT_DIGEST
ROOT=Path(__file__).resolve().parent
REF='GTDB_bac120_arc53_ssu_r220_fullTaxo.fa.gz'
def digest(f,compressed=False):
    h=hashlib.sha256()
    with (gzip.open if compressed else open)(f,'rb') as stream:
        for block in iter(lambda:stream.read(1048576),b''):h.update(block)
    return h.hexdigest()
def obtain(folder,name,source,sha):
    if isinstance(source,int):
        with urllib.request.urlopen('https://api.figshare.com/v2/articles/'+str(source),timeout=45) as stream:
            record=json.load(stream)
        source=next(item['downloadUrl'] for item in record['files'] if item['name']==name)
    if not source.startswith('https://'):raise ValueError('HTTPS required')
    with tempfile.TemporaryDirectory(dir=folder) as tmp:
        dest=Path(tmp)/name
        with urllib.request.urlopen(source,timeout=150) as response,dest.open('wb') as out:
            shutil.copyfileobj(response,out)
        if digest(dest)!=sha:raise ValueError('Unexpected digest')
        dest.replace(folder/name)
def check(a):
    raw=a.raw
    raw.mkdir(parents=True,exist_ok=True)
    problems=[]
    for name,(sha,url) in FILES.items():
        file=raw/name
        if not file.exists() and a.download:
            try:obtain(raw,name,url,sha)
            except Exception as err:print('Download failed:',name,err)
        if not file.is_file():
            origin=url if isinstance(url,str) else 'https://figshare.com/projects/Anammox_Bioreactor/59324'
            problems.append('Missing '+str(file)+' from '+origin)
        elif digest(file)!=sha:problems.append('SHA-256 mismatch: '+str(file))
    if a.zhang_export:
        if not a.zhang_export.is_file() or digest(a.zhang_export)!=EXPORT_DIGEST:
            problems.append('Expected original Zhang classified export')
        files=[]
    else:
        folder=a.fastq or Path('data/fastq').resolve()
        if not a.fastq and not folder.exists():folder=raw/'fastq'
        files=sorted([*folder.glob('*.fastq'),*folder.glob('*.fastq.gz')])
        if len(files)!=10 or sorted(digest(f,f.suffix=='.gz') for f in files)!=FASTQ_DIGESTS:
            problems.append('Expected 10 original Zhang .fastq or .fastq.gz files in '+str(folder)+' (restore the ten bundled reads).')
    if problems:raise SystemExit('\n'.join(problems))
    print('Verified 8 source files and',len(files) or 'classified','Zhang input(s).')
    return files
def locate_r(explicit):
    if explicit:return explicit
    if shutil.which('Rscript'):return shutil.which('Rscript')
    roots=sorted(Path(os.environ.get('ProgramFiles','C:/Program Files')).glob('R/R-*/bin/Rscript.exe'))
    if roots:return str(roots[-1])
    raise SystemExit('Install R and Bioconductor dada2, or set --rscript.')
def call(*args):
    print('Running',args[1],flush=True)
    subprocess.run(list(map(str,args)),check=True)
def reactor(r,raw,threads):
    # Do not pass Unicode paths through Rscript on localized Windows.
    with tempfile.TemporaryDirectory(prefix='reactor-') as tmp:
        cwd=Path(tmp).resolve()
        if not str(cwd).isascii():raise ValueError('Use an ASCII TEMP path')
        for folder in ('results','reconstructed'):(cwd/folder).mkdir()
        for f in ('reclassify.R','results/otu_sequences.csv','results/itag_variants.csv'):shutil.copyfile(f,cwd/f)
        for f in ('LAC_anammox.RData',REF):shutil.copyfile(raw/f,cwd/f)
        print('Classifying Keren reads in temporary directory',flush=True)
        subprocess.run([r,'reclassify.R','LAC_anammox.RData',REF,str(threads)],cwd=cwd,check=True)
        for f in ('results/itag_r220.csv','results/mag_brocadia.csv','results/itag_Rsession.txt','reconstructed/keren2020_otu_gtdb_taxonomy.csv'):
            shutil.copyfile(cwd/f,f)

def midas(raw):
    with tempfile.TemporaryDirectory(dir='work') as tmp:
        with zipfile.ZipFile(raw/'Dueholm2021a_data.zip') as archive:
            for name in ('V4ASV.tab','V4ASV_vs_GTDB_SSU_r89.sintax','2020-07-03_Sequencing_metadata.txt','DataS1_210413.txt'):
                with archive.open(name) as src,(Path(tmp)/name).open('wb') as dest:shutil.copyfileobj(src,dest)
        call(sys.executable,'source/midas.py',tmp,'reconstructed')
        call(sys.executable,'extract_midas.py',tmp,'reconstructed')
        call(sys.executable,'source/extract_midas4_gtdb_subset.py','--dir',tmp,'--out','reconstructed')
def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--version',action='version',version='0.6.3')
    cli.add_argument('--raw',type=Path,default=ROOT/'raw',help='External source archives')
    modes=cli.add_mutually_exclusive_group()
    for flag in ('check-inputs','verify','plots-only','list-inputs'):modes.add_argument('--'+flag,action='store_true')
    cli.add_argument('--download',action='store_true',help='Attempt verified public downloads. Zhang files must be supplied locally.')
    z=cli.add_mutually_exclusive_group()
    z.add_argument('--fastq',type=Path,help='Ten Zhang FASTQs (default data/fastq)')
    z.add_argument('--zhang-export',type=Path,help='Optional published-analysis mode using the separately supplied Zhang ASV taxonomy CSV')
    cli.add_argument('--taxonomy-from',type=Path,help='Optional sequence-exact taxonomy lookup after FASTQ inference')
    cli.add_argument('--threads',type=int,default=8)
    cli.add_argument('--rscript')
    cli.add_argument('--resume',action='store_true',help='Reuse only local stages with matching input, script and output hashes')
    a=cli.parse_args()
    if not __debug__ or a.threads<1:cli.error('Use Python without -O, threads >= 1')
    if a.list_inputs:
        for name,(_,url) in FILES.items():print(name,url if isinstance(url,str) else 'https://figshare.com/projects/Anammox_Bioreactor/59324')
        print('Included: data/fastq/ (10 HiFi files). Cite Zhang (2026), https://doi.org/10.6342/NTU202600468')
        return
    for key in ('raw','fastq','zhang_export'):
        if getattr(a,key):setattr(a,key,getattr(a,key).resolve())
    if a.taxonomy_from:
        if a.zhang_export:cli.error('Choose only one Zhang reference option')
        a.taxonomy_from=a.taxonomy_from.resolve()
        if not a.taxonomy_from.is_file() or digest(a.taxonomy_from)!=EXPORT_DIGEST:cli.error('Invalid taxonomy source')
    os.chdir(ROOT)
    os.environ['MPLCONFIGDIR']=str(ROOT/'.mpl_cache')
    os.environ['PYTHONUTF8']='1'
    if a.verify or a.plots_only:
        from verify import audit
        if a.plots_only:
            from plots import draw
            draw()
        audit()
        return
    files=check(a)
    if a.check_inputs:return
    r=locate_r(a.rscript)
    call(r,'--vanilla','-e','stopifnot(requireNamespace("dada2", quietly=TRUE))')
    for folder in ('results','work','reconstructed'):Path(folder).mkdir(exist_ok=True)
    from source.prepare_tables import merge
    from model import D, R, pd
    import keren_series, zhang, screen, external, r220_check
    raw=a.raw
    def stage(key,dependencies,products,action):
        state=Path('work')/(key+'.json')
        sign={'threads':a.threads,'sources':{str(f):digest(f) for f in dependencies}}
        def report():return dict(sign,outputs={str(f):digest(f) for f in products})
        if a.resume and state.is_file() and all(Path(f).is_file() for f in products) and json.loads(state.read_text())==report():
            print('Verified local stage',key)
            return
        action()
        state.write_text(json.dumps(report(),indent=2))
    stage('itag',['keren_series.py',raw/'16sp1.fasta',raw/'anammox_itags.tar.gz',raw/'iTag_catalogue_anammox_bioreactor.xlsx'],
          [R/(s+'.csv') for s in ['itag_variants','itag_libraries','itag_otu120','itag_otu140','otu_sequences']],lambda:keren_series.main(raw))
    stage('reactor',['reclassify.R',R/'itag_variants.csv',R/'otu_sequences.csv',raw/REF,raw/'LAC_anammox.RData'],
          [R/'itag_r220.csv',R/'mag_brocadia.csv',D/'keren2020_otu_gtdb_taxonomy.csv'],
          lambda:reactor(r,raw,a.threads))
    keren_series.aggregate()
    classified=a.zhang_export or Path('work/zhang/classified.csv')
    if not a.zhang_export:
        counts=Path('work/zhang/zhang_counts_by_sequence.csv')
        if a.resume and not Path('work/denoise.json').exists() and counts.is_file() and digest(counts)=='09dbf3515163e014b3cf9058268cee0e2ee9af06d30fa9d9ec59d0d7a057cf5c':
            print('Verified FASTQ count checkpoint')
        else:
            stage('denoise',['zhang.py','source/zhang_reads.R',*files],[counts],
                  lambda:zhang.infer(files,r,a.threads))
        if a.taxonomy_from:
            classified=counts.parent/'matched.csv'
            zhang.lookup(counts,a.taxonomy_from,classified)
        else:
            stage('zhang',['zhang.py','classify_zhang.R',raw/REF,counts],[classified],
                  lambda:zhang.classify(raw/REF,r,a.threads))
    merge(raw,D,classified)
    screen.fit()
    midas(raw)
    external.compare(pd.read_csv(R/'candidates.csv'))
    call(sys.executable,'extend.py',raw)
    r220_check.compare()
    from plots import draw
    draw()
    from verify import audit
    audit()
    print('Completed', 'Zhang export' if a.zhang_export else 'FASTQ counts with verified reference labels' if a.taxonomy_from else 'raw FASTQ with new GTDB calls', 'mode. See figures/.')
if __name__=='__main__':main()

