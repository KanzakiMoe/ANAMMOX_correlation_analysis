"""Code and Zhang (2026) packaging. Read-only Git audit, never adds files, commits or pushes."""
import hashlib,argparse,subprocess,zipfile,os,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parent
ALLOW=set("""
.gitignore release.py run.py run_windows.bat sources.py verify.py
assoc.py classify_zhang.R extend.py external.py extract_midas.py figure4.py
keren_series.py mixed.py model.py plots.py r220_check.py reclassify.R
screen.py zhang.py source/extract_midas4_gtdb_subset.py source/midas.py
source/prepare_tables.py source/zhang_reads.R
""".split())
FASTQ={'data/fastq/A0923_GBT25017.bc1015--bc1060.hifi_reads.fastq.gz': '6f52aa2fa4c987adb94802642f849a77af7d8d23d0474ae91ae37440f1e3d5a0',
'data/fastq/A1022_GBT25017.bc1020--bc1060.hifi_reads.fastq.gz': 'dad798d40b727877a557563ce28bcf65338767a9a2eb8a0bb2d1d1d4bc0dcd08',
'data/fastq/B1022_GBT25017.bc1022--bc1060.hifi_reads.fastq.gz': '4ce546888507f8980cee52198d34846f1d5cf86eb5d3259ae70f030ca19395be',
'data/fastq/BLFloatedSludge_GBT25017.bc1024--bc1060.hifi_reads.fastq.gz': '1b5d53e7df8e7463dc61cb7a49e7b9b194469a08ca4592461cfd8525b44dcdca',
'data/fastq/Haru-A_GBT25003.bc1015--bc1101.hifi_reads.fastq.gz': '0bd8940c92d43f2e2e8baddc9a135086cb50f91f3b32afc03e1dcef68be23210',
'data/fastq/Haru-B_GBT25003.bc1020--bc1101.hifi_reads.fastq.gz': 'd4c35c981587424f0188cc8f1b859d45f148e5d0d32fd22f7df0eff69c56818e',
'data/fastq/Haru-LS_GBT25003.bc1008--bc1101.hifi_reads.fastq.gz': '4ff9e251c04ffe42686a63c0306efa6a9398dd0b352bfdc09a5d5ee86098279d',
'data/fastq/Haru-L_GBT25003.bc1012--bc1101.hifi_reads.fastq.gz': '3434e7b9e0abbb98c73bd9f4111a026e021eb7222fefc9ebb5ac48dcdb8dc9d3',
'data/fastq/TWTAerobic_GBT25017.bc1007--bc1062.hifi_reads.fastq.gz': '550d1b8a4652b0d7331755bc8dd5c4cd721426a5eda6cf1469334f2fba4d5b47',
'data/fastq/TWTAnaerobic_GBT25017.bc1005--bc1062.hifi_reads.fastq.gz': 'a90129e9fc1b2a4dabe0ce203eb928c596568ef5f55abf08ba33884b7019483b'}
ALLOW.update(FASTQ)
ALLOW.update(["CITATION.cff","CITATION.bib","README.md","LICENSE"])
def rules():
    names=sorted(ALLOW)
    return '# Reviewed source, citation files and exactly ten Zhang FASTQs.\n*\n/results/\n/figures/\n/docs/\n/raw/\n!/data/\n/data/*\n!/data/fastq/\n/data/fastq/*\n/input/\n/work/\n/reconstructed/\n!/source/\n/source/*\n'+''.join('!/'+s+'\n' for s in names)
def git(*argv):
    data=subprocess.check_output(['git','-C',str(ROOT),*argv])
    return set(os.fsdecode(s) for s in data.split(b'\0') if s)
def review():
    if (ROOT/'.gitignore').read_text(encoding='utf8')!=rules():raise SystemExit('Unexpected ignore rules')
    for f in ALLOW:
        path=ROOT/f
        if not path.is_file() or path.is_symlink() or path.resolve()!=ROOT.resolve()/f:raise SystemExit('Invalid source: '+f)
        if f in FASTQ:
            if hashlib.sha256(path.read_bytes()).hexdigest()!=FASTQ[f]:
                raise SystemExit('Unexpected FASTQ contents: '+f)
            continue
        if path.stat().st_size>100000:raise SystemExit('Review oversized source: '+f)
        if f.endswith('.py'):compile(path.read_bytes(),f,'exec')
def audit():
    review()
    top=Path(subprocess.check_output(['git','-C',str(ROOT),'rev-parse','--show-toplevel'],text=True,encoding='utf8').strip())
    if top.resolve()!=ROOT.resolve():raise SystemExit('Expected a project-root Git repository.')
    tracked=git('ls-files','--cached','-z')
    pending=git('ls-files','--others','--exclude-standard','-z')
    history=git('log','--all','--no-renames','--pretty=format:','--name-only','-z')
    history={n.lstrip('\n') for n in history if n.strip()}
    issues={'tracked outside allowlist':tracked-ALLOW,'unexpected untracked':pending-ALLOW,
            'private paths in history':history-ALLOW,'missing sources':ALLOW-(tracked|pending)}
    probes=['results/a.csv','results/test.py','input/table.tsv','raw/fastq/test.gz','data/private.csv','data/fastq/unapproved.fastq.gz',
            'figures/01.png','docs/report.docx','old.zip','work/internal.py','source/leak.csv','.env','plot.pdf']
    for probe in probes:
        if subprocess.run(['git','-C',str(ROOT),'check-ignore','--quiet','--no-index','--',probe]).returncode:
            issues.setdefault('unprotected',set()).add(probe)
    for k,v in issues.items():
        if v:print(k,len(v),sorted(v)[:5])
    if any(issues.values()):raise SystemExit('STOP. Do not publish this Git history.')
    print('PASS: path audit for current index, untracked files and local refs. No remote changes.')
def package():
    review()
    dest=ROOT/'ANAMMOX_v0.6.3_Zhang2026.zip'
    with tempfile.TemporaryDirectory(dir=ROOT) as tmp:
        path=Path(tmp)/dest.name
        with zipfile.ZipFile(path,'w',zipfile.ZIP_DEFLATED) as z:
            for name in sorted(ALLOW):z.write(ROOT/name,name,compress_type=zipfile.ZIP_STORED if name in FASTQ else zipfile.ZIP_DEFLATED)
        with zipfile.ZipFile(path) as z:
            if z.testzip() or set(z.namelist())!=ALLOW:raise RuntimeError('Bad release archive')
        path.replace(dest)
    print(dest,len(ALLOW),'files including 10 verified Zhang reads')
if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--zip',action='store_true',help='Package reviewed code, citations and Zhang reads. Never include .git or private files.')
    a=cli.parse_args()
    if a.zip:package()
    else:audit()

