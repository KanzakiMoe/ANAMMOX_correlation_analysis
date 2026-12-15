# SPDX-License-Identifier: MIT
"""Join the curated bilingual evidence to the current statistical tables."""
from pathlib import Path
import csv
from model import D
base=Path(__file__).resolve().parent
def rows(k):
 with open(base/'results'/(k+'.csv'),encoding='utf-8-sig') as f:return list(csv.DictReader(f))


def build():
    """Write both evidence CSVs, verifying candidate coverage first."""
    P=rows('positive');N=rows('negative');G={r['genus']:r for r in N+P}
    refs=(base/'references.txt').read_text(encoding='utf-8-sig').strip().splitlines()
    evidence=[i.split('|') for i in (base/'evidence.txt').read_text(encoding='utf-8-sig').strip().splitlines()]
    assert set(G)==set(u[0] for u in evidence[:20])
    allrows={r['genus']:r for r in rows('associations')}
    extras={r['genus']:r for r in rows('regrouped_only')}
    assert set(extras)==set(u[0] for u in evidence[20:])
    header_matches={i.split(';')[5] for name in ('r220_exact_headers','r220_more') for i in (D/(name+'.txt')).read_text().splitlines() if i}
    ex={i['genus']:i for i in rows('external') if i['comparison']=='all_eligible'}
    with open(base/'results/evidence.csv','w',newline='',encoding='utf-8-sig') as f:
     w=csv.writer(f);w.writerow(['Genus','Screen','Direction (46 groups)','Exact label in r220','Evidence level','Assessment','中文解读','Adjusted beta','Pool q','Synthesis q','I2 (%)','Common reference beta','Detected only beta','Without genus in denominator beta','Pass 42 groups','MiDAS rho (596 plants)','Keren matched OTUs','APA 7 references','Search terms'])
     for g,typ,en,zh,keys in evidence:
        r=allrows[g];k=[keys] if keys.startswith('Wang,') else keys.split(',')
        rr=[t.replace('*','') for t in refs if any(t.startswith(z) for z in k)]
        assert rr,g
        c=G.get(g,{})
        w.writerow([g,'Primary' if c else '42 groups only, statistics for 46 groups','Positive' if float(r['beta'])>0 else 'Negative','Yes' if g in header_matches else 'No',typ,en,zh,r['beta'],r['q_bh'],r['q_meta'],r['i2'],c.get('beta_common_reference'),c.get('beta_detected'),c.get('beta_omit_denominator'),c.get('blocked_same_sign_pass','True'),ex.get(g,{}).get('spearman_rho'),ex.get(g,{}).get('keren_otus'),'\n'.join(rr),g+' anammox bacteria wastewater metabolism'])


    with open(base/'results/evidence.csv',encoding='utf-8-sig',newline='') as f:
        entries=list(csv.reader(f))
    negative_rows=[r for r in entries[1:] if r[1]=='Primary' and r[2]=='Negative']
    assert len(negative_rows)==7
    with open(base/'results/negative_evidence.csv','w',encoding='utf-8-sig',newline='') as f:
        csv.writer(f).writerows([entries[0]]+negative_rows)

if __name__ == "__main__":
    build()
