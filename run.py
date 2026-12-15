# SPDX-License-Identifier: MIT
"""Run both groupings and a descriptive residual learner, never a growth forecast."""
from model import R, np, pd, load, response, engineering, clr
import assoc
from mixed import mixed_fit
def blocked():
    m,x=load()
    m.loc[['SRR'+str(k) for k in range(12906869,12906874)],'study_id']='uncertain'
    return m,x
def center(x,s):
    z=x.copy()
    for g in np.unique(s):
        t=s==g
        z[t]-=x[t].mean(axis=0)
    return z
def kernel(x,t):
    return np.exp(-.5*(x[:,None]-t[None,:])**2)
def run():
    m,x=load()
    y=response(m);s=m.study_id.values;E=engineering(m)
    a=pd.read_csv(R/'associations.csv')
    b=pd.read_csv(R/'blocked/associations.csv').set_index('genus')
    hits=a[a.supported].copy()
    hits['blocked_q_meta']=hits.genus.map(b.q_meta)
    hits['blocked_same_sign_pass']=hits.genus.map(b.supported) & (hits.genus.map(b.beta)*hits.beta>0)
    z,ids=clr(x.values,np.arange(len(m)))
    z=center(z,s)
    common=x.columns[(x>0).mean()>=.80]
    checks=[];deletions=[];curves=[];samples=[]
    for row in hits.itertuples():
        g=row.genus;u=z[:,list(x.columns[ids]).index(g)]
        d=np.column_stack([E,u])
        for st in sorted(set(s)):
            t=s!=st
            f=mixed_fit(y[t],d[t],s[t],s[t])
            deletions.append([g,st,f['beta'],f['p']])
        # Estimate regression coefficients and empirical Bayes random intercepts.
        matrix=np.column_stack([d,y])
        vi=matrix.copy()
        for st in np.unique(s):
            t=s==st
            vi[t]-=matrix[t].sum(0)*row.study_var/(row.residual_var+t.sum()*row.study_var)
        co=np.linalg.solve(d.T@vi[:,:-1],d.T@vi[:,-1])
        assert abs(co[-1]-row.beta)<1e-6
        r=vi[:,-1]-vi[:,:-1]@co
        good=(x[g].groupby(s).transform('nunique')>1).values
        fit=mixed_fit(y[good],d[good],s[good],s[good])
        # Use only groups with variable observed counts to describe curvature.
        xx=u[good];v=xx/xx.std()
        w=np.linalg.solve(kernel(v,v)+np.eye(len(v)),r[good])
        lo,hi=np.quantile(xx,[.25,.75])
        grid=np.linspace(*np.quantile(xx,[.025,.975]),121)
        def effect(t):
            return row.beta*t+(kernel(t/xx.std(),v)-kernel(np.zeros(1),v))@w
        for p,j in zip(grid,effect(grid)):curves.append([g,p,p*row.beta,j])
        for k in np.flatnonzero(good):samples.append([g,m.index[k],u[k],r[k]+row.beta*u[k],s[k]])
        # Sensitivity to the reference population and a shared denominator.
        ref=x[common.drop(g,errors='ignore')].values
        alternative=np.log(np.where(x[g]>0,x[g],.5))-np.log(np.where(ref==0,.5,ref)).mean(1)
        fref=mixed_fit(y,np.column_stack([E,center(alternative,s)]),s,s)
        rest=(m.total_asv_reads-m.brocadiales_reads-x[g]).values
        assert min(rest)>=0
        newy=np.log(np.maximum(m.brocadiales_reads.values,.5)/np.maximum(rest,.5))
        fden=mixed_fit(newy,d,s,s)
        present=x[g].values>0
        fp=mixed_fit(y[present],np.column_stack([E[present],center(u[present],s[present])]),s[present],s[present])
        checks.append([g,fref['beta'],fden['beta'],int(present.sum()),fp.get('beta',np.nan),good.sum(),fit.get('beta',np.nan),fit.get('p',np.nan),lo,hi,row.beta*(hi-lo),np.diff(effect(np.array([lo,hi])))[0]])
    ds=pd.DataFrame(deletions,columns=['genus','excluded','beta','p'])
    ds.to_csv(R/'omissions.csv',index=False)
    hits=hits.merge(pd.DataFrame(checks,columns=['genus','beta_common_reference','beta_omit_denominator','n_detected','beta_detected','n_variable','beta_variable','p_variable','Q1','Q3','linear_gap','hybrid_gap']))
    hits['minimum_omit_beta']=hits.genus.map(ds.groupby('genus').beta.min())
    hits['maximum_omit_beta']=hits.genus.map(ds.groupby('genus').beta.max())
    hits['both_fdr']=hits.q_meta<.05
    hits['direction']=np.where(hits.beta>0,'Positive','Negative')
    hits=hits.sort_values(['direction','q_meta'])
    hits.to_csv(R/'candidates.csv',index=False)
    for label,t in hits.groupby('direction'):t.to_csv(R/(label.lower()+'.csv'),index=False)
    b[b.supported & ~b.index.isin(hits.genus)].to_csv(R/'regrouped_only.csv')
    from external import compare
    compare(hits)
    pd.DataFrame(curves,columns=['genus','x','linear','hybrid']).to_csv(R/'curves.csv',index=False)
    pd.DataFrame(samples,columns=['genus','sample','x','partial','group']).to_csv(R/'points.csv',index=False)
    print(hits[['genus','beta_common_reference','beta_omit_denominator','n_detected','beta_detected','n_variable','beta_variable','p_variable','minimum_omit_beta','maximum_omit_beta','linear_gap','hybrid_gap']].round(4).to_string(index=False))
def main():
    import argparse
    from verify import preflight, audit
    from catalogue import build

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", action="version", version="ANAMMOX_correlation_analysis 0.6.2")
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument('--check-inputs', action='store_true', help='Check 14 SHA-256 hashes only.')
    modes.add_argument('--verify', action='store_true', help='Check an existing analysis.')
    modes.add_argument('--plots-only', action='store_true', help='Redraw from existing result tables.')
    args = parser.parse_args()
    if args.verify:
        audit()
        return
    preflight()
    if args.check_inputs:
        return
    if not args.plots_only:
        print('Running the 46-group and 42-group screens...')
        assoc.associations()
        assoc.associations(loader=blocked, output=R/'blocked')
        print('Running sensitivity analyses and external comparisons...')
        run()
    elif not (R/'candidates.csv').exists():
        parser.error('Run python run.py first to generate results.')
    import os, subprocess, sys
    if os.environ.get("ANAMMOX_RAW") and not args.plots_only:
        subprocess.run([sys.executable,str(R.parent/"extend.py"),os.environ["ANAMMOX_RAW"]],check=True)
    for file in ("midas_all_levels.csv","r220_sensitivity.csv","itag_relative120.csv","itag_relative140.csv"):
        if not (R/file).is_file():
            parser.error('Missing Figure 4 inputs. Run rebuild_062.py with local originals first.')
    from plots import draw
    draw()
    build()
    audit()


if __name__ == '__main__':
    main()
