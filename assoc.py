# SPDX-License-Identifier: MIT
"""Two-sided study-level association and random-effects synthesis."""
from model import np, pd, R, load, response, engineering, clr
from mixed import mixed_fit,bh
import math
def adjust(p):
    order=np.argsort(p)
    q=np.ones(len(p))
    q[order]=np.minimum(1,np.minimum.accumulate((np.asarray(p)[order]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1])
    return q
def associations(loader=load, output=R):
    """Fit the full screen with a selected source grouping."""
    output.mkdir(exist_ok=True, parents=True)
    m,x=loader(); y=response(m); E=engineering(m); s=m.study_id.to_numpy()
    z,cols=clr(x.to_numpy(float),np.arange(len(m)))
    groups=[np.flatnonzero(s==g) for g in sorted(set(s))]
    biggest=s[max(groups,key=len)[0]]
    print('Largest',biggest)
    b=s!=biggest
    for ix in groups:z[ix]-=z[ix].mean(0)
    rows=[];detail=[]
    for j,name in enumerate(x.columns[cols]):
        a=x[name].to_numpy(); d=np.column_stack([E,z[:,j]])
        fit=mixed_fit(y,d,s,s)
        no=mixed_fit(y[b],d[b],s[b],s[b])
        assert fit['status']==no['status']=='ok'
        bs=[];ses=[];votes=[]
        for ix in groups:
            if np.ptp(a[ix])==0:continue
            xx=z[ix,j];yy=y[ix]-y[ix].mean()
            if xx@xx<1e-8:continue
            slope=(xx@yy)/(xx@xx)
            votes.append(np.sign(slope))
            se=None
            if len(ix)>2:
                se=np.sqrt(np.sum((yy-xx*slope)**2)/(len(ix)-2)/(xx@xx))
                if se>1e-9:
                    bs.append(slope);ses.append(se)
            detail.append([name,s[ix[0]],len(ix),slope,se])
        rows.append(dict(genus=name,prevalence=(a>0).mean(),**fit,beta_no94=no['beta'],p_no94=no['p'],
            positive=votes.count(1),negative=votes.count(-1),**dersimonian_laird(np.array(bs),np.array(ses))))
    bh(rows)
    df=pd.DataFrame(rows)
    df['q_meta']=adjust(df.p_rema.fillna(1))
    df['pooled']=df.q_bh<.05
    df['opposite']=(df.positive-df.negative)*df.beta<0
    df['three']=df.pooled&(df.p_rema<.05)&(df.p_no94<.05)&(df.beta*df.beta_no94>0)&(df.beta*df.beta_rema>0)
    df['supported']=df.three&((df.positive-df.negative)*df.beta>0)
    df.sort_values(['supported','q_bh'],ascending=[False,True]).to_csv(output/'associations.csv',index=False)
    pd.DataFrame(detail,columns=['genus','study','n','slope','se']).to_csv(output/'study_slopes.csv',index=False)
    print(df.groupby(['pooled','three','supported','opposite']).size())
    print(df.loc[df.supported,['genus','beta','k_rema','q_meta']])


def dersimonian_laird(betas: np.ndarray, ses: np.ndarray):
    """DerSimonian-Laird random-effects meta-analysis across multi-sample studies."""
    k = len(betas)
    if k < 2:
        return dict(beta_rema=np.nan, se_rema=np.nan, ci_low_rema=np.nan,
                    ci_high_rema=np.nan, p_rema=np.nan, i2=np.nan, tau2=np.nan, k_rema=k)
    v = ses ** 2
    w = 1.0 / v
    mu_fe = np.sum(w * betas) / np.sum(w)
    q_stat = float(np.sum(w * (betas - mu_fe) ** 2))
    df = k - 1
    c_val = float(np.sum(w) - np.sum(w ** 2) / np.sum(w))
    tau2 = max(0.0, (q_stat - df) / c_val) if c_val > 0 else 0.0
    w_re = 1.0 / (v + tau2)
    mu_re = float(np.sum(w_re * betas) / np.sum(w_re))
    se_re = float(math.sqrt(1.0 / np.sum(w_re)))
    z = abs(mu_re / se_re) if se_re > 0 else 0.0
    p_val = math.erfc(z / math.sqrt(2.0))
    i2 = max(0.0, (q_stat - df) / q_stat) * 100.0 if q_stat > 1e-12 else 0.0
    return dict(
        beta_rema=mu_re,
        se_rema=se_re,
        ci_low_rema=mu_re - 1.959964 * se_re,
        ci_high_rema=mu_re + 1.959964 * se_re,
        p_rema=p_val,
        i2=i2,
        tau2=tau2,
        k_rema=k)
if __name__=='__main__': associations()
