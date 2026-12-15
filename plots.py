# SPDX-License-Identifier: MIT
"""Render the four association figures without an interactive display."""
from model import ROOT, R, pd, np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
navy='#264B74';teal='#00796D';orange='#BA501B';gray='#D9E3EA'
def draw():
    dst=ROOT/'figures';dst.mkdir(exist_ok=True)
    plt.rcParams.update({'font.size':11,'axes.titlesize':13,'axes.titleweight':'bold','axes.titlepad':10,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.edgecolor':'#ADB8C3','axes.labelcolor':navy,'text.color':navy,'xtick.color':navy,'ytick.color':navy})
    def save(name):
        for ext in ['png','pdf']:plt.savefig(dst/(name+'.'+ext),dpi=250)
        plt.close()
    a=pd.read_csv(R/'candidates.csv').sort_values('beta').reset_index(drop=True)
    f,(ax,b)=plt.subplots(1,2,figsize=(12,6),layout='constrained',gridspec_kw={'width_ratios':[1.35,1]})
    for k in [ax,b]:
        k.set_ylim(-.65,19.7);k.set_yticks(range(20),a.genus if k==ax else ['']*20,fontsize=10)
        k.tick_params(axis='y',length=0);k.grid(axis='y',color='#E6EDF0',lw=.8);k.set_axisbelow(True)
        k.axvline(0,color=navy,lw=.9)
    for j,r in a.iterrows():
        col=teal if r.beta>0 else orange
        ax.plot([r.ci_low,r.ci_high],[j,j],color=col,lw=1.6)
        ax.scatter(r.beta,j,color=col,marker='D' if r.both_fdr else 'o',s=45 if r.both_fdr else 24,zorder=4)
        b.barh(j,r.positive,color=teal,height=.66)
        b.barh(j,-r.negative,color=orange,height=.66)
        for sign,n in [(-1,r.negative),(1,r.positive)]:
            if n:b.text(sign*(n+1),j,str(n),va='center',ha='right' if sign<0 else 'left',fontsize=9)
    ax.set(title='A   Within-source association',xlabel='Adjusted slope and 95% confidence interval',xlim=(-.59,.69))
    b.set(title='B   Source groups by direction',xlabel='Negative votes                  Positive votes',xlim=(-32,24),xticks=[-30,-20,-10,0,10,20],xticklabels=[30,20,10,0,10,20])
    save('01_screen')
    a=a[a.beta<0].reset_index(drop=True)
    f,(ax,b)=plt.subplots(1,2,figsize=(11.6,4.7),layout='constrained')
    for k in (ax,b):
        k.set_ylim(-1.25,6.55);k.set_yticks(range(7),a.genus if k==ax else ['']*7);k.tick_params(axis='y',length=0)
        k.grid(axis='y',color='#E6EDF0');k.set_axisbelow(True);k.axvline(0,color=navy,lw=.9,ls='--')
        k.set_xlim(-.5,.12)
    for j,r in a.iterrows():
        ax.plot([r.minimum_omit_beta,r.maximum_omit_beta],[j,j],color=orange,lw=3)
        ax.scatter(r.beta,j,s=50,color=navy,zorder=4)
        b.plot([r.beta,r.beta_common_reference],[j,j],color='#B1BFCC',lw=2)
    b.scatter(a.beta,a.index,s=47,color=orange,label='Primary',zorder=4)
    b.scatter(a.beta_common_reference,a.index,s=55,color=teal,marker='D',label='Common genera',zorder=4)
    b.legend(loc='lower left',frameon=False,fontsize=9,ncol=2)
    ax.set(title='A   Removing one source',xlabel='Full slope and range across 46 omissions')
    b.set(title='B   Changing the log reference',xlabel='Slope relative to each reference set')
    save('02_stability')
    pts=pd.read_csv(R/'points.csv');cc=pd.read_csv(R/'curves.csv')
    f,axes=plt.subplots(1,2,figsize=(11,4.6),layout='constrained')
    for ax,g in zip(axes,['Tellurimicrobium','Hyphomicrobium_A']):
        q=cc[cc.genus==g];p=pts[pts.genus==g]
        ax.axhline(0,color=gray);ax.axvline(0,color=gray)
        ax.scatter(p.x,p.partial,color='#7594AF',alpha=.47,s=16)
        ax.plot(q.x,q.linear,'--',color=navy,label='Linear component',lw=2)
        ax.plot(q.x,q.hybrid,color=orange,label='Linear + residual',lw=2.5)
        ax.set(title=g,xlabel='Within-group CLR deviation',ylabel='Partial log-odds contrast')
        ax.legend(frameon=False,fontsize=9)
    save('03_hybrid')

    e=pd.read_csv(R/'external.csv')
    f,(ax,b)=plt.subplots(1,2,figsize=(11.4,4.6),layout='constrained',gridspec_kw={'width_ratios':[1.12,1]})
    sub=e[(e.comparison=='all_eligible')&e.spearman_rho.notna()].sort_values('spearman_rho')
    z=e[e.genus=='Paracoccus'].iloc[[3,2,1,0]]
    for k,q,labels,title in [(ax,sub,sub.genus,'A   Five matched genera'),(b,z,['Deepest library (596)','Activated sludge (488)','All eligible (596)','Selected subset (100)'],'B   Paracoccus by sample set')]:
        k.axvline(0,color=navy,lw=.9);k.set_yticks(range(len(q)),labels,fontsize=10);k.tick_params(axis='y',length=0)
        for j,r in enumerate(q.itertuples()):
            x=r.spearman_rho;col=teal if x>0 else orange
            k.barh(j,x,height=.43,color=col)
            k.text(x+(.01 if x>0 else -.01),j,f'{x:.3f}',va='center',ha='left' if x>0 else 'right',fontsize=10)
        k.set(title=title,xlabel='Between-plant Spearman ρ',xlim=(-.18,.34) if k==ax else (-.26,.035),ylim=(-.55,len(q)-.45))
    save('04_midas')
if __name__=='__main__':draw()
