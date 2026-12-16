"""Create the paired plant and reactor comparison and a candidate audit."""
from model import *
from scipy.stats import spearmanr
from plots import plt,navy,orange,teal
def make():
    d=pd.read_csv(R/'midas_all_levels.csv')
    a=d[d['sample']=='all']
    old=pd.read_csv(R/'external.csv')
    hits=pd.read_csv(R/'candidates.csv').set_index('genus')
    q=a[a.tier=='genus'].set_index('genus').loc[hits.index].copy()
    assert np.allclose(q.rho,old[old.comparison=='all_eligible'].set_index('genus').loc[hits.index].spearman_rho,equal_nan=True)
    for tier in ['relaxed','strict','accession','family_cluster']:
        p=a[a.tier==tier].set_index('genus')
        for k in ['test_label','rho','plants','q']:q[tier+'_'+k]=p[k]
    q['beta']=hits.beta
    q['deepest']=old[old.comparison=='deepest'].set_index('genus').spearman_rho
    q['status']=np.select([q.rho.notna(),q.raw_label_asv>0],['estimable','confidence below 0.50'],default='label not assigned in V4 r89')
    k=[]
    for length in [140,120]:
        t=pd.read_csv(R/f'itag_relative{length}.csv',index_col=0)
        t.index=pd.to_datetime(t.index,format='%Y_%m%d')
        assert len(t)==55 and t.index.is_monotonic_increasing and t.index.is_unique
        day=(t.index-t.index.min()).days
        assert day.max()==437
        for g in ('Agriterribacter','Paracoccus'):
            x=t[g].values;y=t.Brocadia.values
            for test,v,w in [('level',x,y),('change',np.diff(x),np.diff(y)),('candidate_first',x[:-1],y[1:]),('target_first',x[1:],y[:-1]),('daily_change',np.diff(x)/np.diff(day),np.diff(y)/np.diff(day))]:
                k.append([g,length,test,len(v),int((x>0).sum()),spearmanr(v,w)[0]])
        if length==140:
            print('intervals',min(np.diff(day)),max(np.diff(day)))
            t[['Brocadia','Agriterribacter','Paracoccus']].assign(day=day).to_csv(R/'keren_dates.csv')
    k=pd.DataFrame(k,columns='genus bp test n days_detected rho'.split())
    k.to_csv(R/'keren_correlations.csv',index=False)
    print(k.to_string(index=False))
    for test in ['level','change']:q['keren_'+test]=k[(k.bp==140)&(k.test==test)].set_index('genus').rho
    q.to_csv(R/'audit_candidates.csv',encoding='utf-8-sig')
    audit=q[['beta','raw_label_asv','relaxed_rho','rho','strict_rho','plants','q','q20','deepest','accession_rho','family_cluster_test_label','family_cluster_rho','keren_level','keren_change']].copy()
    audit.insert(1,'MiDAS 判读',np.select([q.rho.notna(),q.raw_label_asv>0],['可估计','低于 0.50，仅探索'],default='V4 r89 无对应属标签'))
    audit.columns=['主模型 β','MiDAS 判读','阈值前同名 ASV 数','属 ρ ≥0.30','属 ρ ≥0.50','属 ρ ≥0.80','≥0.50 检出厂数（总 596）','BH q（可估计）','BH q（全部候选）','最深文库 ρ','登录号复核 ρ','科级参照名','科级 ρ（非属级）','反应器 140 bp ρ','反应器相邻变化 ρ']
    audit.loc[q.rho.isna(),'≥0.50 检出厂数（总 596）']=np.nan
    direct=pd.read_csv(R/'r220_sensitivity.csv').pivot(index='genus',columns='boot',values='rho')
    for boot in (50,80):audit[f'反应器短序列 r220 ≥{boot}% ρ']=direct[boot]
    audit.index.name='候选属'
    audit.to_csv(R/'Figure4_genera_ZH_v0.6.3.csv',encoding='utf-8-sig',na_rep='NA',float_format='%.6g')
    plt.rcParams.update({'font.size':10,'axes.titlesize':12,'axes.titleweight':'bold','axes.titlepad':12,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.edgecolor':'#ADB8C3','axes.labelcolor':navy,'text.color':navy,'xtick.color':navy,'ytick.color':navy})
    f,(ax,b)=plt.subplots(1,2,figsize=(12,4.85),layout='constrained',gridspec_kw={'width_ratios':[1.1,1]})
    order=q[q.relaxed_rho.notna()].sort_values(['rho','relaxed_rho'],na_position='first').index.tolist()
    low=int(q.loc[order,'rho'].isna().sum())
    ax.axvline(0,c=navy,lw=1)
    ax.set_yticks(range(len(order)),order)
    for n,(col,hue,shape,off,lab) in enumerate([('relaxed_rho','#9685AE','^',-.21,'0.30'),('rho',navy,'o',0,'0.50'),('strict_rho','#159988','s',.21,'0.80')]):
        ax.scatter(q.loc[order,col],np.arange(len(order))+off,c=hue,marker=shape,s=47,label=lab,zorder=4)
    ax.axhline(low-.5,color='#879FB1',ls='--',lw=.8)
    if low:ax.text(.127,.05,'Below 0.50',va='center',fontsize=9,color='#796297')
    ax.legend(frameon=False,ncol=3,loc='lower center',bbox_to_anchor=(.5,.015),fontsize=9)
    ax.set(title='A   MiDAS 4, 596 plants',xlabel='Spearman ρ by genus confidence cutoff',xlim=(-.16,.27),ylim=(-1.55,len(order)-.35),xticks=[-.1,0,.1,.2])
    labels=['Agriterribacter\n55 dates','Agriterribacter\n54 changes','Paracoccus\n55 dates','Paracoccus\n54 changes']
    vals=k[(k.bp==140)&k.test.isin(['level','change'])].rho.values
    b.barh([3,2,1,0],vals,color=[navy,orange,navy,orange],height=.48)
    b.set_yticks([3,2,1,0],labels)
    for i,v in enumerate(vals):b.text(v-.025,3-i,f'{v:.3f}',va='center',ha='right',fontsize=10)
    b.axvline(0,color=navy,lw=1)
    r2=pd.read_csv(R/'r220_sensitivity.csv')
    for cutoff,shift,mark,clr0 in [(50,.10,'D','#FFCC40'),(80,-.10,'o','white')]:
        vec=r2[r2.boot==cutoff].set_index('genus').reindex(['Agriterribacter','Paracoccus'])[['rho','delta_rho']].values.ravel()
        b.scatter(vec,np.array([3,2,1,0])+shift,label='r220 ≥'+str(cutoff),marker=mark,c=clr0,s=43,edgecolor='#142D47',lw=.85,zorder=4)
    b.legend(ncol=2,frameon=False,loc='lower center',bbox_to_anchor=(.50,.015),fontsize=9)
    b.set(title='B   One reactor, 437 days',xlabel='Spearman ρ with Brocadia read fraction',xlim=(-1.12,.03),ylim=(-1.18,3.6))
    for ax0 in (ax,b):
        ax0.tick_params(axis='y',length=0,pad=5)
        ax0.grid(axis='x',color='#DEE6ED',lw=.65);ax0.set_axisbelow(True)
    for ext in ('png','pdf'):plt.savefig(ROOT/'figures'/('04_midas.'+ext),dpi=270)
    plt.close()
if __name__=='__main__':make()

