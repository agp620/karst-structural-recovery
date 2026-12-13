"""Descriptive paired inference. Preserve group identities, duplicate offset weights and missing groups."""
from pathlib import Path
import numpy as np, pandas as pd, json, math
from itertools import product
H=Path(__file__).absolute().parents[1]
R=H/'results/tables'
E=H/'evidence'
draws=20000
def read(s):
    return pd.read_csv((R if (R/(s+'.csv')).exists() else E)/(s+'.csv'))
def save(s,df):
    pd.DataFrame(df).to_csv(R/(s+'.csv'),index=False,float_format='%.10g')
def close(a,b):
    np.testing.assert_allclose(a,b,rtol=0,atol=2e-6)
def boot(n,seed=20261214):
    return np.random.default_rng(seed).integers(0,n,size=(draws,n))
signs=np.array(list(product([-1.,1.],repeat=12)))
def summary(x,idx,perm=False):
    x=np.asarray(x,float)
    assert np.all(np.isfinite(x))
    n=len(x)
    v=x.mean()
    lo,hi=np.percentile(x[idx].mean(axis=1),[2.5,97.5])
    loo=(x.sum()-x)/(n-1)
    r=dict(n=n,delta=v,lo=lo,hi=hi,pos=(x>1e-9).sum(),neg=(x< -1e-9).sum(),loo_min=min(loo),loo_max=max(loo))
    if perm:r['p_sign']=np.mean(abs(signs@x)>=abs(x.sum())-1e-8)
    return r
metrics=['coverage_10','coverage_20','coverage_50','coverage_100','integral_pct','union_pct','full_pct','mean_precision60_pct','mean_symmetric_p90_m','hit30_pct','hit60_pct','hit90_pct','hit120_pct','branch_recall60_pct','loop_count_match_pct','topology_exact_pct','topology_located_pct','north_pct','both_pct','strict_pct','deep_recovered_pct','common_edge_pct']
P={'initial':[(c,o) for c in ('V1','V2','V3') for o in ('O1','O2')],'tree':[('V2','O2'),('V3','O2')],'fresh':[('V2','O2'),('V4','O2')],'combined':[('V2','O2')]}
def inference():
    base=read('initial_groups')
    for tag in ['initial','fresh','tree']:
        nt=read(tag+'_networks')
        assert nt.groupby(['case','rep','layout','slot']).seed.nunique().max()==1
        assert nt.groupby(['case','rep','layout','slot']).size().eq(2).all()
    df=pd.concat([base,read('fresh_groups'),read('tree_groups')],ignore_index=True)
    add=df.query("batch!='tree' and case=='V2' and layout=='O2'").copy()
    add['batch']='combined'
    df=pd.concat([df,add],ignore_index=True)
    a0=read('s1_group_scores').query("method in ('G1','G2')")
    fields=list(set(metrics)&set(a0.columns)&set(base.columns))+['attempts','passed']
    keys=['case','layout','scope','method','rep']
    for src,ref in [(base.query("scope!='own'"),a0),(read('exchange_groups'),read('s4_group_scores').query("scope=='all'").assign(layout='O2'))]:
        a=src.set_index(keys)
        b=ref.set_index(keys).loc[a.index]
        for k in set(fields)&set(b.columns):close(a[k],b[k])
    original=read('s2_effects').set_index(['case','layout','scope','metric'])
    records=[];raw=[];screen=[];loo=[];rng=np.random.default_rng(20261213)
    for tag,conds in P.items():
        for c,o in conds:
            s=df[(df.batch==tag)&(df.case==c)&(df.layout==o)]
            allx=s[s.scope=='all']
            study=c+o+'_'+tag
            screen.append(dict(study=study,generated=int(allx.attempts.sum()/2),g1=allx[allx.method=='G1'].passed.sum(),g2=allx[allx.method=='G2'].passed.sum(),both=s[(s.scope=='joint')&(s.method=='G1')].attempts.sum(),joint_groups=len(s[(s.scope=='joint')&(s.method=='G1')])))
            for scope in ['all','joint','own']:
                d=s[s.scope==scope]
                g=[d[d.method==k].set_index('rep').sort_index() for k in ('G1','G2')]
                ix=g[0].index.intersection(g[1].index)
                if len(ix)<2:continue
                a,b=[x.loc[ix] for x in g]
                idx=rng.integers(0,12,(draws,12)) if tag=='initial' and scope!='own' else boot(len(ix))
                for k in metrics:
                    if a[k].isna().all():continue
                    dif=(b[k]-a[k]).to_numpy()
                    meta=dict(study=study,case=c,layout=o,batch=tag,scope=scope,metric=k)
                    stats=summary(dif,idx,tag=='initial' and scope=='all')
                    key=c,o,scope,k
                    if tag=='initial' and key in original.index:
                        prev=original.loc[key]
                        close([stats['delta'],stats['lo'],stats['hi']],[prev.difference,prev.ci_low,prev.ci_high])
                    records.append(dict(meta,g1=a[k].mean(),g2=b[k].mean(),**stats))
                    if scope=='all':
                        for rep,v in zip(ix,dif):
                            raw.append(dict(meta,rep=rep,g1=a.loc[rep,k],g2=b.loc[rep,k],delta=v))
                            loo.append(dict(meta,omit=rep,delta=(dif.sum()-v)/(len(ix)-1)))
    save('contrasts',records);save('paired',raw);save('leave_one_out',loo);save('screening',screen)
    # Paired interaction: the *same* observation groups under two different generators.
    raw=pd.DataFrame(raw)
    it=[]
    for c in ['V2','V3']:
        for k in metrics:
            x=raw[(raw.case==c)&(raw.layout=='O2')&(raw.metric==k)&raw.batch.isin(['initial','tree'])]
            if len(x):
                p=x.pivot(index='rep',columns='batch',values='delta')
                it.append(dict(case=c,metric=k,**summary(p.tree-p.initial,boot(12),True)))
    save('generator_interaction',it)
    groups=read('initial_partition')
    for data in [groups.query("case=='V2' and layout=='O2'"),read('fresh_partition').query("case=='V2'")]:
        close(data.shared+data.net_unique,data.total)
        close(data.near+data.upstream+data.other,data.total)
    print('Checked primary group scores, archived intervals and exchange scores')
def nested():
    x=read('allocation_groups')
    keys=['rep','subset','offset','method']
    x=x.set_index(keys).sort_index()
    ref=read('s3_schedules').query("scope=='all'").rename(columns={'scheme':'method'}).set_index(keys).sort_index()
    assert x.index.equals(ref.index)
    for k in ['coverage_20','hit60_pct']:
        close(x[k],ref['G2_'+k])
    g=x.groupby(level=['rep','subset','method']).mean(numeric_only=True)
    rng=np.random.default_rng(20261215)
    ix=rng.integers(0,12,(draws,12))
    sub=rng.integers(0,5,(draws,12,5))
    out=[]
    for k in ['coverage_20','hit60_pct']:
        p=g[k].unstack()
        for a,b in [('B4','B1'),('B1','C1'),('C4','C1')]:
            diff=(p[a]-p[b]).unstack('subset').values
            v=diff[ix[:,:,None],sub].mean((1,2))
            lo,hi=np.percentile(v,[2.5,97.5])
            out.append(dict(metric=k,pair=a+'-'+b,nested_low=lo,nested_high=hi,subset_min=min(diff.mean(0)),subset_max=max(diff.mean(0)),**summary(diff.mean(1),boot(12,301214),True)))
    save('nested',out)
    save('allocation_by_set',g.reset_index())
    print('Nested estimates',[(r['metric'],r['pair'],*[round(r[q],3) for q in ['delta','nested_low','nested_high']]) for r in out])
def exchange():
    y=pd.concat([read('initial_groups'),read('exchange_groups')])
    out=[]
    for k in ['coverage_20','hit60_pct','mean_precision60_pct','mean_symmetric_p90_m']:
        m=y.query("case=='V2' and layout=='O2' and scope=='all'").pivot(index='rep',values=k,columns='method')
        a,b,c,d=[m[t] for t in ['G1','U2H1','U1H2','G2']]
        for name,z in [('U|H1',b-a),('U|H2',d-c),('H|U1',c-a),('H|U2',d-b),('U',(b-a+d-c)/2),('H',(c-a+d-b)/2),('UxH',d-b-c+a),('I',m['G2-I']-d)]:
            out.append(dict(metric=k,term=name,**summary(z,boot(12),True)))
    save('factorial',out)
if __name__=='__main__':
    inference();nested();exchange()
