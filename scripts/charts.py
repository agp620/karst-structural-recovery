"""Figures derived from local review tables. Run from any directory using Python."""
from pathlib import Path
import csv, json, os
H=Path(__file__).absolute().parents[1]
D=H/'evidence'
F=H/'source/figures'
os.environ.setdefault('MPLCONFIGDIR',str(H/'tmp/mpl'))
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle,FancyBboxPatch
from matplotlib.lines import Line2D
import numpy as np
ink='#183247'; blue='#32639A'; teal='#007C73'; red='#AF481F'; grey='#536879'; grid='#D9E2E6'
mpl.rcParams.update({'font.size':9,'axes.titlesize':10,'axes.titleweight':'bold','axes.titlelocation':'left',
'text.color':ink,'axes.labelcolor':ink,'axes.edgecolor':grey,'xtick.color':grey,'ytick.color':grey,
'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.7,'xtick.labelsize':8,'ytick.labelsize':8,
'font.family':'DejaVu Sans','pdf.fonttype':42,'legend.frameon':False,'lines.linewidth':1.7})
def read(s):
    with (D/(s+'.csv')).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def put(fig,n):
    fig.savefig(F/f'Fig{n}.pdf',bbox_inches='tight',pad_inches=.08,metadata={'CreationDate':None,'ModDate':None,'Creator':'Reproducible analysis / Matplotlib'})
    plt.close(fig)
def axis(a):
    a.grid(axis='y',color=grid,lw=.65)
    a.set_axisbelow(True)
cases=['V1','V2','V3']
pairs=[(c,o) for c in cases for o in ['O1','O2']]
eff={(r['case'],r['layout'],r['metric']):r for r in read('s2_effects') if r['scope']=='all'}

import pandas as pd,sys
T=H/'results/tables'
def data(s):return pd.read_csv(T/(s+'.csv'))
pairs2=[c+o+'_initial' for c,o in pairs]
metrics=['coverage_20','hit60_pct','mean_precision60_pct','topology_exact_pct']
def fig1():
    fig,a=plt.subplots(figsize=(8.4,4.55));a.set(xlim=(0,100),ylim=(0,100));a.axis('off')
    def box(x,y,w,h,title,sub,col):
        a.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.05,rounding_size=1.35',fc=col+'0C',ec=col,lw=1))
        a.text(x+w/2,y+h*.70,title,va='center',ha='center',fontsize=10,color=col,weight='bold')
        a.text(x+w/2,y+h*.28,sub,va='center',ha='center',fontsize=8.7)
    def arr(x,y,u,v):
        a.annotate('',(u,v),(x,y),arrowprops=dict(arrowstyle='-|>',color=grey,lw=1,shrinkA=0,shrinkB=0))
    box(1,81,28,17,'Uncertain inputs','Observations → geology',ink)
    box(35,81,30,17,'Search-count budget','32 attempts per arm',blue)
    box(71,81,28,17,'Spatial outputs','Paths • voxels • graphs',ink)
    arr(29.4,89,34.6,89);arr(65.4,89,70.6,89)
    a.plot([85,85,31,31],[81,77,77,74],c=grey,lw=1);arr(31,75,31,71);arr(85,77,85,71)
    a.text(31,66,'With a prescribed reference',size=11,ha='center',weight='bold',color=teal)
    a.text(83.5,66,'Without a reference',size=11,ha='center',weight='bold',color=red)
    for i,(t,s) in enumerate([('1    Spatial recovery','Priority volume → coverage   /   precision   /   P90'),('2    Event recovery','Point hit   /   full passage   /   located merge'),('3    Topological recovery','Branch positions   /   cycles   /   located graph')]):
        box(1,49-16*i,61,13,t,s,teal)
    box(67,43,32,19,'Screening','Accepted networks\nComparable groups',red)
    arr(83,42.6,83,36.4)
    box(67,17,32,19,'Repeatability','Weighted overlap by scale\nSingle path vs. set'.replace('path','network'),red)
    arr(31,16.4,31,12);arr(83,16.4,83,12)
    a.add_patch(Rectangle((1,0),98,11,color=ink))
    a.text(50,5.5,'Choose a survey volume, test a connection or report a corridor at a stated scale',color='white',weight='bold',fontsize=8.7,ha='center',va='center')
    put(fig,1)
def curves(ax,c,o):
    p=data('contrasts')
    l=p[(p.study==c+o+'_initial')&(p.scope=='all')].set_index('metric')
    for col,m,style,t in [(blue,'g1','o--','Single fit'),(teal,'g2','s-','Ensemble')]:
        y=[l.loc['coverage_'+str(v),m] for v in (10,20,50,100)]
        q=data('paired').query("batch=='initial' and case==@c and layout==@o")
        yy=q.pivot(index='rep',columns='metric',values=m)[['coverage_'+str(v) for v in (10,20,50,100)]].to_numpy()
        assert len(yy)==12
        samples=np.random.default_rng(20261214).integers(0,len(yy),size=(20000,len(yy)))
        lo,hi=np.percentile(yy[samples].mean(axis=1),[2.5,97.5],axis=0)
        ax.fill_between([.1,.2,.5,1],lo,hi,color=col,alpha=.14,lw=0)
        ax.plot([.1,.2,.5,1],y,style,c=col,label=t,ms=4)
    ax.set_title(c+'   /   '+o,fontsize=10)
    ax.axvline(.2,lw=.85,c=grey,alpha=.6,zorder=0)
    ax.set(xscale='log',xticks=[.1,.2,.5,1],xticklabels=['0.1','0.2','0.5','1'])
    ax.minorticks_off();axis(ax);ax.set_ylim(bottom=0)
def ecdf(ax,d):
    for col,k,sty in [(blue,'G1','--'),(teal,'G2','-')]:
        z=np.sort(d.loc[d.method==k,'crossing_m'].fillna(np.inf))
        ax.step(np.r_[0,z],np.arange(len(z)+1)/len(z)*100,where='post',c=col,ls=sty,lw=1.55,label=k)
    for r in [30,60,90,120]:ax.axvline(r,color=grey,lw=.55,alpha=.5)
    ax.set(ylim=(0,101),xlim=(0,350),xticks=[0,60,120,200,300])
    axis(ax)
def fig4():
    f=plt.figure(figsize=(7.7,6.15),layout='constrained')
    a=f.add_gridspec(3,6,height_ratios=[1,1,1.1])
    for i,o in enumerate(['O1','O2']):
        for j,c in enumerate(cases):
            ax=f.add_subplot(a[i,j*2:j*2+2]);curves(ax,c,o)
            if j==0:ax.set_ylabel('Coverage (%)')
            if i:ax.set_xlabel('Prioritized volume (%)')
            if not i and j==0:ax.legend(fontsize=7.3,loc='upper left',handlelength=1.5)
    for j,tag in enumerate(['initial','fresh']):
        ax=f.add_subplot(a[2,3*j:3*j+3])
        d=data(tag+'_networks').query("case=='V2' and layout=='O2'")
        ecdf(ax,d)
        ax.set_title('V2 O2   /   '+['Original 12 groups','Follow-up, 18 groups'][j])
        if not j:ax.set_ylabel('Target hits (%)')
        ax.set_xlabel('Crossing tolerance (m)')
    put(f,4)
def fig5():
    d=data('initial_networks').query("layout=='O2'")
    f,axs=plt.subplots(1,3,figsize=(8.1,3.55),layout='constrained')
    sets=[[('Hit','hit60'),('Branch at target','branch_hit60'),('Graph match','topology_exact'),('Located graph','topology_located')],[('Hit','hit60'),('Full north passage','north'),('Both paths','both'),('Located merge','strict')],[('Hit','hit60'),('One cycle','loop_count_match'),('Graph match','topology_exact'),('Deep arc','deep_recovered')]]
    for j,ax in enumerate(axs):
        ax.set_title(['a   V1   Branch','b   V2   Window','c   V3   Bypass'][j])
        for i,(label,k) in enumerate(sets[j]):
            ax.text(1,3-i+.32,label,size=9,weight='bold')
            for offset,m,col in [(.08,'G1',blue),(-.17,'G2',teal)]:
                n=d.loc[(d.method==m)&(d.case==cases[j]),k].sum()
                y=3-i+offset
                ax.hlines(y,0,n,color=col,lw=3.4)
                ax.scatter(n,y,c=col,s=13)
                ax.text(n+4,y,str(int(n)),color=col,fontsize=8.4,va='center')
        ax.set(xlim=(-2,138),ylim=(-.44,3.69),xticks=[0,40,80,120],yticks=[],xlabel='Count out of 384')
        ax.spines['left'].set_visible(False)
    f.legend(handles=[Line2D([],[],color=blue,label='G1   Single fit'),Line2D([],[],color=teal,label='G2   Ensemble')],ncol=2,loc='lower center',bbox_to_anchor=(.5,-.12))
    put(f,5)
def fig2():
    f,axs=plt.subplots(2,3,figsize=(7.5,4.6),layout='constrained')
    for j,c in enumerate(cases):
        t=json.loads((D/f's1_{c}.json').read_bytes());g=t['geology']
        a,b=axs[:,j]
        a.set_title(['a   V1   Single junction','b   V2   Shared passage','c   V3   One cycle'][j])
        x,y=np.meshgrid(np.arange(0,2000,5)+2.5,np.arange(0,1000,5)+2.5)
        h=np.full_like(x,g['thickness'])
        if 'thin' in g:
            u,v,m,sx,sy=g['thin'];h-=(h-m)*np.exp(-.5*(((x-u)/sx)**2+((y-v)/sy)**2))
        for u,v,w,l in g['windows']:h[(x>=u-w/2)&(x<u+w/2)&(y>=v-l/2)&(y<v+l/2)]=0
        img=a.imshow(h,origin='lower',extent=[0,2000,0,1000],vmin=0,vmax=50,cmap='Blues',aspect='auto',interpolation='nearest')
        for n,e in enumerate(t['edges']):
            x,y,z=np.array(e['xyz_m']).T
            color=red if n==t.get('deep_edge') else ink
            a.plot(x,y,lw=2.8,color='white');a.plot(x,y,lw=1.45,color=color)
            b.plot(x,z,lw=1.8,color=color)
        for k,(x,y,z) in t['nodes'].items():
            a.scatter(x,y,s=15,fc='white',ec=ink,zorder=3,lw=.9)
            b.scatter(x,z,s=15,fc='white',ec=ink,zorder=3,lw=.85)
            b.annotate(k,(x,z),xytext=(0,6 if k!='I1' else -12),textcoords='offset points',ha='center',size=7)
        x,y,z=t['upper_crossing']
        for ax,Y in [(a,y),(b,z)]:
            ax.scatter(x,Y,s=46,marker='*',c='#ffb63e',ec=ink,lw=.6,zorder=4)
            ax.set(xlim=(0,2000),xticks=[0,1000,2000])
        b.set(ylim=(0,420),xlabel='X (m)',yticks=[0,100,200,300,400]);axis(b)
        a.set(yticks=[0,500,1000])
    axs[0,0].set_ylabel('Y (m)');axs[1,0].set_ylabel('Elevation (m)')
    f.colorbar(img,ax=axs[0,:],location='bottom',shrink=.67,aspect=38,pad=.025,label='Analytical interbed thickness (m)')
    put(f,2)
def fig3(full=False):
    methods=('G1','G2','G2-I') if full else ('G1','G2')
    f,axs=plt.subplots(len(methods),2,figsize=(7.2,6.6 if full else 4.6),layout='constrained')
    v=np.load(D/'s4_v2_maps.npz'); pts=np.array([[float(r['x']),float(r['y'])] for r in read('s4_site_audit') if r['case']=='V2'])
    mask=v['G0_p']>0
    for i,m in enumerate(methods):
        for j,s in enumerate(['h','p']):
            a=axs[i,j]
            im=a.imshow(v[m+'_'+s].T*(100 if j else 1),origin='lower',extent=[0,2,0,1],cmap=['viridis','Blues'][j],interpolation='nearest',vmin=0,vmax=([60,25][j]),aspect='equal')
            if not i:a.set_title(['a   Mean thickness (m)','b   Zero-thickness frequency (%)'][j])
            for flag in (False,True):
                u,w=np.where(mask&((np.arange(40)>=20)==flag))
                a.add_patch(Rectangle((u.min()/40,w.min()/40),(np.ptp(u)+1)/40,(np.ptp(w)+1)/40,fc='none',ec='#ef501d',lw=1.2))
            a.scatter(*pts.T/1000,s=8,c=ink,edgecolor='white',lw=.5)
            if not j:a.set_ylabel(m+'\nY (km)',weight='bold')
            if i==len(methods)-1:
                a.set_xlabel('X (km)')
                f.colorbar(im,ax=axs[:,j],location='bottom',aspect=29,shrink=.92,pad=.03,extend='max')
    put(f,'S3' if full else 3)
def fig6():
    f,axs=plt.subplots(2,2,figsize=(7.3,4.95),layout='constrained')
    z={r['scheme']:r for r in read('s3_means') if r['scope']=='all'}
    for j,g in enumerate('BC'):
        axs[0,j].set_title(['a   B1–B4, 32 searches in total','b   C1–C4, 4 searches per member'][j])
        for i,key in enumerate(['coverage_20','hit60_pct']):
            a=axs[i,j]
            for p,col,style in [('G1',blue,'s--'),('G2',teal,'o-')]:
                vals=[float(z[g+str(k)][p+'_'+key]) for k in range(1,5)]
                a.plot(range(4),vals,style,c=col,label=p,ms=5,mfc='white' if p=='G1' else col)
            axis(a);a.set_xticks(range(4),['1','2','4','8'])
            if i:a.set(xlabel='Conditional realizations',ylim=(10,30))
            if not j:a.set_ylabel(['Coverage (%)','Crossing hit (%)'][i])
    axs[1,0].legend(ncol=2,loc='center')
    put(f,6)
def fig9():
    f,axs=plt.subplots(1,4,figsize=(8.9,4.55),sharey=True)
    f.subplots_adjust(left=.12,bottom=.165,right=.986,wspace=.2,top=.82)
    ids=pairs2+['V2O2_fresh','V2O2_combined','V4O2_fresh','V2O2_tree','V3O2_tree']
    names=[c+' '+o for c,o in pairs]+['V2 +18','V2 all 30','V4 O2','V2 MST','V3 MST']
    keys=[('Original',blue,'o'),('Follow-up',teal,'D'),('Pooled',ink,'s'),('V4 stress test','#8062A0','^'),('MST control',red,'P')]
    handles=[Line2D([],[],marker=shape,color=color,label=label,ls='none',ms=6) for label,color,shape in keys]
    f.legend(handles=handles,loc='upper center',ncol=5,fontsize=9,columnspacing=1.6,handletextpad=.25)
    stats=data('contrasts').query("scope=='all'").set_index(['study','metric'])
    for i,(ax,k) in enumerate(zip(axs,metrics)):
        ax.set_title(['a   Coverage','b   Hit','c   Precision','d   Graph match'][i],size=9.7)
        ax.axvline(0,c=ink,lw=1)
        for y,tag in enumerate(ids):
            r=stats.loc[tag,k]
            _,col,mark=keys[0 if y<6 else min(y-5,4)]
            ax.errorbar(r.delta,10-y,xerr=[[r.delta-r.lo],[r.hi-r.delta]],fmt=mark,ms=4.1,c=col,capsize=2,lw=1.15)
        for a in [4.5,2.5,1.5]:ax.axhline(a,c=grey,lw=.75,ls=':')
        ax.set(yticks=list(range(11)),yticklabels=names[::-1],xlabel='G2 − G1 (pp)',ylim=(-.6,10.6))
        ax.tick_params(labelsize=8.5)
        axis(ax)
    put(f,9)
def supplementary():
    q=data('paired').query("batch=='initial'")
    f,axs=plt.subplots(2,3,figsize=(8,4.55),layout='constrained')
    for j,(c,o) in enumerate(pairs):
        ax=axs.flat[j]
        d=q[(q.case==c)&(q.layout==o)].pivot(index='rep',columns='metric',values='delta')
        ax.axvline(0,c=grey,lw=.7);ax.axhline(0,c=grey,lw=.7)
        ax.set_title(c+'   /   '+o)
        for rep,r in d.iterrows():
            col=red if r.coverage_20>0 and r.hit60_pct<0 else blue
            ax.scatter(r.coverage_20,r.hit60_pct,c=col,s=19,alpha=.85,edgecolors='white',lw=.4,zorder=3)
        if j//3:ax.set_xlabel('Coverage change (pp)')
        if j%3==0:ax.set_ylabel('Hit change (pp)')
        ax.margins(.15)
    put(f,'S1')
    f,axs=plt.subplots(1,2,figsize=(7.6,3.95),layout='constrained',sharey=True)
    omit=data('leave_one_out')
    labels=pairs2+['V2O2_fresh','V2O2_combined']
    for i,k in enumerate(metrics[:2]):
        ax=axs[i];ax.axvline(0,c=ink,lw=.8)
        for j,t in enumerate(labels):
            v=omit[(omit.study==t)&(omit.metric==k)].delta.values
            ax.scatter(v,7-j+np.linspace(-.19,.19,len(v)),s=12,color=blue,alpha=.65)
            ax.scatter(np.mean(v),7-j,marker='D',s=32,color=red,edgecolors='white',lw=.6,zorder=4)
        ax.set(yticks=range(8),yticklabels=([c+' '+o for c,o in pairs]+['V2 +18','V2 all 30'])[::-1],xlabel='G2 − G1 (pp)')
        ax.set_title(['a   Fixed-volume coverage','b   Target hits'][i])
        axis(ax)
    put(f,'S2')
    fig3(True)

    f,axs=plt.subplots(2,3,figsize=(8.1,4.65),layout='constrained')
    d=data('initial_networks')
    for j,(c,o) in enumerate(pairs):
        ax=axs.flat[j]
        ecdf(ax,d[(d.case==c)&(d.layout==o)])
        ax.set_title(c+'   /   '+o)
        if j%3==0:ax.set_ylabel('Target hits (%)')
        if j>2:ax.set_xlabel('Tolerance (m)')
        if not j:ax.legend(loc='lower right')
    put(f,'S5')
    f,axs=plt.subplots(1,2,figsize=(7.9,2.95),layout='constrained')
    t=json.loads((H/'data/truth/V4.json').read_bytes())
    for j,ax in enumerate(axs):
        for e in t['edges']:
            x,y,z=np.array(e['xyz_m']).T
            ax.plot(x,[y,z][j],c=blue,lw=2,marker='o',ms=3)
        for x,y,w,l in t['geology']['windows']:
            if not j:ax.add_patch(Rectangle((x-w/2,y-l/2),w,l,ec=teal,fc=teal+'30'))
        x,y,z=t['upper_crossing']
        ax.scatter(x,[y,z][j],marker='*',s=82,color=red,zorder=5)
        ax.set(xlabel='X (m)',ylabel=['Y (m)','Elevation (m)'][j],xlim=(0,2000),ylim=(0,[1000,400][j]))
        ax.set_title(['a   V4   Separate passages','b   Terminal junction'][j])
        axis(ax)
    put(f,'S6')
def members():
    from route import models,fitted
    f,axs=plt.subplots(2,4,figsize=(8.55,3.55),layout='constrained')
    d=models('V2',1,12)
    for i,a in enumerate(axs.flat):
        _,h,_=fitted(d,12,i+1)
        img=a.imshow(h.T,origin='lower',extent=[0,2,0,1],cmap='viridis',vmin=0,vmax=65,interpolation='nearest')
        for x,y in [(937.5,337.5),(1062.5,687.5)]:
            a.add_patch(Rectangle(((x-62.5)/1000,(y-50)/1000),.125,.10,ec='white',fc='none',lw=.8))
        a.set_title('Member '+str(i+1),fontsize=9)
        if i%4==0:a.set_ylabel('Y (km)')
        if i>=4:a.set_xlabel('X (km)')
    f.colorbar(img,ax=axs,location='bottom',shrink=.75,label='Interbed thickness (m)',aspect=40,extend='max')
    put(f,'S7')
if __name__=='__main__':
    sys.path.insert(0,str(H/'src'))
    for task in [fig1,fig2,fig3,fig4,fig5,fig6,fig9,supplementary,members]:task()
