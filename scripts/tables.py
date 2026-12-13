"""Generate editable LaTeX tables from evidence, including supplemental sensitivity results."""
import pandas as pd
import sys
from charts import data,pairs2,H,D,read,eff,pairs,cases,json
T=H/'source'
def table(name,heading,fmt,header,rows,note,style=r'\small'):
    def row(vals):return ' & '.join(map(str,vals))+r' \\'
    tex=[r'\begin{table}[!htbp]',r'\centering',r'\caption{'+heading+'}',r'\label{tab:'+name+'}',style,
         r'\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}'+fmt+r'@{}}',r'\toprule',row(header),r'\midrule']
    tex.extend(row(x) for x in rows)
    tex.extend([r'\bottomrule',r'\end{tabular*}',r'\par\smallskip',r'\begin{minipage}{\linewidth}\footnotesize '+note+r'\end{minipage}',r'\end{table}'])
    (T/(name+'.tex')).write_text('\n'.join(tex)+'\n',encoding='utf8')
def value(x):return f'{float(x):.2f}'
def diff(r):return f"{float(r['difference']):+.2f} [{float(r['ci_low']):.2f}, {float(r['ci_high']):.2f}]"
def run():
    first=[]
    for c,pattern,goal in zip(cases,['Local thinning','Two windows','Deep bypass'],['Cross thin zone','Merge before north window','Recover lower arc']):
        t=json.loads((D/('s1_'+c+'.json')).read_bytes())
        first.append([c,pattern,f"{sum(x['length_m'] for x in t['edges']):,.1f}",len(t['branches']),t['cycle_rank'],goal])
    t=json.loads((H/'data/truth/V4.json').read_bytes())
    first.append(['V4','Two windows',f"{sum(x['length_m'] for x in t['edges']):,.1f}",0,0,'Meet only at outlet'])
    table('T1','Prescribed network geometry before endpoint exclusion.','llrrrl',
         ['Case','Interbed','Length (m)','Branches','Cycles','Structural target'],first,
         'V1--V3 are original. V4 is an exploratory stress test. Each network connects two labelled inlets to one outlet. Cycles denote independent undirected cycles. The V3 reference preserves two arcs between the same branch nodes.',r'\footnotesize')
    labels=[c+' '+o for c,o in pairs]+['V2 +18','V2 pool','V4 test','V2 MST','V3 MST']
    ids=pairs2+['V2O2_fresh','V2O2_combined','V4O2_fresh','V2O2_tree','V3O2_tree']
    stats=data('contrasts').set_index(['study','scope','metric'])
    fmt=r'\footnotesize'
    def get(i,k,scope='all'):return stats.loc[(ids[i],scope,k)]
    def ci(r):return f'{r.delta:+.2f} [{r.lo:.2f}, {r.hi:.2f}]'
    def seq(r):return [value(r.g1),value(r.g2),ci(r)]
    out=[]
    for i,l in enumerate(labels):
        a,b=[get(i,k) for k in ['coverage_20','hit60_pct']]
        out.append([l,int(a.n)]+seq(a)+seq(b))
    table('T3','Paired changes in coverage and crossing frequency.','lrrrlrrl',
       ['Study','Groups','G1','G2',r'Coverage $\Delta$ [95\% CI]','G1','G2',r'Hit $\Delta$ [95\% CI]'],out,
       r'G1 and G2 are percentages. Changes are G2 minus G1 in percentage points (pp). Rows 1--6 are original. The last five use O2. V2 +18 is the follow-up and V2 pool combines both stages descriptively. V4 test is exploratory. The minimum-spanning-tree (MST) control reuses the original groups. Each arm has 32 attempts per group. Coverage uses 0.20\% of eligible cells and hits use 60 m.',fmt)
    z=[r for r in read('s3_means') if r['scope']=='all']
    vals=[[r['scheme'],r['members'],r['per_member'],r['budget']]+[value(r[p+'_'+k]) for k in ('coverage_20','hit60_pct') for p in ('G1','G2')] for r in z]
    table('T4','V2 with twelve observation sites. Search allocation across independent member subsets.','lrrrrrrr',
         ['Plan','Members','Per member','Total','Cov. G1','Cov. G2','Hit G1','Hit G2'],vals,
         r'Outcomes are percentages. G1 uses the same total number of fields on a single fit. B1 and C1 use one randomly selected conditional member. B4 and C4 share their searches. Values average assignments within each of five subsets and then average 12 groups.',r'\footnotesize')

    screen=data('screening').set_index('study')
    out=[]
    for i,l in enumerate(labels):
        r=screen.loc[ids[i]]
        out.append([l,r.generated,r.g1,r.g2,r.both,r.joint_groups,ci(get(i,'coverage_20','joint')),ci(get(i,'hit60_pct','joint'))])
    table('S1','Screening outcomes and paired changes among jointly retained fields.','lrrrrrll',
       ['Study','Each','G1','G2','Both','Groups',r'Coverage $\Delta$ [95\% CI]',r'Hit $\Delta$ [95\% CI]'],out,
       'Each is the generated count per arm. Both counts common passing fields and Groups counts nonempty paired groups. All changes are in pp. V2 pool includes V2 +18. Rows after the original six use O2.',fmt)
    def longtable(name,title,head,rows,fmt):
        head=' & '.join(head)+r' \\'
        lines=[r'\begingroup\footnotesize\setlength{\tabcolsep}{3pt}\renewcommand{\arraystretch}{1.16}',
               r'\begin{longtable}{@{}'+fmt+r'@{}}',
               r'\caption{'+title+r'}\label{tab:'+name+r'}\\',
               r'\toprule',head,r'\midrule\endfirsthead',r'\multicolumn{'+str(len(fmt))+r'}{l}{\textbf{Table '+name+r'}\quad Continued}\\',r'\toprule',head,r'\midrule\endhead',r'\bottomrule\endfoot']
        if name=='S3':lines[0]=lines[0].replace('1.16','0.967')
        lines += [' & '.join(map(str,row))+r' \\' for row in rows]
        lines += [r'\end{longtable}\endgroup']
        (T/(name+'.tex')).write_text('\n'.join(lines)+'\n',encoding='utf8')
    out=[]
    p=data('paired')
    for i,l in enumerate(labels):
        if i==7:continue
        g=p[p.study==ids[i]].pivot(index='rep',columns='metric',values=['g1','g2','delta'])
        for rep,r in g.iterrows():
            out.append([l,rep]+[value(r[k,m]) for m in ['coverage_20','hit60_pct'] for k in ['g1','g2']]+
            [value(r['delta',k]) for k in ['coverage_20','hit60_pct','mean_precision60_pct','mean_symmetric_p90_m','topology_exact_pct','topology_located_pct']])
            if l=='V4 test':out[-1][-1]='--'
    longtable('S2','Paired observation groups by experiment. C and H denote coverage and hits. Suffixes denote the geological arm. V4 has no internal junction to locate. Differences are G2 minus G1 in pp, except distance in metres.',
      ['Study','ID','C1','C2','H1','H2',r'$\Delta$C',r'$\Delta$H',r'$\Delta$Prec.',r'$\Delta$P90',r'$\Delta$Graph',r'$\Delta$Loc.'],out,'lrrrrrrrrrrr')
    for n,prefix,vs,note in [('S3','coverage',[10,20,50,100],'Spatial volume limits'),('S4','hit',[30,60,90,120],'Target crossing tolerances')]:
        out=[]
        for i,l in enumerate(labels):
            for v in vs+(['Avg'] if n=='S3' else []):
                key='integral_pct' if v=='Avg' else prefix+('_'+str(v) if n=='S3' else str(v)+'_pct')
                r=get(i,key)
                unit=(f'{v/100:.2f}' if n=='S3' and v!='Avg' else v)
                out.append([l,unit]+seq(r)+[value(r.loo_min),value(r.loo_max),f'{r.p_sign:.4f}' if i<6 else '--'])
        longtable(n,note+r'. Means are percentages. Changes and deletion limits are in pp. Exact two-sided sign-flip results apply to the initial design.',
            ['Study',r'Volume (\%)' if n=='S3' else 'Radius (m)','G1','G2',r'$\Delta$ [95\% CI]','LOO min','LOO max',r'$p$'],out,'lrrrlrrr')
    out=[]
    for _,r in data('nested').iterrows():
        out.append(['Coverage' if 'cov' in r.metric else 'Hit',r.pair,value(r.delta),f'[{r.nested_low:.2f}, {r.nested_high:.2f}]',f'[{r.lo:.2f}, {r.hi:.2f}]',value(r.subset_min),value(r.subset_max)])
    table('S5','Allocation contrasts across five sets of conditional members.','llrllrr',['Outcome','Pair','Change','Nested CI','Group CI','Set min','Set max'],out,
      'All entries are in pp. Nested resampling draws observation groups and sets within each sampled group. Group intervals condition on the five sets. The two rightmost columns span the five set-specific means.',fmt)
    p=data('factorial').set_index(['metric','term'])
    out=[[k.replace('|',r'$\mid$')]+[ci(p.loc[(m,k)]) for m in ('coverage_20','hit60_pct','mean_precision60_pct')] for k in ['U|H1','U|H2','H|U1','H|U2','U','H','UxH','I']]
    table('S6','Component replacements in V2 O2 with paired 95\\% intervals.','llll',['Term','Coverage (pp)','Hits (pp)','Precision (pp)'],out,
       r'U and H denote the order-averaged surface and thickness changes. A conditioning subscript fixes the other component. UxH is the factorial interaction. I compares G2-I with G2.',fmt)
    out=[]
    for i,l in enumerate(labels):
        for label,k in [('Union','union_pct'),('Precision','mean_precision60_pct'),('P90 (m)','mean_symmetric_p90_m'),('Branch','branch_recall60_pct'),('Rank','loop_count_match_pct'),('Graph','topology_exact_pct'),('Located','topology_located_pct')]:
            if l=='V4 test' and label in ('Branch','Located'):continue
            r=get(i,k)
            out.append([l,label]+seq(r)+[value(r.loo_min),value(r.loo_max),f'{r.p_sign:.4f}' if i<6 else '--'])
    longtable('S8','Spatial, geometric and topological contrasts. Means are percentages and differences are pp, except P90 in metres. LOO indicates deletion of one paired group.',
              ['Study','Measure','G1','G2',r'$\Delta$ [95\% CI]','LOO min','LOO max',r'$p$'],out,'llrrlrrr')
    geo=read('s4_geology')
    rows=[[r['method'].replace('G2-I-double','Double prior').replace('G2-I-half','Half prior').replace('G2-extra','Additional G2'),r['n_maps'],int(float(r['center_zero_n'])),int(float(r['north_any_n']))]+[value(r[k]) for k in ('north_recall_pct','south_recall_pct','false_rate_pct','iou_pct')] for r in geo if r['case']=='V2' and not r['method'].startswith('U') and r['method']!='G0']
    table('S9','Reconstruction of zero thickness in V2.','lrrrrrrr',
          ['Model','Maps','Centre','Any N','N recall','S recall','Outside','IoU'],rows,
          r'Centre and Any N count maps with zero thickness at the north centre or anywhere in the north window. The four rightmost columns report percentages. IoU compares the predicted zero set with both true windows together. Half and double priors modify G2-I only.',r'\footnotesize')
    print('Tables generated. T2 contains definitions.')
if __name__=='__main__':run()
