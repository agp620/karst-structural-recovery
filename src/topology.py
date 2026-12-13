"""Topology and local diagnostics. Graph nodes are coordinate triples, not line crossings."""
from common import np, D, TOL, CFG, surface, require
import networkx as nx
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import cdist
from geometry import area_center,nearest,p90,samples,path_edges

def events(lines,ref):
    t=ref['truth']
    g=t['geology']
    found=[]
    windows=[]
    for line in lines:
        h=line[:,2]-surface(g,*line[:,:2].T)
        def at(j,level):
            return line[j]+(line[j+1]-line[j])*((level-h[j])/(h[j+1]-h[j]))
        for j in np.flatnonzero((h[:-1]>=0)&(h[1:]<0)):
            point=np.round(at(j,0),5)
            if np.linalg.norm(ref['ends']-point,axis=1).min()>=CFG['exclude_endpoint_m']:
                found.append(point)
        if t['case']=='V2':
            lower=-g['thickness']
            outside=np.flatnonzero((h>=0)|(h<lower))
            hits=set()
            for j,k in zip(outside,outside[1:]):
                if h[j]<0 or h[k]>=lower:
                    continue
                chain=np.vstack([at(j,0),line[j+1:k],at(k-1,lower)])[:,:2]
                for ix,(x,y,w,b) in enumerate(g['windows']):
                    lo,hi=np.array([x,y])+np.array([[-w,-b],[w,b]])/2
                    if ((chain>=lo)&(chain<hi)).all():
                        hits.add(ix)
            windows.append(hits)
    distances=np.linalg.norm(np.unique(found,axis=0)-t['upper_crossing'],axis=1) if found else []
    r=dict(crossing_n=len(distances),crossing_m=min(distances) if len(distances) else None)
    for tol in TOL:
        r['hit'+str(tol)]=int(len(distances)>0 and min(distances)<=tol)
    if t['case']=='V2':
        p,q=lines
        k=1
        while k<min(len(p),len(q)) and np.array_equal(p[-1-k],q[-1-k]):
            k+=1
        meet=p[-k]
        delta=np.linalg.norm(meet-t['nodes']['M']) if k>1 else None
        both=all(t['north_window'] in w for w in windows)
        above=k>1 and meet[2]>=surface(g,*meet[:2])
        r.update(north=int(any(t['north_window'] in w for w in windows)),
                 south=int(any(t['south_window'] in w for w in windows)),
                 anywin=int(any(windows)),both=int(both),common_edge=int(k>1),joint_m=delta,
                 strict=int(both and above and delta<=D))
    return r

def simplify(graph,ends):
    """Follow each chain exactly once. Preserve parallel chains and terminal labels."""
    fixed={n for n,d in graph.degree if d!=2} | set(ends)
    g=nx.MultiGraph()
    for u in sorted(fixed):
        g.add_node(u,role=ends.get(u,'internal'))
    seen=set()
    for u in sorted(fixed):
        for v in sorted(graph[u]):
            if frozenset((u,v)) in seen:
                continue
            last,node=u,v
            seen.add(frozenset((last,node)))
            while node not in fixed:
                nxt=next(n for n in graph[node] if n!=last)
                last,node=node,nxt
                seen.add(frozenset((last,node)))
            g.add_edge(u,node)
    require(len(seen)==graph.number_of_edges(),'unvisited chain')
    return g

def topology_match(graph,ref):
    labels=dict(zip(map(tuple,ref['ends']),ref['truth']['terminals']))
    if any(n not in graph or graph.degree[n]!=(2 if ref['truth']['case']=='V4' and labels[n]=='O' else 1) for n in labels):
        return False
    candidate=simplify(graph,labels)
    target=nx.MultiGraph()
    t=ref['truth']
    for n in t['nodes']:
        target.add_node(n,role=n if n in t['terminals'] else 'internal')
    target.add_edges_from([(e['start'],e['end']) for e in t['edges']])
    return nx.is_isomorphic(candidate,target,node_match=lambda a,b:a['role']==b['role'])

def graph_of(edges):
    g=nx.Graph()
    g.add_edges_from((tuple(a),tuple(b)) for a,b in edges)
    require(nx.is_connected(g),'disconnected network')
    return g

def cycle_location(graph,ref):
    t=ref['truth']
    anchors=np.array([t['low'],t['high']])
    dist=cdist(anchors,np.array(list(graph))).min(1)
    r=dict(low_anchor_m=dist[0],high_anchor_m=dist[1],same_block=0,
           simple_cycles=0,complex_blocks=0,cycle_center_m=None,cycle_low_m=None,
           deep_arc_p90_m=None,cycle_at_target=0,deep_recovered=0)
    metrics=[]
    for block in nx.biconnected_components(graph):
        if len(block)<3:
            continue
        vertices=np.array(sorted(block))
        same=cdist(anchors,vertices).min(1).max()<=D
        r['same_block']=max(r['same_block'],int(same))
        sub=graph.subgraph(block)
        if sub.number_of_edges()!=len(block):
            r['complex_blocks']+=1
            continue
        r['simple_cycles']+=1
        loop=np.array(sorted(tuple(sorted(e)) for e in sub.edges),float)
        center=area_center(loop)
        center_err=np.linalg.norm(center-ref['cycle_center'])
        bottom=vertices[vertices[:,2]==vertices[:,2].min()]
        low_err=cdist(anchors[:1],bottom).min()
        points,w=samples(path_edges(ref['deep']),CFG['max_midpoint_step_m'])
        arc_err=p90(nearest(points,loop),w)
        splits=np.array([n for n in sorted(block) if graph.degree[n]>=3])
        match=False
        if len(splits)>=2:
            cost=cdist(np.array([t['nodes'][k] for k in ('B','C')]),splits)
            a,b=linear_sum_assignment(cost)
            match=bool(cost[a,b].max()<=D)
        located=bool(same and center_err<=D and low_err<=D and match)
        metrics.append((center_err,low_err,arc_err,located))
    if metrics:
        center,low,arc,located=min(metrics)
        r.update(cycle_center_m=center,cycle_low_m=low,deep_arc_p90_m=arc,
                 cycle_at_target=int(located),deep_recovered=int(located and arc<=D and
                 graph.number_of_edges()-len(graph)+1==1))
    return r

def topology(edges,ref):
    g=graph_of(edges)
    t=ref['truth']
    rank=g.number_of_edges()-len(g)+1
    branches=sorted(n for n,d in g.degree if d>=3)
    target=np.array([t['nodes'][n] for n in t['branches']])
    diff=len(branches)-len(target)
    r=dict(branches=len(branches),branch_count_error=abs(diff),loops=rank,loop_count_error=abs(rank-t['cycle_rank']),
           loop_count_match=int(rank==t['cycle_rank']),branch_matched=0,branch_missing=max(-diff,0),
           branch_extra=max(diff,0),branch_mean_m=None,branch_max_m=None,branch_hit60=0)
    if branches and len(target):
        cost=cdist(target,np.array(branches))
        truth_ix,pred_ix=linear_sum_assignment(cost)
        values=cost[truth_ix,pred_ix]
        r.update(branch_matched=len(values),branch_mean_m=values.mean(),branch_max_m=values.max(),
                 branch_hit60=int((values<=D).sum()))
        for a,b in zip(truth_ix,pred_ix):
            r['branch_'+t['branches'][a]+'_m']=cost[a,b]
    r['topology_exact']=int(diff==0 and r['loop_count_match'] and topology_match(g,ref))
    if t['case']=='V3':
        r.update(cycle_location(g,ref))
    r['topology_located']=int(r['topology_exact'] and r['branch_hit60']==len(target) and r.get('deep_recovered',1))
    return r
