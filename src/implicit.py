"""Blind upper-contact fitting. Only the 12 measured rows, axes and settings enter the solver."""
from pathlib import Path
import json,tempfile,time,sys,io,csv
from contextlib import redirect_stdout
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import gempy as gp
from gempy.core.data.options import InterpolationOptionsType
D=Path(__file__).resolve().parent
P=json.loads((D.parent/'experiments/model.json').read_text())
def fit(job):
    folder,case,rep,obs,member=job
    tag=f'{case}_{rep}_{obs}_{member}'
    with np.load(folder/f'{case}_{rep}.npz') as data:
        x,y,points=data['x'],data['y'],data['obs'][:obs].copy()
        if member:
            rng=np.random.default_rng([int(data['seed']),member,1])
            points[:,2]+=rng.normal(0,P['errors_m'][0],12)[:obs]
    a,b,c=np.linalg.lstsq(np.c_[points[:,:2],np.ones(obs)],points[:,2],rcond=None)[0]
    azimuth=np.degrees(np.arctan2(-a,-b))%360
    dip=np.degrees(np.arctan(np.hypot(a,b)))
    with tempfile.TemporaryDirectory() as tmp,redirect_stdout(io.StringIO()):
        p=Path(tmp)/'points.csv'
        o=Path(tmp)/'orientation.csv'
        with p.open('w',newline='') as f:
            out=csv.writer(f)
            out.writerow(['X','Y','Z','formation'])
            out.writerows([u,v,z,'contact'] for u,v,z,h in points)
        o.write_text('X,Y,Z,azimuth,dip,polarity,formation\n'+','.join(map(str,[*points[:,:3].mean(axis=0),azimuth,dip,1,'contact']))+'\n')
        m=gp.create_geomodel(project_name='contact_'+tag,extent=[x[0]-12.5,x[-1]+12.5,y[0]-12.5,y[-1]+12.5,-200.,800.],
            resolution=[len(x),len(y),20],refinement=1,intpolation_options_tye=InterpolationOptionsType.DENSE_GRID,
            importer_helper=gp.data.ImporterHelper(path_to_surface_points=str(p),path_to_orientations=str(o)))
        m.interpolation_options.mesh_extraction=False
        r=gp.compute_model(m).raw_arrays
    coords=m.grid.regular_grid.values.reshape(len(x),len(y),20,3)
    np.testing.assert_allclose(coords[:,0,0,0],x)
    np.testing.assert_allclose(coords[0,:,0,1],y)
    z=coords[0,0,:,2]
    s=r.scalar_field_matrix[0].reshape(len(x),len(y),20)-float(r.scalar_field_at_surface_points[0][0])
    cross=(s[:,:,:-1]<=0)&(s[:,:,1:]>0)
    if not ((cross.sum(2)==1).all() and (s[:,:,0]<0).all() and (s[:,:,-1]>0).all()):
        raise ValueError('non-unique contact '+tag)
    i,j,k=np.nonzero(cross)
    top=(z[k]-s[i,j,k]*(z[k+1]-z[k])/(s[i,j,k+1]-s[i,j,k])).reshape(len(x),len(y))
    np.save(folder/(tag+'.npy'),top)
    return [case,rep,obs,member,azimuth,dip,top.min(),top.max(),gp.__version__]
