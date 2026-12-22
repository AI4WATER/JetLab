"""Piecewise interpolation of dimensionless loads and bounded VOF."""
from pathlib import Path
import json,numpy as np
from mesh_fields import tetrahedra,vertex_fraction,water_surface
base=Path(__file__).resolve().parent
cases=json.loads((base/'cases.json').read_text())
def load(angle):
    key=str(angle)
    rows=[x for x in cases if x['target']==key]
    if not rows: raise ValueError('Unknown target')
    with np.load(base/f"fields{key}.npz") as d:
        return rows,dict(d)
def predict(rows,D,q,omit=None):
    indices=[i for i,r in enumerate(rows) if r['fit'] and i!=omit]
    flow=[r['gpm'] for r in rows]
    if not indices or not flow[indices[0]]<=q<=flow[indices[-1]]:raise ValueError('Outside model range')
    i=max(k for k in indices if flow[k]<=q)
    j=min(k for k in indices if flow[k]>=q)
    u=0 if i==j else (q-flow[i])/(flow[j]-flow[i])
    l,r=(1-u)*(q/flow[i])**2,u*(q/flow[j])**2
    return (l*rows[i]['force_N']+r*rows[j]['force_N'],
        l*D[f'p{i}']+r*D[f'p{j}'],
        np.clip((1-u)*D[f'v{i}']+u*D[f'v{j}'],0,1))
def surface(D,v):
    return water_surface(D['xyz'],tetrahedra(D['wedges']),vertex_fraction(D['wedges'],v))
def area(x,t):
    a,b,c=x[t].transpose(1,0,2)
    return np.linalg.norm(np.cross(b-a,c-a),axis=1)/2
def validate():
    results=[]
    for angle in (45,90,135):
        rows,D=load(angle)
        weights=area(D['wall'],D['tri'])
        for i,row in enumerate(rows):
            if not row['fit']:continue
            q=row['gpm']
            F,P,V=predict(rows,D,q)
            assert abs(F-row['force_N'])<1e-9 and np.allclose(P,D[f'p{i}']) and np.allclose(V,D[f'v{i}'])
            if not i or i+1==sum(x['fit'] for x in rows):continue
            f,p,v=predict(rows,D,q,i)
            inter=np.sum((v>=.5)&(V>=.5));union=np.sum((v>=.5)|(V>=.5))
            results.append(dict(target=angle,gpm=q,low=rows[i-1]['gpm'],high=rows[i+1]['gpm'],
                reference_N=F,predicted_N=f,force_abs_pct=100*abs(f/F-1),
                pressure_RMSE_Pa=np.sqrt(np.average((p-P)**2,weights=weights)),
                pressure_rel_L2_pct=100*np.sqrt(np.sum(weights*(p-P)**2)/np.sum(weights*P**2)),
                VOF_MAE=float(np.abs(v-V).mean()),wet_cell_IoU=inter/union,
                surface_area_error_pct=100*abs(area(*surface(D,v)).sum()/area(*surface(D,V)).sum()-1)))
    (base/'validation.json').write_text(json.dumps(results,indent=2))
    print(results)
if __name__=='__main__':validate()
