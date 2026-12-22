"""Check available Fluent snapshots without fitting or qualifying any model."""
from pathlib import Path
import hashlib,json,sys
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'work/cfd_python'))
import h5py,numpy as np
folder=root/'surrogate'
spec=json.loads((folder/'surrogate_job_spec.json').read_text())

def sources():
    base=root/spec['cfd_root']
    for flow in (4,6,8):
        d=base if flow==4 else base/f'flow_sweep/{flow}gpm'
        states=json.loads((d/'convergence_review/extension_status.json').read_text())['cases']
        for angle,state in states.items():
            if angle not in ('45','135') or state['status']!='force/residual criteria met':continue
            batch=state['batches'][-1]['batch']
            path=d/f'{angle}deg_{flow}gpm/convergence_batches/batch_{batch:02d}'
            yield int(angle),flow,path/'checkpoint.cas.h5',path/'checkpoint.dat.h5'
    legacy=spec['ninety_degree_sources']
    for name,flow in zip(legacy['case_names'],legacy['approximate_effective_US_gpm']):
        case=root/legacy['folder']/name
        data,=case.parent.glob(name[:-7]+'-*.dat.h5')
        yield 90,flow,case,data

def audit(angle,flow,case,data):
    with h5py.File(case) as c,h5py.File(data) as d:
        m=c['meshes/1']
        digest=hashlib.sha256()
        for part in ['nodes/coords','faces/nodes/1','faces/c0','faces/c1','faces/zoneTopology']:
            for name,ds in sorted(m[part].items()):
                if not isinstance(ds,h5py.Dataset):continue
                a=ds[:]
                digest.update(str((part,name,a.shape,a.dtype)).encode())
                digest.update(a.tobytes() if not a.dtype.hasobject else repr(a.tolist()).encode())
        z=m['faces/zoneTopology']
        i,=np.flatnonzero(z['id'][:]==3)
        start,end=int(z['minId'][i])-1,int(z['maxId'][i])
        names=z['name'][0].decode().split(';')
        assert names[i]=='deflector',names
        pressure=d[spec['field_locations_to_verify']['pressure']][start:end]
        vof=d[spec['field_locations_to_verify']['water_vof']][:]
        assert pressure.size==end-start and np.isfinite(pressure).all() and np.isfinite(vof).all()
        return dict(angle=angle,nominal_or_legacy_estimate_gpm=flow,case=str(case.relative_to(root)),
                    data=str(data.relative_to(root)),mesh_digest=digest.hexdigest(),zone=names[i],
                    faces=pressure.size,cells=vof.size,pressure_range_Pa=[float(pressure.min()),float(pressure.max())],
                    phase3_fraction_range=[float(vof.min()),float(vof.max())])

if __name__=='__main__':
    records=[audit(*args) for args in sources()]
    result={'scope':'Structural checks only. Verify phase identities, convergence and field timing separately.', 'sources':records}
    for angle in (45,90,135):
        rows=[r for r in records if r['angle']==angle]
        print(angle,len(rows),len({r['mesh_digest'] for r in rows}),[r['phase3_fraction_range'] for r in rows])
    (folder/'field_inventory.json').write_text(json.dumps(result,indent=2))
