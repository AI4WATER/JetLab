"""Build portable fields from local Fluent case/data pairs. No solver needed."""
from audit_fields import *
from mesh_fields import *
import re,csv
b=root/spec['cfd_root']
def pair(stem):
    return tuple(Path(str(stem)+ext+'.h5') for ext in ['.cas','.dat'])
def cases():
    yield from sources()
    yield 90,4,*pair(b.parent/'90deg_4gpm/continuation_headless/jet90_exact4gpm_t0600')
def get_force(a,q,c,time,instant):
    if a==90 and q!=4:
        path=c.parent/('def-force-rfile.out' if 6<q<7 else 'def-force-rfile_302.out')
        n=20
        status='Legacy • provisional'
    else:
        path=next(c.parent.glob('*rfile*.out'))
        n=20 if a==90 else (200 if q==4 and a!=45 else 100)
        status='Preliminary' if a==90 else 'Early acceptance' if (a,q)==(135,8) else 'Passed screening'
    data=np.loadtxt(path,skiprows=3)
    selected=data[data[:,2]<=time+1.e-8][-n:]
    assert len(selected)==n
    t=selected[-1,2]
    dt=np.median(np.diff(data[:,2]))
    assert abs(t-time)<.0011 and (n==1 or np.allclose(np.diff(selected[:,2]),dt))
    y=selected[:,1]
    if abs(time-t)<1e-7:assert abs(y[-1]-instant)<.0001,(a,q,y[-1],instant)
    return dict(force_N=float(y.mean()),status=status,n=n,window_ms=round(dt*n*1000,4) if n>1 else 0,
                end_s=float(t),span_pct=float(100*np.ptp(y)/y.mean()) if n>1 else None,monitor=str(path.relative_to(root)))
def extract():
    rows=[]
    for a in [45,90,135]:
        fields={}
        for i,(_,q,c,d) in enumerate(sorted(x for x in cases() if x[0]==a)):
            print(a,q,flush=True)
            with h5py.File(c) as h,h5py.File(d) as data:
                m=h['meshes/1'];result=data['results/1']
                assert b'(3 phase-domain water)' in h['settings/Rampant Variables'][0]
                inlet=h['settings/Thread Variables'][0].split(b'velocity-inlet jet 3')[1].split(b'(39 (')[0]
                assert b'(volume-fraction (constant . 1)' in inlet
                speed=float(re.search(rb'\(vmag \(constant \. ([-+.\deE]+)',inlet)[1])
                assert abs(speed*7.592965434524437e-5*60/.003785411784-q)<1e-5
                cname=data['settings/Case File'][0].decode().replace('\\','/').split('/')[-1]
                if cname!=c.name:
                    assert (a,q)==(135,8) and (c.parent.parent/'batch_01'/cname).read_bytes()==c.read_bytes()
                time=float(re.search(rb'\(flow-time ([.\deE+-]+)\)',data['settings/Data Variables'][0])[1])
                wall,tri,p,instant=deflector(m,result)
                ds=data[spec['field_locations_to_verify']['water_vof']]
                assert int(ds.attrs['minId'][0])==1
                v=ds[:].ravel()
                assert np.isfinite(p).all() and 0<=v.min()<=v.max()<=1
                info=audit(a,q,c,d)
                if not i:
                    digest=info['mesh_digest']
                    xyz,w=wedge_geometry(m)
                    fields.update(xyz=xyz,wedges=w,wall=wall,tri=tri)
                assert digest==info['mesh_digest'] and np.array_equal(wall,fields['wall'])
                assert len(v)==len(w)
                fields['v'+str(i)]=v.astype('f4')
                fields['p'+str(i)]=p
                row=dict(target=str(a),gpm=q,**get_force(a,q,c,time,instant),
                         snapshot_s=time,integrated_N=instant,min_Pa=float(p.min()),max_Pa=float(p.max()),
                         fit=True,mesh=digest,case=info['case'],data=info['data'])
                rows.append(row)
        np.savez_compressed(folder/f'fields{a}.npz',**fields)
    (folder/'cases.json').write_text(json.dumps(rows,indent=2))
    with (folder/'cases.csv').open('w',encoding='utf-8-sig',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader();writer.writerows(rows)
if __name__=='__main__':extract()
