from model import *
import sys,base64
sys.path.insert(0,str(base.parent/'work/cfd_plotting'))
import plotly
def enc(a,kind='<f4'):
    return base64.b64encode(np.asarray(a,dtype=kind).tobytes()).decode()
def pack(a):
    rows,D=load(a)
    vals=np.stack([vertex_fraction(D['wedges'],D[f'v{i}']) for i in range(len(rows))])
    t=tetrahedra(D['wedges'])
    keep=(vals.min(0)[t].min(1)<.5)&(vals.max(0)[t].max(1)>=.5)
    nodes,idx=np.unique(t[keep],return_inverse=True)
    return dict(rows=[{k:r[k] for k in ('fit','gpm','force_N')} for r in rows],x=enc(D['xyz'][nodes]*1000),t=enc(idx,'<u4'),
        v=[enc(v[nodes]) for v in vals],p=[D[f'p{i}'].tolist() for i in range(len(rows))],
        w=(D['wall']*1000).tolist(),tri=D['tri'].tolist())
js=(Path(plotly.__file__).parent/'package_data/plotly.min.js').read_text(encoding='utf8')
data={str(a):pack(a) for a in [45,90,135]}
html=(base/'viewer.html').read_text(encoding='utf8').replace('/*LIB*/',js).replace('/*DATA*/',json.dumps(data))
(base/'JetLab.html').write_text(html,encoding='utf8')
print('offline bytes',len(html))
