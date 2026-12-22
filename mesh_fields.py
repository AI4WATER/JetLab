"""Read Fluent wedge topology and reconstruct water fractions at mesh vertices.

The visualization uses equal weights on incident cells, without smoothing or
volume correction. Shared side faces are split on consistent diagonals.
"""
import numpy as np

def deflector(mesh,results):
    """Return SI coordinates, triangle indices, gauge pressure and axial load."""
    faces=mesh['faces']
    zones=faces['zoneTopology']
    i,=np.flatnonzero(zones['id'][:]==3)
    assert zones['name'][0].decode().split(';')[i]=='deflector'
    lo,hi=int(zones['minId'][i])-1,int(zones['maxId'][i])
    count=faces['nodes/1/nnodes'][:].astype(int)
    assert np.all(count[lo:hi]==3)
    start=int(count[:lo].sum())
    ids=faces['nodes/1/nodes'][start:start+3*(hi-lo)].astype(int)-1
    nodes,indices=np.unique(ids,return_inverse=True)
    xyz=mesh['nodes/coords/10'][:][nodes]
    tri=indices.reshape(-1,3)
    a,b,c=xyz[tri].transpose(1,0,2)
    projected=-np.cross(b-a,c-a)[:,2]/2
    assert np.all(projected>0)
    fields=results['phase-1/faces']
    p=fields['SV_P/1'][lo:hi].ravel()
    shear,=[x for x in fields['SV_WALL_SHEAR'].values()
            if int(x.attrs['minId'][0])==lo+1 and int(x.attrs['maxId'][0])==hi]
    return xyz,tri,p,float(p@projected-shear[:,2].sum())

def wedge_geometry(mesh):
    xyz=mesh['nodes/coords/10'][:]
    faces=mesh['faces']
    counts=faces['nodes/1/nnodes'][:]
    starts=counts.cumsum()-counts
    ids=faces['nodes/1/nodes'][:].astype(np.int32)-1
    tri=np.flatnonzero(counts==3)
    triangles=ids[starts[tri,None]+np.arange(3)]
    cells=[]
    caps=[]
    for name in ['c0','c1']:
        ds=faces[name+'/1']
        offsets=tri-int(ds.attrs['minId'][0])+1
        mask=(offsets>=0)&(offsets<len(ds))
        cells.append(ds[:][offsets[mask]].astype(np.int32)-1)
        caps.append(triangles[mask])
    owner=np.concatenate(cells)
    assert owner.min()==0 and np.all(np.bincount(owner)==2)
    ends=np.concatenate(caps)[owner.argsort()].reshape(-1,2,3)
    # Side edges are the quad edges missing from every triangular cap.
    # A common column rank makes neighboring tetrahedral splits agree.
    size=len(xyz)
    def edge_codes(f):
        a=f.astype(np.int64)
        b=np.roll(a,-1,axis=1)
        return np.unique(np.minimum(a,b)*size+np.maximum(a,b))
    quad=np.flatnonzero(counts==4)
    sides=ids[starts[quad,None]+np.arange(4)]
    links=np.setdiff1d(edge_codes(sides),edge_codes(triangles),assume_unique=True)
    i,j=links//size,links%size
    rank=np.arange(size)
    for _ in range(size):
        prior=rank.copy()
        np.minimum.at(rank,i,prior[j])
        np.minimum.at(rank,j,prior[i])
        if np.array_equal(prior,rank):break
    order=rank[ends].argsort(axis=-1)
    ends=np.take_along_axis(ends,order,axis=2)
    assert np.array_equal(rank[ends[:,0]],rank[ends[:,1]])
    assert np.all(np.diff(rank[ends[:,0]],axis=1)>0)
    flip=xyz[ends[:,0,0],2]>xyz[ends[:,1,0],2]
    ends[flip]=ends[flip,::-1]
    assert np.all(xyz[ends[:,0],2]<xyz[ends[:,1],2])
    return xyz,ends.reshape(-1,6)

def tetrahedra(wedges):
    return wedges[:,[[0,1,2,5],[0,1,4,5],[0,3,4,5]]].reshape(-1,4)

def vertex_fraction(wedges,values):
    assert len(values)==len(wedges)
    degree=np.bincount(wedges.ravel())
    assert degree.min()>0
    return np.bincount(wedges.ravel(),weights=np.repeat(values,6))/degree

def water_surface(xyz,tets,values,level=.5):
    """March linear tetrahedra. Return indexed triangles facing the low-VOF side."""
    wet=values>=level
    count=wet[tets].sum(axis=1)
    pieces=[]
    for k in (1,2,3):
        cells=tets[count==k]
        if not len(cells):
            continue
        # Sort wet vertices first and connect the wet-dry edge intersections.
        nodes=np.take_along_axis(cells,np.argsort(~wet[cells],axis=1),axis=1)
        edges={1:[[0,1],[0,2],[0,3]],2:[[0,2],[0,3],[1,3],[1,2]],
               3:[[0,3],[1,3],[2,3]]}[k]
        crossing=nodes[:,edges]
        for indices in ([[0,1,2],[0,2,3]] if k==2 else [[0,1,2]]):
            pieces.append(crossing[:,indices])
    if not pieces:
        return np.empty((0,3)),np.empty((0,3),dtype=np.int32)
    pairs=np.concatenate(pieces).reshape(-1,2)
    pairs[values[pairs[:,0]]==level,1]=pairs[values[pairs[:,0]]==level,0]
    links,index=np.unique(pairs,axis=0,return_inverse=True)
    i,j=links.T
    f=np.divide(values[i]-level,values[i]-values[j],out=np.zeros(len(i)),where=i!=j)
    pts=xyz[i]+f[:,None]*(xyz[j]-xyz[i])
    tri=index.reshape(-1,3)
    a,b,c=pts[tri].transpose(1,0,2)
    normal=np.cross(b-a,c-a)
    # Use a dry vertex for orientation, including when a wet vertex is exactly at level.
    dry=np.concatenate(pieces)[:,0,1]
    reverse=np.sum(normal*(xyz[dry]-a),axis=1)<0
    tri[reverse]=tri[reverse,::-1]
    return pts,tri[np.linalg.norm(normal,axis=1)>0]
