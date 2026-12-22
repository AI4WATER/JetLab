from model import *
import sys
sys.path.insert(0,str(base.parent/'work/cfd_plotting'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
plt.rcParams.update({'font.size':10,'axes.spines.right':False,'axes.spines.top':False,'axes.labelcolor':'#19354b','text.color':'#19354b','pdf.fonttype':42})
def write(fig,name):
    for ext in ['pdf','png']:fig.savefig(base/(name+'.'+ext),dpi=260,bbox_inches='tight')
    plt.close(fig)
colors=['#684ea4','#1476a2','#00806c']
names=['Inclined plate','Flat plate','Concave cone']
fig,ax=plt.subplots(figsize=(8.6,4.5),layout='constrained')
panel,axes=plt.subplots(1,3,figsize=(9.4,3.6),layout='constrained')
norm=Normalize(-1000,12000)
for j,a in enumerate([45,90,135]):
    rows,D=load(a)
    pts=[r for r in rows if r['fit']]
    q=np.linspace(pts[0]['gpm'],pts[-1]['gpm'],101)
    line=[predict(rows,D,x)[0] for x in q]
    ax.plot(q,line,color=colors[j],label=f'{a}°  {names[j]}',lw=2)
    for r in pts:
        ax.scatter(r['gpm'],r['force_N'],marker=['s','o','^'][j],facecolor='white' if a==90 or r['status']=='Early acceptance' else colors[j],edgecolor=colors[j],zorder=3,s=36)
    force,p,v=predict(rows,D,5)
    coll=PolyCollection(D['wall'][D['tri'],:2]*1000,array=p,norm=norm,cmap='viridis',edgecolors='face',linewidths=.18)
    axis=axes[j]
    axis.add_collection(coll)
    axis.set(xlim=(-21,21),ylim=(-21,21),aspect='equal',xlabel='x (mm)',title=f'{a}°  {names[j]}\n{force:.3f} N',xticks=[-20,0,20],yticks=[-20,0,20])
    if j==0:axis.set_ylabel('y (mm)')
ax.set(xlabel='Flow rate (US gpm)',ylabel='Axial force (N)',ylim=(0,5.6),title='Jet impact force by deflector geometry')
ax.grid(axis='y',color='#e0e7eb');ax.legend(frameon=False,loc='upper left')
fig.text(.08,-.045,'Lines show interpolation. Open symbols mark provisional flat-plate and early-stop cone inputs.',fontsize=9)
panel.colorbar(ScalarMappable(norm=norm,cmap='viridis'),ax=axes,shrink=.75,label='Gauge pressure (Pa)')
panel.suptitle('Predicted deflector pressure at 5 US gpm  |  Horizontal projection',weight='bold')
write(fig,'Force_curves');write(panel,'Pressure_5gpm')
