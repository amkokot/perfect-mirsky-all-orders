from pathlib import Path
from fractions import Fraction
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({
    'font.family': 'serif', 'font.serif': ['STIXGeneral'],
    'mathtext.fontset': 'stix', 'font.size': 10,
    'axes.labelsize': 10, 'axes.titlesize': 11,
    'axes.spines.top': False, 'axes.spines.right': False,
    'pdf.fonttype': 42, 'axes.linewidth': .6,
})
blue, orange, grey = '#244C72', '#C76632', '#666E78'
fig, axes = plt.subplots(1,2,figsize=(7.1,2.7),gridspec_kw={'width_ratios':[1,1.35]})
roots = sorted({Fraction(j,m) for m in range(1,7) for j in range(m)})
base = 2*np.pi*np.array([float(x) for x in roots]+[1.])
theta = np.unique(np.r_[np.linspace(0,2*np.pi,3201),base])
def radial(m,theta):
    step=2*np.pi/m
    offset=(theta % step)-step/2
    return np.cos(np.pi/m)/np.cos(offset)
ru=np.max([radial(m,theta) for m in range(3,7)],axis=0)
indices=np.minimum(np.searchsorted(base,theta,side='right')-1,len(base)-2)
left,right=base[indices],base[indices+1]
rh=np.cos((right-left)/2)/np.cos(theta-(right+left)/2)
assert np.all(ru<=rh+1e-12)
ax=axes[0]
ax.fill(rh*np.cos(theta),rh*np.sin(theta),color=orange,alpha=.16,lw=0)
ax.fill(ru*np.cos(theta),ru*np.sin(theta),color='white',lw=0)
ax.fill(ru*np.cos(theta),ru*np.sin(theta),color=blue,alpha=.14,lw=0)
ax.plot(rh*np.cos(theta),rh*np.sin(theta),color=grey,lw=.8,ls=(0,(3,2)))
ax.plot(ru*np.cos(theta),ru*np.sin(theta),color=blue,lw=1.5)
ax.scatter(np.cos(base[:-1]),np.sin(base[:-1]),s=9,color=blue,zorder=3)
ax.set(xlim=(-1.12,1.12),ylim=(-1.12,1.12),aspect='equal',title='Order 6',
       xlabel=r'$\operatorname{Re}\lambda$',ylabel=r'$\operatorname{Im}\lambda$')
ax.set_xticks([-1,0,1]);ax.set_yticks([-1,0,1])
ax.text(.22,.25,r'$U_6$',color=blue,fontsize=12,ha='center')
ax.annotate(r'$\operatorname{conv}U_6\setminus U_6$',
            xy=(-.835,.435),xytext=(-.82,-.26),fontsize=10,color=orange,
            arrowprops={'arrowstyle':'-','color':orange,'lw':.7})
t=np.linspace(0,1,1601)
angle=2*np.pi*(6/7+t/56)
r7,r8,r13=(radial(m,angle) for m in (7,8,13))
r12=np.maximum(r7,r8);rnew=np.maximum(r12,r13)
assert np.max(rnew-r12)>0 and np.all(rnew<=1+1e-12)
ax=axes[1]
ax.plot(t,r7,color=blue,lw=.6,ls=(0,(2,3)),alpha=.55)
ax.plot(t,r8,color=blue,lw=.6,ls=(0,(2,3)),alpha=.55)
ax.plot(t,r12,color=blue,lw=1.8,label=r'$U_{12}$')
ax.plot(t,rnew,color=orange,lw=1.5,label=r'$U_{13}$')
ax.fill_between(t,r12,rnew,color=orange,alpha=.25)
ax.set(xlim=(0,1),ylim=(min(r12)-.002,1.001),
       title='A third side changes the old corner',
       xlabel=r'Position $t$ between the $7$-root and $8$-root',
       ylabel='Radial boundary')
ax.set_xticks([0,.5,1]);ax.set_xticklabels(['0',r'$1/2$','1'])
ax.ticklabel_format(axis='y',style='plain',useOffset=False)
ax.legend(frameon=False,loc='lower right',handlelength=2,borderaxespad=.3)
assert float(np.interp(6/13,t,r13-r12)) > 0
ax.annotate(r'Side of $\Pi_{13}$',xy=(6/13,float(np.interp(6/13,t,r13))),
            xytext=(.12,.9945),fontsize=10,color=orange,
            arrowprops={'arrowstyle':'-','color':orange,'lw':.7})
fig.subplots_adjust(left=.075,right=.995,bottom=.22,top=.88,wspace=.50)
fig.canvas.draw()
# All labels should stay inside the exported figure.
renderer=fig.canvas.get_renderer()
bounds=fig.bbox
for ax in axes:
    for label in [ax.xaxis.label,ax.yaxis.label,ax.title,*ax.get_xticklabels(),*ax.get_yticklabels()]:
        bb=label.get_window_extent(renderer)
        assert bb.x0>=bounds.x0-1 and bb.x1<=bounds.x1+1,(label.get_text(),bb)
        assert bb.y0>=bounds.y0-1 and bb.y1<=bounds.y1+1,(label.get_text(),bb)
fig.savefig(Path(__file__).with_suffix('.pdf'),
            metadata={'Title':'Polygon boundaries in the Perfect–Mirsky proof','Author':None,'CreationDate':None})
print('Radial formulas verified; maximum added radius',float(np.max(rnew-r12)))
