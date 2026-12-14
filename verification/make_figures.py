from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
OUT=Path(__file__).resolve().parents[1]/'papers'/'figures';OUT.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.labelcolor':'#142f43','text.color':'#142f43','axes.titleweight':'bold','pdf.fonttype':42})
colors=['#007c83','#4b6b89','#b95a3c']
q=128;n=q*q+q+1;r=[q,q+1,n+q+1]
fig,ax=plt.subplots(figsize=(7.4,3.0),layout='constrained')
bars=ax.barh(['Coherent completion','Measured erasure flag','Independent erasure'],r,color=colors,height=.55)
ax.set_xscale('log',base=2);ax.set_xlabel('Minimum pure-environment dimension (logarithmic scale)');ax.invert_yaxis();ax.set_xlim(64,300000)
for bar,v in zip(bars,r):ax.text(v*1.13,bar.get_y()+bar.get_height()/2,f'{v:,} dimensions  ·  {int(np.ceil(np.log2(v)))} qubits',va='center',fontsize=9)
ax.set_xticks([128,512,2048,8192,32768]);ax.set_xticklabels(['128','512','2,048','8,192','32,768']);ax.grid(axis='x',alpha=.18)
fig.savefig(OUT/'loss_architectures.pdf',bbox_inches='tight',pad_inches=.18);plt.close(fig)
# Thermal lower/upper integer choices for the fixed R=2 exchange.
eps=np.geomspace(.01,.24,160);R=2
Llo=np.floor(1/eps).astype(int)-1;Lhi=np.ceil(1/eps).astype(int)
lower=np.log2(eps)+Llo;upper=Lhi+np.log2(1-2.0**(-Lhi))
fig,ax=plt.subplots(figsize=(7.2,3.15),layout='constrained');ax.fill_between(eps,lower,upper,color='#007c83',alpha=.18,label='Certified interval for log₂ bath dimension');ax.plot(eps,lower,color=colors[0],lw=1.3,label='Universal lower bound');ax.plot(eps,upper,color=colors[1],lw=1.3,label='Explicit finite ladder');ax.axhline(2,color=colors[2],ls='--',label='Unconstrained pure-environment log₂ rank = 2');ax.set_xscale('log');ax.set_xlim(.01,.24);ax.set_xlabel('Full-channel half-diamond tolerance ε');ax.set_ylabel('Base-two logarithm of dimension');ax.legend(fontsize=8);ax.grid(alpha=.18);fig.savefig(OUT/'thermal_budget.pdf');plt.close(fig)
# Exact finite-field rank ratios, not fitted asymptotics.
qs=2**np.arange(2,9)
fig,(ax,bx)=plt.subplots(1,2,figsize=(8.0,3.1),layout='constrained');ax.plot(qs,5*np.log2(qs)-1,'o-',color=colors[0],label='Norm cap: q⁵/2');ax.plot(qs,4*np.log2(qs),'s-',color=colors[1],label='Affine plane: q⁴');ax.set_xscale('log',base=2);ax.set_xlabel('Field order q');ax.set_ylabel('Exact minimum log₂ rank');ax.legend(fontsize=8);ax.grid(alpha=.18)
d=np.linspace(0,1,401);coeff=np.where(d<=.5,2*d,1.5-d);bx.plot(d,coeff,color=colors[0],lw=2);bx.axvline(.5,color='#aaaaaa',ls=':');bx.plot([.5,1],[1,.5],'o',color=colors[0]);bx.annotate('Peak coefficient 1\nReversible star: log₂ n',xy=(.5,1),xytext=(.08,1.18),fontsize=8,arrowprops={'arrowstyle':'-','color':'#4b6b89'});bx.annotate('Uniform limit\n½ log₂ n',xy=(1,.5),xytext=(.56,.25),fontsize=8,arrowprops={'arrowstyle':'-','color':'#4b6b89'});bx.set_xlabel('Total probability outside the hub δ');bx.set_ylabel('Leading coefficient of log₂(n−1)');bx.set_ylim(0,1.37);bx.set_xlim(-.03,1.04);bx.grid(alpha=.18);fig.savefig(OUT/'geometry_and_prior.pdf',bbox_inches='tight',pad_inches=.12);plt.close(fig)
# Flat normalized matrix bath exact calibration example n=16.
ss=np.arange(1,19)
fig,ax=plt.subplots(figsize=(6.9,2.8),layout='constrained');ax.plot(ss,np.maximum(1-ss**2/16,0),'o-',color=colors[0],label='16-level dephasing');ax.plot(ss,np.maximum(1-ss**2/256,0),'s-',color=colors[1],label='16-level depolarization');ax.set_xlabel('Flat bath dimension s');ax.set_ylabel('Exact minimum half-diamond error');ax.set_ylim(-.03,1.03);ax.set_xticks([1,4,8,12,16]);ax.legend(fontsize=9);ax.grid(alpha=.18);fig.savefig(OUT/'flat_bath_floors.pdf');plt.close(fig)
# Measured edges and a retention guarantee; no empirical performance curve.
fig,axes=plt.subplots(1,3,figsize=(9.0,2.8),layout='constrained')
pos={'a':(-1,1),'b':(0,1.62),'c':(1,1),'d':(-1,-.15),'e':(1,-.15),'f':(0,-1)}
edges=[('a','d'),('b','d'),('b','e'),('c','e'),('a','f'),('c','f'),('a','c'),('b','f')]
for ax,count in zip(axes[:2],[7,8]):
 for i,(u,v) in enumerate(edges[:count]):
  xy=np.array([pos[u],pos[v]]);ax.plot(xy[:,0],xy[:,1],color=colors[2] if i==7 else colors[1],lw=2 if i==7 else 1.3)
 for name,(x,y) in pos.items():
  ax.scatter([x],[y],s=260,facecolor='white',edgecolor=colors[0],zorder=3);ax.text(x,y,name,ha='center',va='center',zorder=4)
 ax.set_title('Seven overlaps' if count==7 else 'Eight overlaps',fontsize=10)
 ax.text(0,-1.45,'Classical representation exists' if count==7 else 'Pauli tuple separates',ha='center',fontsize=8)
 ax.set_xlim(-1.35,1.35);ax.set_ylim(-1.65,1.95);ax.axis('off')
delta=3/(4*(1+np.sqrt(2))**2)-1/16;K=9+23*np.sqrt(2);h=22-delta
x=np.linspace(0,.01,200);p=(1+h/K)/(1+h/K+x)
x0=(22-h)/K;p0=(h+K)/(22+K)
ax=axes[2];ax.plot(x,p,color=colors[0],label='Missing-mean disk guarantee');ax.plot([x0],[p0],'o',color=colors[2]);ax.set_xlabel('Retained excess (S−h)/K',fontsize=8);ax.set_ylabel('Sufficient common retention p',fontsize=8);ax.set_ylim(.9928,1.0004);ax.set_title('Retention changes inference',fontsize=10);ax.grid(alpha=.18);ax.annotate(f'Displayed tuple\np > {np.ceil(p0*1e6)/1e6:.6f}',xy=(x0,p0),xytext=(.0033,.9992),fontsize=7.5,arrowprops={'arrowstyle':'-','color':colors[1]});ax.text(.0005,.9933,'Sufficient disk bound;\nnot an optimal loss threshold.',fontsize=7.5);ax.ticklabel_format(axis='x',style='plain')
fig.savefig(OUT/'overlaps_and_retention.pdf',bbox_inches='tight',pad_inches=.12);plt.close(fig)
# Exact catalytic boundaries, plus the qualitative form of the depth theorem.
fig,(ax,bx)=plt.subplots(1,2,figsize=(8.1,2.75),layout='constrained')
ax.set_xlim(0,1);ax.set_ylim(0,1);ax.axvspan(0,1/9,color='#b95a3c',alpha=.2);ax.axvspan(1/9,.5,color='#4b6b89',alpha=.18);ax.axvspan(.5,1,color='#007c83',alpha=.18)
for z in [1/9,.5]:ax.axvline(z,color='#142f43',lw=1)
ax.set_xticks([0,1/9,.5,1]);ax.set_xticklabels(['0','1/9','1/2','1']);ax.set_yticks([]);ax.set_xlabel('Werner–Holevo depolarizing noise η');ax.set_title('Exact return has a later boundary',fontsize=10)
ax.text(.055,.5,'Positive\ngain',ha='center',fontsize=8,rotation=90);ax.text(.3,.5,'Zero gain\nReturn excluded',ha='center',fontsize=9);ax.text(.75,.5,'Universal return\nattainable',ha='center',fontsize=9)
d2=np.linspace(.2,3,150);bx.fill_between(d2,-1.6*d2-.25,-.75*d2+.15,alpha=.16,color=colors[0]);bx.plot(d2,-1.6*d2-.25,'--',color=colors[1],label='Lower exponential envelope');bx.plot(d2,-.75*d2+.15,'-',color=colors[0],label='Upper exponential envelope');bx.set_xlabel('Squared matching depth d²');bx.set_ylabel('Logarithm of excess rate');bx.set_xticks([]);bx.set_yticks([]);bx.set_title('Proved order: log(excess) = −Θ(d²)',fontsize=10);bx.legend(fontsize=7,loc='upper right');bx.text(.34,-4.8,'Schematic envelopes; constants are not calibrated.',fontsize=7)
fig.savefig(OUT/'return_and_depth.pdf',bbox_inches='tight',pad_inches=.12);plt.close(fig)
# Six-layer finite Pauli schedule, elementary continuous U(4) gate convention.
fig,ax=plt.subplots(figsize=(8.0,2.7),layout='constrained')
wires={'S':3,'B₀':2,'T₁':1,'T₂':0}
for lab,y in wires.items():ax.plot([.6,6.4],[y,y],color='#9eabb3',lw=1);ax.text(.35,y,lab,ha='right',va='center')
def gate(x,y1,y2,label,color=colors[0]):
 ax.plot([x,x],[y1,y2],color=color,lw=2)
 ax.scatter([x,x],[y1,y2],s=150,facecolor='white',edgecolor=color,zorder=4)
 ax.text(x+.13,(y1+y2)/2,label,fontsize=8,va='center',color='#142f43',bbox={'facecolor':'white','edgecolor':'none','pad':.6})
for args in [(1,3,2,'cX'),(2,2,1,'SWAP'),(3,3,2,'cZ'),(3,1,0,'SWAP'),(4,3,2,'XX pulse'),(5,2,1,'refresh U'),(6,3,2,'cZ')]:gate(*args)
ax.axvline(3.5,color=colors[2],ls='--',lw=1);ax.text(2,3.65,'Call 1',ha='center',fontweight='bold');ax.text(5,3.65,'Call 2',ha='center',fontweight='bold');ax.set_xticks(range(1,7));ax.set_xlabel('Matching layer');ax.set_yticks([]);ax.set_xlim(.1,6.8);ax.set_ylim(-.35,3.9)
for spine in ax.spines.values():spine.set_visible(False)
fig.savefig(OUT/'pauli_schedule.pdf',bbox_inches='tight',pad_inches=.12);plt.close(fig)
print('Created seven vector figures.')
