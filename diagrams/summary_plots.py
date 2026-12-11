"""Summary plots for the README: gain against voltage, a single-photoelectron pulse with its
   charge shaded, and the muon peak for water and the 4-MU samples.
   Usage: python3 summary_plots.py [pulse_csv] [output_dir]
   pulse_csv: one -2400 V pulse exported by pulse_viewer.C (time_ns,voltage_mV).
   The numbers are the fit results from extract_gain.C and cb_fit_charge.C."""
import os, sys
import numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size':22,'axes.linewidth':1.4,
  'xtick.major.width':1.4,'ytick.major.width':1.4,'xtick.major.size':7,'ytick.major.size':7,
  'axes.spines.top':False,'axes.spines.right':False})
DATA=sys.argv[1] if len(sys.argv)>1 else 'pulse_2400V_event186424.csv'
OUT=sys.argv[2] if len(sys.argv)>2 else 'images'
os.makedirs(OUT,exist_ok=True)
navy,red,grey='#1f3f73','#c00000','#777777'
# gain
V=np.array([1800,2000,2100,2200,2300,2400]); G=np.array([2.301e6,6.179e6,9.491e6,1.395e7,2.021e7,2.853e7]); dG=np.array([1.29e4,3.36e4,6.22e4,6.72e4,9.19e4,1.49e5])
fig,ax=plt.subplots(figsize=(7.4,5.0))
vv=np.linspace(1760,2440,200); ax.plot(vv,5.98e6*(vv/2000)**8.73,color=red,lw=2.5,label='power-law fit',zorder=2)
ax.errorbar(V,G,dG,fmt='o',ms=10,color=navy,mec='white',mew=1.2,capsize=4,label='Polya mean gain',zorder=3)
ax.set_yscale('log'); ax.set_xlabel('|supply voltage| (V)'); ax.set_ylabel('gain $G$')
ax.set_xlim(1750,2450); ax.legend(frameon=False,loc='upper left')
fig.tight_layout(); fig.savefig(os.path.join(OUT,'gain_vs_voltage.png'),dpi=150,facecolor='white')
# light yield
lab=['water','30 ppm','100 ppm','600 ppm']; mu=np.array([630.368,667.878,641.548,543.242]); dm=np.array([1.225,1.926,0.969,1.229])
fig,ax=plt.subplots(figsize=(7.4,5.4))
x=np.arange(4)
ax.axhline(mu[0],color=grey,ls='--',lw=1.6,zorder=1); ax.text(3.45,mu[0]+6,'water',color=grey,ha='right',va='bottom',fontsize=19)
ax.errorbar(x,mu,dm,fmt='o',ms=13,color=navy,mec='white',mew=1.2,capsize=5,zorder=3)
for xi,m in zip(x[1:],mu[1:]):
    r=100*(m/mu[0]-1); ax.text(xi+0.13,m,f'{r:+.0f}%'.replace('-','\u2212'),va='center',ha='left',fontsize=21,color=red if r<0 else navy,fontweight='bold')
ax.set_xticks(x,lab); ax.set_xlim(-0.4,3.6); ax.set_ylim(500,700)
ax.set_xlabel('sample (4-MU concentration)'); ax.set_ylabel('muon peak $N_\\mathrm{pe}$')
fig.tight_layout(); fig.savefig(os.path.join(OUT,'light_yield_4mu.png'),dpi=150,facecolor='white')
# ---- single PMT pulse with the charge as shaded area
d=np.loadtxt(DATA,delimiter=',',comments='#')
t,v=d.T; v=v-640.506; i=v.argmin()
a=i
while a>0 and v[a-1]<0: a-=1
b=i
while b<len(v)-1 and v[b+1]<0: b+=1
Q=-v[a:b+1].sum()*0.2/60  # pC (mV ns / Ohm)
print('Q pC',Q,'G',Q*1e-12/1.602e-19, t[a],t[b])
plt.rcParams.update({'font.size':17})
fig,ax=plt.subplots(figsize=(6.0,3.05))
m=(t>=86)&(t<=122)
ax.axhline(0,color=grey,ls='--',lw=1.3)
ax.fill_between(t[a:b+1],v[a:b+1],0,color='#e8a33d',alpha=0.55,lw=0,step=None)
ax.plot(t[m],v[m],color=navy,lw=2.2)
ax.text(121.5,4,'baseline',ha='right',va='bottom',color=grey,fontsize=15)
ax.annotate('shaded area\n= charge $Q$',xy=(99.8,-30),xytext=(106,-70),fontsize=17,color='#a8611a',
            arrowprops=dict(arrowstyle='-|>',color='#a8611a',lw=1.5),ha='left',va='center')
ax.set_xlim(86,122); ax.set_ylim(-102,14)
ax.set_xlabel('time (ns)'); ax.set_ylabel('voltage (mV)')
fig.tight_layout(pad=0.3); fig.savefig(os.path.join(OUT,'spe_pulse.png'),dpi=150,facecolor='white')
