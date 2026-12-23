import json,pickle,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, io,contextlib
plt.rcParams.update({'font.family':'Segoe UI','font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#c3c2b7','xtick.color':'#52514e','ytick.color':'#52514e','axes.labelcolor':'#52514e','text.color':'#0b0b0b'})
B=json.load(open('hbins.json')); fig,(p,q)=plt.subplots(1,2,figsize=(11.6,5),facecolor='#fcfcfb',gridspec_kw=dict(width_ratios=[1.35,1]))
for z in (p,q): z.set_facecolor('#fcfcfb'); z.set_axisbelow(True); z.tick_params(length=0)
p.grid(axis='y',color='#e1e0d9',lw=.8); p.axhline(0,color='#898781',lw=1); KM=149597870.7*1e-4/1e6*1e3   # 1e-4 AU per million years in metres a year
xx=np.array([1.872,1.992]); sl,c0=57.1,-.83; p.plot(xx,(c0+sl*(xx-1.944))*KM,color='#0b0b0b',lw=1.6,zorder=2)
for k,c,l,m in (('out','#b5b3a9','Same zone, not in the family (226)','s'),('first','#2a78d6','Family, first sample (2,227)','o'),('new','#eb6834','Family, second sample (2,211)','D')):
    r=np.array([[b[1],b[2],b[3]] for b in B if b[0]==k]); p.errorbar(r[:,0],r[:,1]*KM,r[:,2]*KM,fmt=m,ms=7.5 if k!='out' else 6.5,color=c,ecolor=c,elinewidth=1.8,mec='#fcfcfb',mew=1.2,label=l,zorder=3 if k=='out' else 4)
p.set_xlabel('Mean distance from the Sun, AU (1 = Earth)'); p.set_ylabel('Drift, metres a year'); p.set_title('The farther from the middle, the faster outward',loc='left',fontsize=12,fontweight='semibold'); p.legend(frameon=False,loc='upper left',fontsize=10); p.set_ylim(-85,75); p.text(1.991,-62,'moving inward',ha='right',color='#52514e',fontsize=10); p.text(1.875,8,'moving outward',color='#52514e',fontsize=10)
G=[('LINEAR',41.2,9.6),('Catalina',44.2,7.6),('Spacewatch',65.8,15.6),('Pan-STARRS',55.2,5.4),('ATLAS',59.4,10.5),('ZTF',24.7,17.5),('NEAT, LONEOS, Sloan',47.6,8.0),('Mt Lemmon, Bok, others',48.2,13.4),('All other telescopes',46.5,8.9)]
q.axvspan(57.1-3.7,57.1+3.7,color='#dbe7f6',lw=0); q.axvline(0,color='#898781',lw=1); q.grid(axis='x',color='#e1e0d9',lw=.8)
for i,(n,s,e) in enumerate(G): q.errorbar(s,-i,xerr=e,fmt='o',ms=8,color='#2a78d6',elinewidth=1.8,mec='#fcfcfb',mew=1.2)
q.set_yticks([-i for i in range(9)]); q.set_yticklabels([g[0] for g in G]); q.set_xlim(-12,92); q.set_xlabel('Slope of the left graph, 0.0001 AU per AU per million years'); q.set_title('Every group of telescopes sees it',loc='left',fontsize=12,fontweight='semibold'); q.text(57.1,.62,'all together',ha='center',color='#52514e',fontsize=10); q.text(1,-8.75,'0 = not spreading',color='#52514e',fontsize=10); q.set_ylim(-9.1,1.1); q.spines['left'].set_visible(False)
fig.tight_layout(w_pad=2.5); fig.savefig('pub/family_spreading.png',dpi=130); print(KM, 57.1*.05*KM)
