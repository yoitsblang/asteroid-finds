import pickle,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'Segoe UI','font.size':14,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#c3c2b7','xtick.color':'#52514e','ytick.color':'#52514e','axes.labelcolor':'#52514e','text.color':'#0b0b0b'}); BL,OR,GR='#2a78d6','#eb6834','#898781'
Z=pickle.load(open('tess/figdata.pkl','rb'))
for k,er,fn in (('4350',.078/1.0413,'moon_shibecha'),('6364',.076/2.3042,'moon_6364')):
    p,y,s=Z[k]; fig,x=plt.subplots(figsize=(7.4,5),facecolor='#fcfcfb'); x.set_facecolor('#fcfcfb'); x.grid(axis='y',color='#e1e0d9',lw=.8); x.set_axisbelow(True); x.tick_params(length=0)
    for u in (0,.5): x.axvspan(u-er,u+er,color=OR,alpha=.14,lw=0,zorder=0); x.axvline(u,color=OR,lw=2,zorder=0)
    x.errorbar(p,y,s,fmt='o',ms=8,color=BL,ecolor='#a9c8ee',elinewidth=2,mec='#fcfcfb',mew=.8); x.set_xticks([0,.5]); x.set_xticklabels(['crossing\npredicted','half an\norbit later']); x.set_xlim(-.27,.77); x.set_ylabel('Brightness, %'); fig.tight_layout(); fig.savefig('C:/Users/HP-Omen/Documents/Discoveries/page/img/'+fn+'.png',dpi=110)
