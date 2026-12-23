from lag3 import *; import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'Segoe UI','font.size':11,'axes.edgecolor':'#cccccc','axes.labelcolor':'#666666','xtick.color':'#666666','ytick.color':'#666666'}); S=load(); C=('#257de0','#f47230','#00b894'); fig,ax=plt.subplots(1,2,figsize=(12,5.2),facecolor='white')
yr=lambda v:2000+(v[:,1]-2451545)/365.25; sel=lambda st,c,a,b:S[st][(S[st][:,8]==c)&(yr(S[st])>=a)&(yr(S[st])<b)]
A=ax[0]
for nm,L,col in (('ATLAS, 5 telescopes, 2025 and 2026',[(s,2) for s in('T05','T08','M22','W68','R17')],C[0]),('Pan-STARRS, 2 telescopes, 2025 and 2026',[(s,3) for s in('F51','F52')],C[1]),('Rubin, 2025',[('X05',3)],C[2])):
    X=[];Y=[]
    for s,c in L:
        E,P,Z,ast,y=nightly(sel(s,c,2025,2027),PMB,s)
        for j in (0,1): X.append(P[j]); Y.append(E[j]-np.median(E[j]+(np.median(P[j])*(np.median(y)-2015.5) if s[0] in 'TMWR' else 0))*(0 if s[0] in 'TMWR' else 1))
    X=np.concatenate(X); Y=np.concatenate(Y); b=np.arange(-14,11,2.); xs=[];ys=[];es=[]
    for lo in b:
        w=(X>=lo)&(X<lo+2)
        if w.sum()>150: xs.append(X[w].mean()); ys.append(np.mean(np.clip(Y[w],-400,400))); es.append(Y[w].std()/np.sqrt(w.sum()/4))
    A.errorbar(xs,ys,es,fmt='o',ms=8,color=col,mec='white',mew=1.5,lw=2,label=nm,zorder=3)
x=np.array([-13,10]); A.plot(x,-x*10.3,color='#666666',lw=1.2,ls=(0,(4,3)),zorder=1); A.text(-6.6,92,'expected if the stars are left\nwhere they were in mid 2015',color='#666666',fontsize=10); A.set_xlabel('Average motion of the stars in that part of the sky (thousandths of an arcsecond a year)'); A.set_ylabel('Average error of the reported positions (same unit)'); A.set_title('ATLAS is off by exactly how far the stars have moved',loc='left',fontsize=13,color='#191919'); A.legend(frameon=False,loc='lower left',fontsize=10,labelcolor='#191919')
B=ax[1]; y0=np.arange(2017,2027.6,.5); B.plot(y0,y0-2015.5,color='#666666',lw=1.2,ls=(0,(4,3)),zorder=1); B.text(2019.0,7.2,'expected if the stars\nare frozen in mid 2015',color='#666666',fontsize=10,ha='center')
def series(L,c,a0,a1):
    r=[]
    for a in range(a0,a1):
        q=[]
        for s in L:
            v=sel(s,c,a,a+1) if s in S else []
            if len(v)>800: z=years(v,PMB,s,60); q.append((z[0][0],z[1][0],z[4]))
        if q: q=np.array(q); w=1/q[:,1]**2; r.append(((q[:,2]*w).sum()/w.sum(),(q[:,0]*w).sum()/w.sum(),max(w.sum()**-.5,np.sqrt((w*(q[:,0]-(q[:,0]*w).sum()/w.sum())**2).sum()/w.sum()/max(len(q)-1,1)))))
    return np.array(r)
for nm,L,c,a0,a1,col in (('ATLAS (Gaia 2)',('T05','T08','M22','W68','R17'),2,2019,2027,C[0]),('Pan-STARRS',('F51','F52'),1,2018,2023,C[1]),(None,('F51','F52'),3,2023,2027,C[1]),('Rubin',('X05',),3,2025,2026,C[2])):
    r=series(L,c,a0,a1); print(nm,np.round(r,2).tolist()); B.errorbar(r[:,0],r[:,1],r[:,2],fmt='o-',ms=8,lw=2,color=col,mec='white',mew=1.5,label=nm,zorder=3)
B.annotate('Pan-STARRS switches\nto Gaia 3 in 2023',(2023.6,.6),(2021.2,-1.9),color='#666666',fontsize=10,arrowprops=dict(arrowstyle='-',color='#aaaaaa')); B.set_ylim(-2.4,12.5); B.set_xlim(2017,2027.3); B.set_xlabel('Year of the pictures'); B.set_ylabel('How old the star positions are (years)'); B.set_title('The error grows every year, and is still there in 2026',loc='left',fontsize=13,color='#191919'); B.legend(frameon=False,loc='upper left',fontsize=10,labelcolor='#191919')
for a in ax: a.grid(color='#eeeeee',lw=.8); a.set_axisbelow(True); [a.spines[k].set_visible(False) for k in('top','right')]
plt.tight_layout(); plt.savefig('atlas_stars.png',dpi=140)
