import sys; sys.argv=['x','none']; exec(open('F:/Lopside/tess/two.py',encoding='utf8').read().split("if __name__")[0]); import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'Segoe UI','font.size':12.5,'axes.spines.top':False,'axes.spines.right':False}); d=fold('1722_46_4_2'); t,q,y,W=d['raw']; m=np.nanpercentile(d['F'],95); ok=W>.3; C=[.2125,.7125]
fig,ax=plt.subplots(1,3,figsize=(15,4.8),sharey=True,gridspec_kw=dict(width_ratios=[1.5,1,1]))
def B(c,w,n): # median per bin, degrees from c
    x=((q-c+.5)%1-.5)*360; e=np.linspace(-w,w,n+1); k=np.digitize(x,e)-1; X=(e[1:]+e[:-1])/2; Y=np.array([np.median(y[ok&(k==i)]) if (ok&(k==i)).sum()>2 else np.nan for i in range(n)])/m*100; return X,Y,np.array([1.25*y[ok&(k==i)].std()/np.sqrt(max((ok&(k==i)).sum(),1)) for i in range(n)])/m*100
X,Y,_=B(.4625,180,100); ax[0].plot(X+180,Y,'o',color='#3a4252',ms=4); ax[0].set_xlabel('one turn, 29.1 hours, in degrees'); ax[0].set_ylabel('brightness, %'); ax[0].set_title('(1722) Goffin, December 2021, TESS',loc='left'); ax[0].set_xticks(range(0,361,60))
P=[]
for j,c in enumerate(C):
    X,Y,E=B(c,45,45); i=np.where((X>-20)&(X<0))[0]; i2=np.where((X>0)&(X<20))[0]; a,b=X[i[np.nanargmin(Y[i])]],X[i2[np.nanargmin(Y[i2])]]; mid=(a+b)/2; ax[j+1].errorbar(X-mid,Y,E,fmt='o-',color='#3a4252',ms=5,lw=.8,elinewidth=.8); print('lowest bins',a,b,'gap',b-a)
    for z in(-10,10): ax[j+1].axvline(z,color='#b23a4b',lw=1.6,ls='--')
    ax[j+1].set_title(f"{('first','second')[j]} drop: two dips",loc='left'); ax[j+1].set_xlabel('degrees of a turn'); ax[j+1].set_xlim(-45,45)
ax[1].text(-10,83,'20.0°',color='#b23a4b',ha='left'); ax[1].annotate('',(-10,81),(10,81),arrowprops=dict(arrowstyle='<->',color='#b23a4b')); 
for x in ax: x.grid(axis='y',alpha=.25)
ax[0].set_ylim(40,105); fig.tight_layout(); fig.savefig('F:/Lopside/goffin.png',dpi=100)
