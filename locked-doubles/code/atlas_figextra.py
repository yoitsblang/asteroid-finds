"""picture and numbers of the extra loss (see extra.py). AB = everything the fit alone picked: ATLAS had no say in this choice"""
import pickle; exec(open('F:/Lopside/final.py',encoding='utf8').read().split("if __name__=='__main__':\n    from coll")[0]); import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'Segoe UI','axes.spines.top':False,'axes.spines.right':False}); DK,RD='#3a4252','#b23a4b'; K=pickle.load(open('F:/Lopside/atlas/extra.pkl','rb')); AB=[o['u'] for o in NEW if o['m']>=25 and o['u'] in K]; KNN=[o['u'] for o in KN if o['u'] in K]; NO=[54368]
def pool(L,w,c):
    X=[];Y=[];I=[]
    for i,u in enumerate(L):
        if w not in K[u]: continue
        r=K[u][w]; x,y=r[2*c],r[2*c+1]; X.append(x); Y.append(y); I.append((r[5]+1e7*i) if w=='a' else np.full(len(x),float(i)))
    return np.concatenate(X),np.concatenate(Y),np.concatenate(I)
def slope(x,y,I,cap=.5): # wild points cut at the same distance from both pictures; error by resampling nights (ATLAS) or asteroids (Gaia)
    y=np.clip(y,np.minimum(0,x)-cap,np.maximum(0,x)+cap); s=lambda q:(x[q]*y[q]).sum()/(x[q]**2).sum(); un,iv=np.unique(I,return_inverse=True); a=np.bincount(iv,x*y); b=np.bincount(iv,x*x); rng=np.random.default_rng(1); bs=[(lambda k:a[k].sum()/b[k].sum())(rng.integers(0,len(un),len(un))) for _ in range(1000)]; return s(slice(None)),np.std(bs)
def bins(x,y,I,bn,cap=.5):
    r=[]; y=np.clip(y,np.minimum(0,x)-cap,np.maximum(0,x)+cap)
    for a,b in zip(bn,bn[1:]):
        q=(x>a)&(x<=b)
        if q.sum()<8: continue
        un,iv=np.unique(I[q],return_inverse=True); mm=np.bincount(iv,y[q])/np.bincount(iv); r.append((x[q].mean(),y[q].mean(),max(y[q].std()/q.sum()**.5,mm.std()/max(1,len(un)-1)**.5 if len(un)>5 else 0),int(q.sum())))
    return np.array(r)
OUT={}
for w,nm in(('a','ATLAS'),('g','Gaia')):
    for L,l in((AB,'new, picked by the fit alone'),(KNN,'known pairs'),(NO,'(54368)')):
        for c,cn in((0,'one body'),(1,'touching')):
            try: x,y,I=pool(L,w,c); s=slope(x,y,I); q=abs(x)>.1; print(nm,l,'against',cn,'points %d, over .1 mag apart %d, slope %.2f +- %.2f'%(len(x),q.sum(),*s)); OUT[f'{w}{c}{l[0]}']=(*map(float,s),int(q.sum()))
            except ValueError: pass
OUT.update(n=len(AB),na=sum(len(K[u]['a'][0]) for u in AB),ng=sum('g' in K[u] for u in AB)); json.dump(OUT,open('F:/Lopside/atlas/extra.json','w')); BN=[-.5,-.2,-.12,-.07,-.035,.035,.07,.12,.2,.3,.6]
for out,sz,fs,dpi in(('F:/Lopside/forecast-test.png',(10.5,5.4),13,100),('C:/Users/HP-Omen/Documents/Discoveries/page/img/double_forecast.png',(6.4,9.8),12,110)):
    plt.rcParams.update({'font.size':fs}); fig,ax=plt.subplots(*((1,2) if sz[0]>7 else (2,1)),figsize=sz)
    for x_,w,nm in((ax[0],'g','Gaia, 2014 to 2020'),(ax[1],'a','ATLAS, 2015 to 2026')):
        x,y,I=pool(AB,w,0); q=abs(x)>.05; R=bins(x,y,I,BN); x_.axhline(0,color='#2f7fc1',lw=2); x_.plot([-.3,.55],[-.3,.55],color=RD,lw=1.6); x_.plot(x[q],y[q],'o',color='#c5cad3',ms=2.6 if w=='a' else 5,alpha=.4 if w=='a' else .9,mew=0); x_.errorbar(R[:,0],R[:,1],R[:,2],fmt='o',color=DK,ms=8,lw=2,mec='white'); x_.set_xlim(-.24,.52); x_.set_ylim(-.45,.75); x_.set_title(nm,loc='left',fontsize=fs+1); x_.set_xlabel('extra loss foretold by two bodies, magnitudes'); x_.set_ylabel('extra loss measured'); x_.text(.5,.02,'if it is one body',color='#2f7fc1',ha='right',va='bottom',fontsize=fs-1); x_.text(.36,.5,'if it is two',color=RD,ha='right',va='bottom',fontsize=fs-1); x_.grid(color='#eef0f3'); x_.set_axisbelow(True); print(nm,R.round(3).tolist())
    fig.tight_layout(); fig.savefig(out,dpi=dpi); plt.close(fig)
