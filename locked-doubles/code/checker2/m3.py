import sys; sys.path.insert(0,'F:/Lopside/referee2'); from g3 import *
def seg(tags,s,ap,Ps,nseg,db,deg,nh):
    D=raw(tags,ap); f,k,sc=clean(D,P=Ps,deg=deg,nh=nh); T=D[k,0]; f=f[k]; e=D[k,2]*sc; O=[]; t=[];X=[]
    for tg in tags: o=pickle.load(open(f'F:/Lopside/referee2/lc_1722_{tg}.pkl','rb')); t.append(o['t']-2460000); X.append(np.column_stack([o['al'],o['E'],o['S']]))
    t=np.concatenate(t); X=np.vstack(X); i=np.argsort(t); t,X=t[i],X[i]; ed=np.percentile(T,np.linspace(0,100,nseg+1)); sg=np.clip(np.searchsorted(ed,T,side='right')-1,0,nseg-1)
    for g in range(nseg):
        q=sg==g; tm=T[q].mean(); u=T[q]*24/Ps; b=np.floor((u%1)/db).astype(int)
        for z in np.unique(b):
            w=b==z; ff=f[q][w]; 
            if len(ff)<3: continue
            mf=ff.mean(); er=max(np.median(e[q])/len(ff)**.5,ff.std()/len(ff)**.5*.7); uu=(u[w]%1).mean(); N=np.round(tm*24/Ps-uu); tt=(N+uu)*Ps/24; O.append([tt+2460000,-2.5*np.log10(mf),1.0857*er/mf,*[np.interp(tt,t,X[:,j]) for j in range(7)],s,g])
    return np.array(O)
L=[seg(('46_2','46_3'),46,0,29.058,3,.0125,2,14),seg(('45_3',),45,0,29.06,1,.02,1,8),seg(('32_4',),32,2,29.087,4,.0125,2,14)]
[print(len(q),np.median(q[:,2]).round(4)) for q in L]; np.save('F:/Lopside/referee2/d_1722.npy',np.vstack(L))
