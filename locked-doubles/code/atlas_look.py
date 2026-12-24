"""one asteroid, ATLAS season by season: which picture fits, how strong is the loss"""
import sys; NU=int(sys.argv[1]); src=open('F:/Lopside/atlas/grade.py',encoding='utf8').read().split("if __name__=='__main__':\n    LST")[0]; sys.argv=['x','90','1','0']; exec(src)
ns=load(NU); t,red,X,ok,Y,g=model(ns,NU); b=best(ns); print(NU,'best',b,{k:(round(float(v[2][0])),[round(float(q),2) for q in v[1]] if v[1] is not None else None) for k,v in ns['OUT'].items()},'N',len(ns['F']['ly']),'P',ns['sp']['P'])
E={k:resid((red-Y[k][0]-Y[k][1])[ok],X[ok]) for k in Y}; s=E[b][1]; T=t[ok]; cut=np.r_[True,np.diff(np.sort(T))>90]; st=np.sort(T)[cut]; lab=np.searchsorted(st,T,side='right')-1; lo=Y[b][1][ok]; y=E[b][0]+lo
import datetime as d_
for i in range(len(st)):
    q=lab==i; r=q&(lo>.1); u=lambda j:(d_.datetime(2000,1,1)+d_.timedelta(days=float(j)-2451544.5)).strftime('%Y-%m'); print(u(T[q].min()),u(T[q].max()),'n %d'%q.sum(),'off edge %.0f to %.0f'%(Y[b][3][ok][q].min(),Y[b][3][ok][q].max()),' '.join('%s %.0f'%(k,np.minimum((E[k][0][q]/s)**2,16).sum()) for k in Y),'loss %d'%r.sum(),'strength %.2f'%((y[r]*lo[r]).sum()/(lo[r]**2).sum()) if r.any() else '')
