import sys; sys.path.insert(0,'F:/Lopside/referee2'); from obj import *
P,poles,fl=CFG[49938]; d=Data(49938,floor=fl); d.good&=(d.g!=45); lo,hi=bounds(P); R=[]
for c,x in pickle.load(open('F:/Lopside/referee2/k1.pkl','rb'))[:5]:
    r=run(d,two,x,lo,hi,nfev=40); s,rr=report(d,r.x,two); R.append((r.cost,r.x)); print('k1 start -> robust %.0f'%rob(d,rr),' '.join(s.split()[4:]),r.x.round(3).tolist(),'gap %.2f'%(1-abs(r.x[5])-abs(r.x[8])),flush=True)
R.sort(key=lambda q:q[0]); pickle.dump(R,open('F:/Lopside/referee2/k2.pkl','wb')); x0=R[0][1]
for G in (.45,.5,.55,.6,.65,.7,.8,.9,1.,1.15):
    y=x0.copy() if G==.45 else y; r=run(d,Gsh(G),y,lo,hi,nfev=25); y=r.x; s,rr=report(d,r.x,Gsh(G)); print('G',G,'robust %.0f'%rob(d,rr),' '.join(s.split()[4:]),r.x.round(3).tolist(),flush=True)
