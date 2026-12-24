"""fair scores: two apart ellipsoids, touching or overlapping ellipsoids, any convex body; axis free; TESS (mine) + ZTF. o7.py n"""
import sys; sys.path.insert(0,'F:/Lopside/referee3'); N_=sys.argv[1]; from obj import *; import obj,cfg3,pickle,time
n=int(N_); P=cfg3.P[n]; AX=pickle.load(open('axes.pkl','rb'))[n]; poles=[]
for m,(sr,h) in AX.items(): l,b,_=[float(v) for v in h.split()]; poles.append((l,b))
if len(poles)==1: poles.append(((poles[0][0]+180)%360,poles[0][1]))
fl={13:.015,44:.03,92:.015,37:.02,21:.02,90:.02,56:.02,45:.02,47:.012,61:.015}; d=Data(n,floor=fl); lo,hi=bounds(P); t0=time.time(); print(n,'axes',poles,{int(g):int((d.g==g).sum()) for g in np.unique(d.g)}); out={}
def go(lab,sh,starts,nf):
    R=[]
    for l,b in poles:
        for e in starts: 
            r=run(d,sh,scan(d,l,b,P,sh,e,12),lo,hi,nfev=nf); R.append((rob(d,report(d,r.x,sh)[1]),r.x))
    R.sort(key=lambda q:q[0]); r=run(d,sh,R[0][1],lo,hi,nfev=25); s,rr=report(d,r.x,sh); R.insert(0,(rob(d,rr),r.x)); out[lab]=R; print(lab,'robust %.0f'%R[0][0],' '.join(s.split()[3:]),'| all starts',[round(q[0]) for q in R[1:]],R[0][1].round(3).tolist(),'%.0f s'%(time.time()-t0),flush=True); return R[0]
a=go('APART',two,([.2,.13,.12,.16,.11,.1,0,0],[.3,.17,.14,.2,.13,.12,0,0]),18)
t1=go('TOUCH 1.0',Gsh(1.),([.5,.12,.1,.5,.12,.1,0,0],[.5,.3,.22,.5,.3,.22,0,0],[.65,.3,.25,.35,.2,.18,0,0]),12)
t2=go('TOUCH 1.15',Gsh(1.15),([.5,.3,.22,.5,.3,.22,0,0],[.65,.3,.25,.35,.2,.18,0,0]),12)
G=[]
for v in (.35,.5,.65,.8):
    r=run(d,Gsh(v),a[1],lo,hi,nfev=18); r0=run(d,Gsh(v),t1[1],lo,hi,nfev=18) if v>=.65 else r; r=min((r,r0),key=lambda q:q.cost); G.append((v,round(rob(d,report(d,r.x,Gsh(v))[1]))))
print('long axes fill this share of the separation:',G,'%.0f s'%(time.time()-t0)); C,A,R=two(a[1]); w=np.sqrt((A[:,0]*np.sin(R))**2+(A[:,1]*np.cos(R))**2); V=A.prod(1); print('pair: size ratio %.2f'%((V.min()/V.max())**(1/3)),'(w1+w2)/d %.2f'%w.sum(),'distance / equal-area radius %.1f'%(1/np.sqrt((V**(2/3)).sum())),'density %.0f'%(3*np.pi/(6.674e-11*(P*3600)**2)/V.sum()))
pickle.dump(dict(two=[(0,a[1])],**out),open(f'F:/Lopside/referee3/obj_{n}.pkl','wb'))
