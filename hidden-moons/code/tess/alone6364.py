"""(6364) from TESS alone: dips search 1.1 to 5 d, both cameras together, frames with stars or bright sky out"""
import sys; sys.argv=['x']
import json,pickle,numpy as np
from ecl import prep,despin
z={x['number']:x for x in json.load(open('F:/Moons/final.json'))}[6364]; C=[]
for k in ('6364_46_3_4','6364_46_4_1'):
    L=pickle.load(open('lc/'+k+'.pkl','rb')); N,B=np.array(L['N'],float),np.array(L['B'],float); bad=(N>1.5*np.nanmedian(N))|(B>3*np.nanmedian(B)); L=dict(L); F=np.array(L['F'],float); F[bad]=np.nan; L['F']=F
    t,y,w=prep(L)[:3]; c,fb,e,x=despin(t,y,w,[1.],nh=0,step=2.); w=w/(np.median((e*np.sqrt(w))**2)/.4549); g=abs(e)*np.sqrt(w)<4.5; C.append((t[g],e[g],w[g]))
t,e,w=[np.concatenate(x) for x in zip(*C)]; dur=.11; T=np.ptp(t); f=np.arange(1/5,1/1.1,1/T/25); S=[]; print('span %.1f d, %d frames, %d periods'%(T,len(t),len(f)))
for q in f:
    P=1/q; m=int(np.ceil(3*P/dur)); m+=m%2; b=np.minimum(((t/P)%1*m).astype(int),m-1); A,B=np.bincount(b,w*e,m),np.bincount(b,w,m); A,B=A+np.roll(A,1)+np.roll(A,-1),B+np.roll(B,1)+np.roll(B,-1); A2,B2=A+np.roll(A,m//2),B+np.roll(B,m//2); full=(B>0)&(np.roll(B,m//2)>0); S.append(np.where(full,-A2/np.sqrt(np.maximum(B2,1e-9)),-9).max())
S=np.array(S); P=1/f; i=S.argmax(); print('best %.4f d %.2f sigma'%(P[i],S[i])); o=np.argsort(-S); seen=[]
for j in o:
    if all(abs(P[j]/p-1)>.03 for p in seen): seen.append(P[j]); print('  %.3f %.2f'%(P[j],S[j]))
    if len(seen)>7: break
np.save('alone6364.npy',np.c_[P,S])
