"""Wave search from 1 to 1000 cycles per day in many-season, many-survey brightness data. One height and phase per season; own zero point (and phase-angle slope) per survey and band."""
from geo import *; from geo import _X
FAM=np.array([0,0,0,0,0,1,2,2,3,4,5,6,7,8],np.uint8)   # ATLAS 5 sites = one family per band (own clip), ZTF, PS, G96, 703, V06, I52, X05, C57
SVN=['ATLAS','ZTF','PS','G96','703','V06','I52','Rubin','TESS']; FAST=48/2.2
@nb.njit(cache=True)
def groups(T,m,al,key,gap,nmin,to,yo,ko,so,ws,maxspan):
    """T sorted. splits in seasons, removes zero point and slope per key, clips. returns kept count, number of subgroups, seasons. so: season start index of each subgroup"""
    n=len(T); k=0; ns=0; nsea=0; i0=0
    for i in range(1,n+1):
        if i<n and T[i]-T[i-1]<gap and T[i]-T[i0]<maxspan: continue
        started=False
        for q in np.unique(key[i0:i]):
            idx=i0+np.nonzero(key[i0:i]==q)[0]; nn=len(idx)
            if nn<nmin: continue
            y=m[idx].astype(np.float64); a=al[idx]; keep=np.ones(nn,np.bool_); e=y.copy(); s=0.
            for it in range(5):
                c=keep.sum(); my=y[keep].mean(); ma=a[keep].mean(); sl=0.
                if c>=25:
                    va=((a[keep]-ma)**2).sum()
                    if va>1e-8: sl=((a[keep]-ma)*(y[keep]-my)).sum()/va
                e=y-my-sl*(a-ma); s=max(1.4826*np.median(np.abs(e[keep]-np.median(e[keep]))),.02); keep=np.abs(e)<3.2*s
                if keep.sum()<nmin: break
            if keep.sum()<nmin or s>.6: continue
            if not started: started=True; nsea+=1
            mm=e[keep].mean(); so[ns]=k; ws[ns]=nsea-1; v=0.
            for j in range(nn):
                if keep[j]: to[k]=T[idx[j]]; yo[k]=e[j]-mm; ko[k]=ns; v+=yo[k]**2; k+=1
            ns+=1
        i0=i
    so[ns]=k; return k,ns,nsea
@nb.njit(cache=True,fastmath=True)
def scan(t,y,so,ws,ns,f0,df,nf,S):
    """S[k] = summed log likelihood gain at f0+k*df. so: subgroup starts; ws: season of each subgroup"""
    B=1024; nbk=(nf+B-1)//B; S[:]=0; a=0
    while a<ns:
        b=a
        while b<ns and ws[b]==ws[a]: b+=1
        i0,i1=so[a],so[b]; n=i1-i0; tm=t[i0:i1].mean(); wt=np.empty(b-a,np.float32); YY=0.
        for g in range(a,b):
            v=0.
            for i in range(so[g],so[g+1]): v+=y[i]*y[i]
            v/=so[g+1]-so[g]; wt[g-a]=1/v; YY+=so[g+1]-so[g]
        tc=np.empty((n,B),np.float32); ts=np.empty((n,B),np.float32)
        for i in range(n):
            w=2*np.pi*df*(t[i0+i]-tm)
            for k in range(B): tc[i,k]=np.cos(w*k); ts[i,k]=np.sin(w*k)
        CC=np.empty(B,np.float32);SS=np.empty(B,np.float32);CS=np.empty(B,np.float32);YC=np.empty(B,np.float32);YS=np.empty(B,np.float32);C=np.empty(B,np.float32);Q=np.empty(B,np.float32);c2=np.empty(B,np.float32);cs=np.empty(B,np.float32); dof=.5*(n-(b-a)-2)
        for h in range(nbk):
            f=f0+h*B*df; CC[:]=0;SS[:]=0;CS[:]=0;YC[:]=0;YS[:]=0
            for g in range(a,b):
                C[:]=0;Q[:]=0;c2[:]=0;cs[:]=0; W=wt[g-a]; ng=np.float32(so[g+1]-so[g]); inv=np.float32(1)/ng
                for i in range(so[g]-i0,so[g+1]-i0):
                    ph=f*(t[i0+i]-tm); ph=2*np.pi*(ph-np.floor(ph)); c0=np.float32(np.cos(ph)); s0=np.float32(np.sin(ph)); yy=np.float32(y[i0+i])*W; A=tc[i]; Z=ts[i]
                    for k in range(B):
                        u=c0*A[k]-s0*Z[k]; v=s0*A[k]+c0*Z[k]; C[k]+=u; Q[k]+=v; c2[k]+=u*u; cs[k]+=u*v; YC[k]+=yy*u; YS[k]+=yy*v
                for k in range(B): CC[k]+=W*(c2[k]-C[k]*C[k]*inv); SS[k]+=W*(ng-c2[k]-Q[k]*Q[k]*inv); CS[k]+=W*(cs[k]-C[k]*Q[k]*inv)
            e=min(B,nf-h*B); fy=np.float32(1/YY); fd=np.float32(dof)
            for k in range(e):
                det=CC[k]*SS[k]-CS[k]*CS[k]; det=max(det,np.float32(1e-3)*CC[k]*SS[k]+np.float32(1e-9)); p=(YC[k]*YC[k]*SS[k]+YS[k]*YS[k]*CC[k]-2*YC[k]*YS[k]*CS[k])/det*fy; p=min(max(p,np.float32(0)),np.float32(.999)); S[h*B+k]-=fd*np.log(np.float32(1)-p)
        a=b
def prep(T,m,al,key,gap=60.,nmin=12,maxspan=250.):
    n=len(T); o=np.argsort(T,kind='stable'); to=np.empty(n); yo=np.empty(n); ko=np.empty(n,np.int64); so=np.empty(n+1,np.int64); ws=np.empty(n+1,np.int64); k,ns,sea=groups(T[o],m[o].astype(float),al[o],key[o].astype(np.int64),gap,nmin,to,yo,ko,so,ws,maxspan); return to[:k],yo[:k],so[:ns+1],ws[:ns],ns,sea
def spanmax(g): t,y,so,ws,ns,sea=g; return max(t[so[:-1][ws==w].min():so[1:][ws==w].max()].max()-t[so[:-1][ws==w].min():so[1:][ws==w].max()].min() for w in range(sea))
def run_scan(g,f0=1.,f1=1000.,over=5.):
    t,y,so,ws,ns,sea=g; df=1/(over*max(spanmax(g),5.)); nf=int((f1-f0)/df); S=np.empty(nf,np.float32); scan(t,y,so,ws,ns,f0,df,nf,S); return f0,df,S
def peaks(f0,df,S):
    k0=int((FAST-f0)/df); ks=int(S[:k0].argmax()); kf=k0+int(S[k0:].argmax()); return f0+ks*df,float(S[ks]),f0+kf*df,float(S[kf])
if __name__=='__main__':
    r=np.random.default_rng(1); t=np.sort(np.concatenate([y0*400+r.integers(0,120,12)[:,None]+np.array([.3,.31,.32,.335])[None] for y0 in range(6)]).ravel()); key=r.integers(0,2,len(t)); al=np.abs((t%400)-60)/200
    for f in (6.3,150.123,689.4):
        m=.15*np.sin(2*np.pi*f*t)+.12*r.normal(size=len(t))+key*.5; g=prep(t,m,al,key,nmin=10); run_scan(g,1,3); s=time.time() if 'time' in globals() else 0; import time; s=time.time(); q=run_scan(g); e=time.time()-s; p=peaks(*q); print(f,'n',len(g[0]),'sub',g[4],'seasons',g[5],'nf',len(q[2]),'%.3f s'%e,p)
        # slow exact check at the top peak
        fb=p[2] if p[3]>p[1] else p[0]; L=0
        for w in range(g[5]):
            i=np.concatenate([np.arange(g[2][j],g[2][j+1]) for j in range(g[4]) if g[3][j]==w]); W=np.concatenate([np.full(g[2][j+1]-g[2][j],1/(g[1][g[2][j]:g[2][j+1]]**2).mean()) for j in range(g[4]) if g[3][j]==w])**.5; K=np.concatenate([np.full(g[2][j+1]-g[2][j],j) for j in range(g[4]) if g[3][j]==w]); A=np.stack([K==j for j in np.unique(K)]+[np.cos(2*np.pi*fb*g[0][i]),np.sin(2*np.pi*fb*g[0][i])],1)*W[:,None]; b=g[1][i]*W; e2=b-A@np.linalg.lstsq(A,b,rcond=None)[0]; L-=.5*(len(i)-A.shape[1])*np.log((e2@e2)/(b@b))
        print('   exact S at that peak %.3f'%L)
