"""Stage 3: try to break each stage 1 pass. usage: stage3.py real [n ...] -> s3_real.pkl"""
import sys,pickle; sys.path.insert(0,'F:/AsteroidPairs/fast'); from confirm import *
def fit(g,fs):
    """exact weighted fit per season of waves at all fs. returns S gain, per season amplitude (first wave), error, S"""
    t,y,so,ws,ns,sea=g; out=[]
    for w in range(sea):
        J=[j for j in range(ns) if ws[j]==w]; i=np.concatenate([np.arange(so[j],so[j+1]) for j in J]); K=np.concatenate([np.full(so[j+1]-so[j],j) for j in J]); W=np.concatenate([np.full(so[j+1]-so[j],1/np.sqrt((y[so[j]:so[j+1]]**2).mean())) for j in J])
        X=[K==j for j in J]
        for f in fs: X+=[np.cos(2*np.pi*f*(t[i]-t[i].mean())),np.sin(2*np.pi*f*(t[i]-t[i].mean()))]
        A=np.stack(X,1)*W[:,None]; b=y[i]*W; n=len(i); nf=len(J)
        if n-A.shape[1]<6: continue
        c,*_=np.linalg.lstsq(A,b,rcond=None); r=b-A@c; q=b-A[:,:nf]@np.linalg.lstsq(A[:,:nf],b,rcond=None)[0]; s2=(r@r)/(n-A.shape[1]); C=np.linalg.pinv(A.T@A)*s2
        out.append((-.5*(n-nf-2*len(fs))*np.log((r@r)/(q@q)),np.hypot(c[nf],c[nf+1]),np.sqrt((C[nf,nf]+C[nf+1,nf+1])/2),n,t[i].mean()))
    return np.array(out)
def top(g,f0,f1,over=4.,k=12,sep=None):
    a,df,S=run_scan(g,f0,f1,over=over); S=S.copy(); w=max(int(.02/df),2); o=[]
    for _ in range(k):
        i=int(S.argmax()); o.append((a+i*df,float(S[i]))); S[max(i-w,0):i+w+1]=-1
    return o
def go(n,f):
    a,z=ground(n); T,m,al,key=z[:4]; g=one(T,m,al,key); r=dict(n=n,f=f); F=top(g,1.,1000.); r['peaks']=F; r['f_all']=F[0][0]; L=top(g,.02,1.,k=1); r['very_slow']=L[0]
    f=F[0][0] if abs(F[0][0]-f)<.02 else f; q=fit(g,[f]); r['S']=q[:,0].sum(); r['amp']=[(round(x[4]/365.25+2000,1),round(2*x[1],3),round(2*x[2],3),round(x[0],1),int(x[3])) for x in q]
    A2=(q[:,1]**2-2*q[:,2]**2); w=1/q[:,2]**2; r['pp']=2*np.sqrt(max((A2*w).sum()/w.sum(),0))   # peak to peak, noise removed
    r['humps']={k:round(float(fit(g,[f,f*k])[:,0].sum()-r['S'])-0*1.,1) for k in (.5,1/3,2/3,.25,.75,1.5,2)}; r['nseas']=len(q)
    jk={}
    for fam in np.unique(key//256):
        k=key//256!=fam
        if k.sum()<40 or (~k).sum()<15: continue
        h=one(T[k],m[k],al[k],key[k])
        if h is None: continue
        P=top(h,1.,150.,k=1)[0]; jk[SVN[fam]]=(round(P[0],3),round(P[1],1),abs(P[0]-f)<.03)
    r['leave_out_survey']=jk; t,y,so,ws,ns,sea=g; b=[]
    for w in range(sea):   # leave out one season
        J=[j for j in range(ns) if ws[j]!=w]
        if not J: continue
        i=np.concatenate([np.arange(so[j],so[j+1]) for j in J]); s2=np.r_[0,np.cumsum([so[j+1]-so[j] for j in J])]; w2=np.unique(ws[J],return_inverse=True)[1]; h=(t[i],y[i],s2.astype(np.int64),w2.astype(np.int64),len(J),len(np.unique(w2))); P=top(h,1.,150.,k=1)[0]; b.append(abs(P[0]-f)<.03)
    r['leave_out_season']=(sum(b),len(b)); return r
if __name__=='__main__':
    mode=sys.argv[1]; S2=pickle.load(open(F_+f's2_{mode}.pkl','rb')); fn=F_+f's3_{mode}.pkl'; O=pickle.load(open(fn,'rb')) if os.path.exists(fn) else {}; L=[int(x) for x in sys.argv[2:]] or [o['n'] for o in sorted(S2.values(),key=lambda o:(not o['conf'],o['P']))]
    for n in L:
        if n not in O: O[n]=go(n,S2[n]['f']); pickle.dump(O,open(fn,'wb'))
        r=O[n]; o=S2[n]; p=r['peaks']; print('%7d %s P %.4f | best over 1-1000: %.3f S %.0f, next %s | <1/day: S %.0f | peak-to-peak %.2f | extra waves %s | leave out: %s | seasons %d/%d'%(n,'YES' if o['conf'] else ' - ',o['P'],p[0][0],p[0][1],', '.join('%.3f:%.0f'%x for x in p[1:4]),r['very_slow'][1],r['pp'],' '.join('%.2f:%.0f'%(k,v) for k,v in r['humps'].items() if v>6),' '.join('%s %s'%(k,'ok' if v[2] else '-> %.2f'%v[0]) for k,v in r['leave_out_survey'].items()),*r['leave_out_season']),flush=True)
