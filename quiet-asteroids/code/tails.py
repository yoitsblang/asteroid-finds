"""Tail-side test on real pictures. tails.py part of seconds. For every picture in hits/tail_exp.pkl: fetch, open each chip, measure asteroids and like-bright stars: light in 36 slices of 10 degrees, counted from the direction away from the Sun, in rings 2.5-4, 4-8, 8-12 arcsec. One file per picture in tail/. The picture is deleted afterwards."""
import sys,os,time,csv,json,pickle,urllib.request,shutil,numpy as np; sys.path.insert(0,'F:/AsteroidPairs/comet'); from decam import hdr,image,pixel
from scipy.ndimage import gaussian_filter,maximum_filter,binary_dilation,binary_propagation; from dirs import directions; from pic import md5
EX=list(csv.DictReader(open('exposures.csv'))); R=17.0; EDG=(2.5,4,8,12); SEG=36
def fetch(e):
    q=md5(EX[e]['exposure']); f=f'tmp/{EX[e]["exposure"]}.fz'
    if not q: raise RuntimeError('not in archive')
    for t in range(3):
        try:
            with urllib.request.urlopen(urllib.request.Request(f'https://astroarchive.noirlab.edu/api/retrieve/{q[0]["md5sum"]}/',headers={'User-Agent':'research-script'}),timeout=120) as r,open(f,'wb') as o: shutil.copyfileobj(r,o,1<<20)
            return f
        except Exception as x:
            if t==2: raise
            time.sleep(10+20*t)
def measure(A,X,Y,M,pa,sd,keep=False):
    """slices counted from position angle pa (degrees east of north)"""
    sc=3600*np.sqrt(abs(np.linalg.det(M))); h=int(R/sc)+2; i,j=int(round(Y)),int(round(X))
    if i-h<0 or j-h<0 or i+h+1>A.shape[0] or j+h+1>A.shape[1]: return None
    s=A[i-h:i+h+1,j-h:j+h+1].astype(float); yy,xx=np.mgrid[-h:h+1,-h:h+1]; cy,cx=Y-i,X-j
    if np.isnan(s).any(): return dict(bad='nan')
    b0=np.median(s[np.hypot(yy-cy,xx-cx)*sc>12])
    for _ in range(8):
        w=(s-b0)*(np.hypot(yy-cy,xx-cx)*sc<1.6)
        if w.sum()<=0: return dict(bad='faint')
        cy,cx=(yy*w).sum()/w.sum(),(xx*w).sum()/w.sum()
    dy,dx=yy-cy,xx-cx; rr=np.hypot(dy,dx)*sc; g=(rr>12)&(rr<R)
    for _ in range(4): # sky: a tilted plane through the far ring, without its stars
        c=np.linalg.lstsq(np.c_[np.ones(g.sum()),dy[g],dx[g]],s[g],rcond=None)[0]; z=s-c[0]-c[1]*dy-c[2]*dx; sg=1.4826*np.median(abs(z[g])); sm=gaussian_filter(z,1.3); g=g&(abs(z)<3.5*sg)&(sm<3*sg/4.6)
        if g.sum()<800: return dict(bad='sky')
    tot=z[rr<3.5].sum(); 
    if tot<=0: return dict(bad='faint')
    xi,et=M[0,0]*dx+M[0,1]*dy,M[1,0]*dx+M[1,1]*dy; th=(np.degrees(np.arctan2(xi,et))-pa+5)%360; k=(th//10).astype(int)%SEG; S=[]
    for a,b in zip(EDG[:-1],EDG[1:]): u=(rr>=a)&(rr<b); S.append(np.bincount(k[u],z[u],SEG)/tot*100)
    m0=rr<14; q=np.round(rr[m0]/(2*sc)).astype(int); pr=np.array([np.median(z[m0][q==v]) if (q==v).any() else 0 for v in range(q.max()+1)]); res=np.zeros_like(z); res[m0]=z[m0]-pr[q]; ss=gaussian_filter(res,1.3); u=(rr>3.2)&(rr<9.5); ns=sg/4.6; v=np.argmax(np.where(u,ss,-9e9)); 
    fw=2.355*np.sqrt(max((np.clip(z,0,None)*(rr**2)*(rr<2)).sum()/np.clip(z,0,None)[rr<2].sum()/2,1e-6)); o=dict(tot=tot,sd=sg,S=np.array(S,np.float32),pk=float(ss.flat[v]/ns),pkr=float(rr.flat[v]),pkt=float(th.flat[v]-5),mx=float(s.max()),w=fw,X=j+cx,Y=i+cy,npx=[int(((rr>=a)&(rr<b)).sum()) for a,b in zip(EDG[:-1],EDG[1:])])
    o.update(covered(z,ss,ns,rr,k,yy,xx,cy,cx,h,tot))
    if keep: o['stamp']=(z/tot*1e4).astype(np.float32)
    return o
def covered(z,ss,ns,rr,k,yy,xx,cy,cx,h,tot):
    """ring 4-8 with separate lights and their mirror spots covered: light and pixels per slice"""
    core=rr>3.2; mk=binary_propagation((ss>4.5*ns)&core,mask=(ss>2*ns)&core); mk=binary_dilation(mk,iterations=2); Y,X=np.where(mk); y2,x2=np.round(2*(cy+h)-Y).astype(int),np.round(2*(cx+h)-X).astype(int); g=(y2>=0)&(x2>=0)&(y2<z.shape[0])&(x2<z.shape[1]); mm=mk.copy(); mm[y2[g],x2[g]]=True
    ring=(rr>=4)&(rr<8); u=ring&~mm; return dict(Sm=(np.bincount(k[u],z[u],SEG)/tot*100).astype(np.float32),Nm=np.bincount(k[u],minlength=SEG).astype(np.int16),cov=float((ring&mm).sum()/ring.sum()))
def picture(e,rows,H,m,REC,f):
    F=open(f,'rb'); H0=hdr(F); mj=float(EX[e]['mjd']); T=[]
    for i in range(len(rows)): d=directions(REC[int(H[i,1])],mj,H[i,2],H[i,3],H[i,6]); T.append(d)
    ra,de=H[:,2],H[:,3]; done=np.zeros(len(rows),bool); out=[]
    while True:
        h=hdr(F)
        if h is None: break
        pos=F.tell(); sz=h['NAXIS1']*h.get('NAXIS2',1)*abs(h['BITPIX'])//8+h.get('PCOUNT',0) if h.get('NAXIS',0)>=2 else 0; nxt=pos+(sz+2879)//2880*2880
        if 'ZNAXIS1' in h and 'CD1_1' in h:
            nx,ny=h['ZNAXIS1'],h['ZNAXIS2']; M=np.array([[h['CD1_1'],h['CD1_2']],[h['CD2_1'],h['CD2_2']]]); c=np.cos(np.radians(h['CRVAL2'])); p=np.linalg.solve(M,np.array([((ra-h['CRVAL1']+180)%360-180)*c,de-h['CRVAL2']])); near=[q for q in np.where(~done)[0] if -300<p[0,q]+h['CRPIX1']<nx+300 and -300<p[1,q]+h['CRPIX2']<ny+300]; J=[]
            for q in near:
                x,y,_=pixel(h,ra[q],de[q])
                if 70<x<nx-70 and 70<y<ny-70: J.append((q,x,y))
            if J:
                A=image(F,h,pos); bg=np.nanmedian(A[::7,::7]); sd=1.4826*np.nanmedian(abs(A[::7,::7]-bg)); B=np.nan_to_num(A,nan=bg)-bg; sm=gaussian_filter(B,1.6); pk=np.argwhere((sm==maximum_filter(sm,15))&(sm>8*sd/5.6)); sc=3600*np.sqrt(abs(np.linalg.det(M))); C=[]
                pkv=sm[pk[:,0],pk[:,1]]
                for q,x,y in J:
                    d=np.hypot(pk[:,1]-x,pk[:,0]-y)*sc
                    if not len(d) or d.min()>1.0: out.append(dict(row=int(rows[q]),bad='no source')); done[q]=True; continue
                    n=int(np.argmin(d)); a=measure(A,pk[n,1],pk[n,0],M,T[q]['anti'],sd,True)
                    if a is None: continue
                    done[q]=True; a.update(row=int(rows[q]),off=float(d[n]),ccd=h.get('CCDNUM'),**T[q]); st=[]
                    if 'bad' not in a:
                        for u in np.argsort(abs(np.log(np.maximum(pkv,1e-3)/pkv[n])))[:40]:
                            if u==n or np.hypot(*(pk[u]-pk[n]))*sc<20 or np.hypot(pk[:,1]-x,pk[:,0]-y)[u]*sc<20: continue
                            b=measure(A,pk[u,1],pk[u,0],M,T[q]['anti'],sd)
                            if b and 'bad' not in b and .4<b['tot']/a['tot']<2.5: st.append(b)
                            if len(st)>=12: break
                    a['stars']=st; out.append(a)
        F.seek(nxt)
    F.close(); return out
if __name__=='__main__':
    p0,pn,lim=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]); L=pickle.load(open('hits/tail_exp.pkl','rb')); Q=pickle.load(open('hits/tail_small.pkl','rb')); REC=Q['R']; t=time.time(); n=0
    for w,(e,rows) in list(enumerate(L))[p0::pn]:
        o=f'tail/{w:03d}.pkl'
        if os.path.exists(o): continue
        if time.time()-t>lim or shutil.disk_usage('F:/').free<75e9: break
        try:
            t0=time.time(); f=fetch(e); t1=time.time(); s=os.path.getsize(f)/1e6; HH=np.array([Q['H'][int(i)] for i in rows]); r=picture(e,rows,HH,None,REC,f); os.remove(f); pickle.dump(dict(e=e,ex=EX[e],r=r),open(o+'.tmp','wb')); os.replace(o+'.tmp',o); print(w,EX[e]['exposure'],'%.0f MB fetch %.0f s, measure %.0f s'%(s,t1-t0,time.time()-t1),len(rows),'asked',sum('bad' not in q for q in r),'measured',flush=True)
        except Exception as x: print('ERR',w,EX[e]['exposure'],repr(x)[:200],flush=True); time.sleep(5)
    print('DONE',flush=True)
