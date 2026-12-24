"""CAN ONE ROCK FOOL THE ATLAS TEST? Known truth (Eros, Ida, lumpy peanuts, two touching eggs, two eggs apart) in the place of asteroid N: same nights, directions and noise for TESS + ZTF and for ATLAS; same three fits; then the same mixing number.
null.py N truth truth ..   -> atlas/null_N.json"""
import sys,os,json,pickle,time,io,contextlib; NU=int(sys.argv[1]); TR=sys.argv[2:]; NF=f'F:/Lopside/atlas/null_{NU}.json'; RES=json.load(open(NF)) if os.path.exists(NF) else {}
g=open('F:/Lopside/atlas/grade.py',encoding='utf8').read().split("if __name__=='__main__':\n    LST")[0]; sys.argv=['x','90','1','0']; exec(g); s_=open('F:/Lopside/atlas/mix.py',encoding='utf8').read(); exec(s_[s_.index('def mix('):s_.index('for o in LST:')]); N=NU
nsA=load(N); body=g[g.index('def model('):g.index("; Y={}")]+"; tt=(t-2457200)/(jm-2457200); return t,S,O_,ph0,tt,X,ok\n"; exec(body.replace('def model(','def geo(')); tA,SA,OA,phA,ttA,XA,okA=geo(nsA,N); gr=json.load(open('F:/Lopside/atlas/grade0_1.json')).get(str(N)); sA=gr['s'] if gr else .11
KB=best(nsA); PT={k:nsA['OUT'][k] for k in('touch',KB)}; pts,mat,G=nsA['pts'],nsA['mat'],nsA['G']
sys.argv=['lumpy.py',str(N),','.join(str(x) for x in json.load(open('F:/Lopside/dist.json'))[str(N)]) if str(N) in json.load(open('F:/Lopside/dist.json')) else KB]; AS0=sys.argv[2]; exec(open('F:/Lopside/ztf/lumpy.py',encoding='utf8').read().split("os.environ['SCAN']='1'; R_=[]")[0]); os.environ['SCAN']='1'
def truth(NM,S,O,ph): # natural log of the light of the true body
    if NM in('eggs_touch','eggs_apart'):
        u,p,r=PT['touch' if NM=='eggs_touch' else KB]; k,a,el,sh=p; L=np.log(np.maximum(mat(S,O,ph,G)@r[1],1e-12)); return L+np.log(np.maximum(pts(ph-sh,S,O,k,a,el,30),1e-9)/np.maximum(pts(ph-sh,S,O,k,1e4,el,30),1e-9))
    c,s=np.cos(ph),np.sin(ph); B=lambda V:np.ascontiguousarray(np.c_[c*V[:,0]+s*V[:,1],-s*V[:,0]+c*V[:,1],V[:,2]]); R=shape(NM); ce,n=mesh(R); return np.log(np.maximum(light(R,ce,n,B(S),B(O),R.max()*1.001),1e-9))
def simly(ph0,S,O,w,blk,tt,X,ly):
    ph=ph0+2*np.pi*(v0[0]+v0[1]*tt); m=truth(NM,S,O,ph); g=np.random.default_rng(7); e=np.array([1/w[i]*max(1,np.sqrt((r0[blk==blk[i]]**2).mean())) for i in range(len(w))]); return m+g.normal(size=len(m))*e
for NM in TR:
    if NM in RES: continue
    t1=time.time(); ns0=dict(simly=simly,__name__='x'); sys.argv=['multi.py',str(N),'touch,'+AS0,*LC0]; buf=io.StringIO()
    with contextlib.redirect_stdout(buf): exec(src_.replace(mark,"ly=simly(ph0,S,O,w,blk,tt,X,ly); "+mark),ns0)
    o=ns0['out']; ap=min((k for k in o if k not in('one','touch')),key=lambda k:o[k][0]); LT=-2.5*np.log10(np.e)*truth(NM,SA,OA,phA+2*np.pi*(v0[0]+v0[1]*ttA)); red=LT+np.random.default_rng(11).normal(size=len(LT))*sA; M={}
    for k in('one','touch',ap):
        if k=='one': v,x,p=o['one'][0][:2],o['one'][1][1],None
        else: v,x,p=o[k][3][:2],o[k][2][1],o[k][1]
        ph=phA+2*np.pi*(v[0]+v[1]*ttA); Lm=-2.5*np.log10(np.maximum(mat(SA,OA,ph,G)@x,1e-12))
        if p is not None: kk,a,el,sh=p; Lm=Lm-2.5*np.log10(np.maximum(pts(ph-sh,SA,OA,kk,a,el,30),1e-9)/np.maximum(pts(ph-sh,SA,OA,kk,1e4,el,30),1e-9))
        M[k]=Lm
    E={k:resid((red-M[k])[okA],XA[okA]) for k in M}; sc=E[ap][1]; am=[float(np.minimum((E[k][0]/sc)**2,16).sum()) for k in('one','touch',ap)]; nt=np.floor(tA[okA]); r=dict(atl=am,one=mix((red-M['one'])[okA],(M[ap]-M['one'])[okA],XA[okA],nt),touch=mix((red-M['touch'])[okA],(M[ap]-M['touch'])[okA],XA[okA],nt),fit=[float(o['one'][1][0]),float(o['touch'][0]),float(o[ap][0])],n=len(ns0['ly'])); RES[NM]=r; json.dump(RES,open(NF,'w')); print(NU,'%-11s'%NM,'fit one %.0f touching %.0f apart %.0f of %d'%(*r['fit'],r['n']),'| ATLAS one %.0f touching %.0f apart %.0f'%tuple(r['atl']),'| against one %.2f +- %.2f, against touching %.2f +- %.2f'%(*r['one'],*r['touch']),'%.0f s'%(time.time()-t1),flush=True)
