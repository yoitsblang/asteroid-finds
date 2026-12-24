import sys,os,glob; MAXT=float(sys.argv[1]); PART,OF=int(sys.argv[2]),int(sys.argv[3]); sys.argv=['fair.py']; exec(open('F:/Lopside/ztf/fair.py',encoding='utf8').read().split("if __name__=='__main__':\n    SH=")[0])
RAW=False; t0=time.time(); S1,H1,V=pickle.load(open('F:/Lopside/bigsh.pkl','rb')); SHB={'bigsh':(S1,H1)}
_old=elements.__globals__; src_=open('F:/Lopside/ztf/zs.py',encoding='utf8').read(); i=src_.index('def elements'); j=src_.index('W_={}'); exec(src_[i:j].replace('el.pkl','el_big.pkl')); OLD=set(W_); EL.update(elements(set(V)))
fo=f'F:/Lopside/ztf/farm_big{PART}.pkl'; R=pickle.load(open(fo,'rb')) if os.path.exists(fo) else {}; SH={}
def shp(s):
    if s not in SH: SH[s]=pickle.load(open(f'F:/Lopside/{s}.pkl','rb'))
    return SH
idle=0
while time.time()-t0<MAXT:
    L=sorted(int(os.path.basename(f)[:-4]) for f in glob.glob('F:/Lopside/ztf/all/*.npy') if time.time()-os.path.getmtime(f)>5); L=[u for u in L if u%OF==PART and u in V and u not in OLD and u in EL and u not in R]
    if not L: 
        idle+=1
        if idle>80: break
        time.sleep(15); continue
    idle=0; L.sort(key=lambda u:abs(np.log(spin(S1[(V[u][0][0],V[u][0][1])])['P']/32))); L=L[:150]
    for u in L:
        if time.time()-t0>MAXT: break
        try:
            best=None
            for a,m,rr in V[u][:4]:
                W_[u]=dict(u=u,model=m,src='bigsh',P=spin(S1[(a,m)])['P']); inv[u]=a; RAW=False; o=one(u,SHB)
                if o is None or o[2]<5: continue
                RAW=True; r=test(u,SHB,verb=False); r['zs']=tuple(float(v) for v in o); r['am']=(a,m)
                if best is None or min(r['C0'],r['C1'])<min(best['C0'],best['C1']): best=r
            R[u]=best
        except Exception as e: R[u]=repr(e)[:90]
        if len(R)%20==0: pickle.dump(R,open(fo,'wb')); print(len(R),'%.0f s'%(time.time()-t0),flush=True)
pickle.dump(R,open(fo,'wb')); print('END',len(R))
