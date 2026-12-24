import sys,os,glob; MAXT=float(sys.argv[1]); PART,OF=int(sys.argv[2]),int(sys.argv[3]); sys.argv=['fair.py']; exec(open('F:/Lopside/ztf/fair.py',encoding='utf8').read().split("if __name__=='__main__':\n    SH=")[0])
RAW=False; t0=time.time(); fo=f'F:/Lopside/ztf/farm_{PART}.pkl'; R=pickle.load(open(fo,'rb')) if os.path.exists(fo) else {}; SH={}
def shp(s):
    if s not in SH: SH[s]=pickle.load(open(f'F:/Lopside/{s}.pkl','rb'))
    return SH
idle=0
while time.time()-t0<MAXT:
    L=sorted(int(os.path.basename(f)[:-4]) for f in glob.glob('F:/Lopside/ztf/all/*.npy') if time.time()-os.path.getmtime(f)>5); L=[u for u in L if u%OF==PART and u in W_ and u not in R]
    if not L: 
        idle+=1
        if idle>20: break
        time.sleep(15); continue
    idle=0
    for u in L:
        if time.time()-t0>MAXT: break
        try:
            RAW=False; o=one(u,shp(W_[u]['src'])); 
            if o is None or o[2]<5: R[u]=None; continue
            RAW=True; r=test(u,shp(W_[u]['src']),verb=False); r['zs']=tuple(float(v) for v in o); R[u]=r
        except Exception as e: R[u]=repr(e)[:90]
        if len(R)%20==0: pickle.dump(R,open(fo,'wb')); print(len(R),'%.0f s'%(time.time()-t0),flush=True)
pickle.dump(R,open(fo,'wb')); print('END',len(R))
