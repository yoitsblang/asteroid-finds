"""every published size of each asteroid with its method, from SsODNet's datacloud; one request at a time"""
import urllib.request,json,time,numpy as np,os,sys
Z=np.load('S.npy'); D=np.where(np.isfinite(Z[:,13]),Z[:,13],0); al=Z[:,15]; pr=(al<.04)&(Z[:,12]<3.6); rng=np.random.default_rng(7); u=rng.permutation(len(Z)); import csv; R={int(r[0]):abs(float(r[1] or 0)) for r in list(csv.reader(open('F:/Yark/dr4spin.csv')))[1:]}; per=np.array([R.get(int(x),0) for x in Z[:,0]]); belt=Z[:,12]<3.6; slow=belt&(per>50); norm=belt&(per>5)&(per<20)&(u<len(Z)*.62); o=np.lexsort((u,D<30,~(slow|norm),~pr)); print('slow',slow.sum(),'normal',norm.sum()); L=[int(Z[i,0]) for i in o if D[i]>0]; f='cloud.json'; K=json.load(open(f)) if os.path.exists(f) else {}; t0=time.time(); bad=0; np.save('order.npy',np.array(L)); print('dark ones',pr.sum(),'all',len(L))
for n in L:
    if str(n) in K: continue
    t=time.time()
    try:
        r=urllib.request.Request('https://ssp.imcce.fr/webservices/ssodnet/api/datacloud.php?-name=%d&-resource=Diamalbedo&-mime=json'%n,headers={'User-Agent':'asteroid-research-script/1.0'}); d=json.loads(urllib.request.urlopen(r,timeout=12).read())
        q=[x for x in d['data'] if x['identity'].get('type')=='Asteroid' and str(x['identity'].get('number'))==str(n)][0]; K[str(n)]=[[x.get('diameter'),x.get('err_diameter_up'),x.get('method'),x.get('shortbib'),x.get('albedo')] for x in (q.get('datacloud') or {}).get('diamalbedo',[])]
    except Exception as e:
        bad+=1; print(n,repr(e)[:80],flush=True); time.sleep(2)
        if bad>25: break
    if len(K)%25==0: json.dump(K,open(f,'w')); print(len(K),'%.0f s'%(time.time()-t0),flush=True)
    time.sleep(max(0,.8-(time.time()-t)))
json.dump(K,open(f,'w')); print('DONE',len(K),bad)
