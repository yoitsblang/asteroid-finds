"""Gaia DR4 positions, one row per CCD, of the chosen small asteroids. Asynchronous jobs of 600 asteroids at the public Gaia archive, two at a time. Saved as numpy arrays gaia/kNN.npy"""
import sys,numpy as np,time,os,io,csv,concurrent.futures as cf; sys.path.insert(0,'F:/GaiaDR4/tools'); from getsso import job,wait,get
N=np.load(sys.argv[1])[:,0].astype(int); tag=sys.argv[2] if len(sys.argv)>2 else 'k'; Z=-4284967296
C='source_id,transit_id,epoch,ra,dec,ra_error_random,dec_error_random,ra_dec_correlation_random,ra_error_systematic,dec_error_systematic,ra_dec_correlation_systematic,position_angle_scan,x_gaia,y_gaia,z_gaia,vx_gaia,vy_gaia,vz_gaia,g_mag,phase_angle,al_orbit_residual,obs_rejected_by_fit,astrometric_outcome_ccd'.split(',')
def one(k):
    f=f'gaia/{tag}{k:03d}.npy'
    if os.path.exists(f): return
    L=N[k*600:(k+1)*600]
    for tr in range(3):
        try:
            t=time.time(); u=job('select '+','.join(C)+' from gaiadr4.sso_observation where source_id in ('+','.join(str(Z+10*int(n)) for n in L)+')'); p=wait(u)
            if p!='COMPLETED': raise RuntimeError(get(u+'/error').read().decode()[:200])
            x=get(u+'/results/result').read().decode(); break
        except Exception as e: print(k,tr,repr(e)[:200],flush=True); time.sleep(20)
    else: return
    r=csv.reader(io.StringIO(x)); h=next(r); assert h==C; b={'true':1.,'false':0.,'True':1.,'False':0.,'':np.nan}
    rows=[]; tid=[]
    for q in r: tid.append(int(q[1])); rows.append([(int(q[0])-Z)//10]+[b[v] if v in b else float(v) for v in q[2:]])
    np.save(f,np.array(rows)); np.save(f.replace('.npy','_t.npy'),np.array(tid)); print(k,len(L),'asteroids',len(rows),'rows %.0f s'%(time.time()-t),flush=True)
with cf.ThreadPoolExecutor(2) as p: list(p.map(one,range((len(N)-1)//600+1)))
print('DONE')
