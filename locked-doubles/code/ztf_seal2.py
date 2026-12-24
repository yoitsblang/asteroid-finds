"""foretell the drops from the axis-free fit to all telescopes: seal2.py startJD endJD N N N ..."""
import sys,os,json; A0=sys.argv[:]; j0,j1=float(A0[1]),float(A0[2]); NL=[int(x) for x in A0[3:]]
exec(open('F:/Lopside/sheet.py',encoding='utf8').read().split("P=[]\n")[0].replace("out=sys.argv[1]; NN=[int(x) for x in sys.argv[2].split(',')]; ",""))
import datetime,csv; np0=np
ut=lambda x:(datetime.datetime(2000,1,1,12)+datetime.timedelta(days=float(x)-2451545)).strftime('%Y-%m-%d %H:%M')
for N in NL:
    ns=load(N); sp,M_,z=ns['sp'],ns['M_'],ns['z']; E2Q,earth,kep,EL,pts,mat=[ns[k] for k in('E2Q','earth','kep','EL','pts','mat')]; jm=z['jd'].max()
    def geom(t):
        ea=earth(t); s=kep(EL[N],t); d=np.linalg.norm(s-ea,axis=1); s=kep(EL[N],t-d*.0057755); e=s-ea; r_=np.linalg.norm(s,axis=1); d=np.linalg.norm(e,axis=1); el_=np.degrees(np.arccos(np.clip((-(ea)*e).sum(1)/np.linalg.norm(ea,axis=1)/d,-1,1))); s,e=s@E2Q.T,e@E2Q.T; return (-s/r_[:,None])@M_,(-e/d[:,None])@M_,d,r_,el_
    ang=lambda T,D:np.radians(sp['phi0'])+2*np.pi*(T-D*.0057755-sp['jd0'])/(sp['P']/24); ta=z['jd']; Sa,Oa,da,*_=geom(ta); off=np.degrees(np.angle(np.exp(1j*(z['ang']-ang(ta,da))))); chk=(np.degrees(np.arccos(np.clip((Oa*z['OO']).sum(1),-1,1))).max(),off.min(),off.max())
    t=np.arange(j0,j1,10/1440); So,Oo,d,rr,elo=geom(t); OUT=ns['OUT']; b0=best(ns); mids={}
    for key in [k for k in OUT if k not in('one','touch')]:
        u,p,r=OUT[key]; R=ns['Rm'](u[2:4]); s_,o_=So@R,Oo@R; ph=ang(t,d)+2*np.pi*(u[0]+u[1]*(t-2457200)/(jm-2457200)); k,a,el,sh=p; L=-2.5*np.log10(np.maximum(pts(ph-sh,s_,o_,k,a,el,30),1e-9)/np.maximum(pts(ph-sh,s_,o_,k,1e4,el,30),1e-9)); tot=-2.5*np.log10(mat(s_,o_,ph,ns['G'])@r[1])+L
        i=np.where(L>.03)[0]; G_=[h for h in np.split(i,np.where(np.diff(i)>3)[0]+1) if len(h)>2]; Q=[]
        for h in G_:
            w=L[h]; j=slice(max(0,h[0]-int(sp['P']*2)),h[-1]+int(sp['P']*2)); Q.append((N,(t[h]*w).sum()/w.sum(),t[h[0]],t[h[-1]],float(w.max()),float(tot[h].max()-tot[j].min()),float(np.degrees(np.arcsin(o_[h[0],2]))),float(elo[h[0]])))
        mids[key]=Q
    B=mids[b0]; dt=[abs(q[1]-min((x[1] for x in mids[k]),key=lambda v:abs(v-q[1])))*1440 for k in mids if k!=b0 and mids[k] for q in B]
    print(N,'P %.4f'%sp['P'],'check of directions %.3f, angles %.3f to %.3f deg'%chk,'| best',b0,'ratio %.2f'%OUT[b0][1][0],len(B),'drops; middle moves by up to %.0f min between the distances (median %.0f)'%(max(dt or [0]),np.median(dt or [0])),flush=True); [print('  ',ut(q[1]),'from',ut(q[2])[11:],'to',ut(q[3])[11:],'extra loss %.2f, whole drop %.2f mag, %.1f off edge, %.0f from Sun'%q[4:]) for q in B[:3]+B[-1:]]
    with open(f'F:/Lopside/seal_{N}.csv','w',newline='') as f:
        c=csv.writer(f); c.writerow('number,middle_UT,start_UT,end_UT,extra_loss_mag,whole_drop_mag,degrees_off_edge,degrees_from_Sun'.split(',')); [c.writerow([N,ut(q[1]),ut(q[2]),ut(q[3]),round(q[4],2),round(q[5],2),round(q[6],1),round(q[7])]) for q in B]
