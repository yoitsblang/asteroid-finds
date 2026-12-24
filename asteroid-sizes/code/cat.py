import io,contextlib,csv
with contextlib.redirect_stdout(io.StringIO()): from flat import *
from shape import n as nn,th as thh,S as Sv,sS as sv,D as Dt,al as alt,G as Gt,a as at,f2 as f2_
T8={}; tt=I(np.c_[np.clip(ba,.3,1),np.full(len(ba),.88),np.radians(ob)])
for p,t in zip(P,tt): T8[p[0]]=float(t)
rows=[]; Zd={int(z[0]):z for z in Z}
for i in range(len(nn)):
    k=int(nn[i]); 
    if not np.isfinite(Dt[i]) or not (12<=Dt[i]<1000): continue
    f=.823*T8[k] if k in T8 else (.815 if at[i]<3.6 else .74); mk_=thh[i]/Dt[i]; x=max(Sv[i],0)/f
    for _ in range(40): x=max(Sv[i],0)/f*(1+(x*mk_/110)**2) if x*mk_<90 else x
    e=sv[i]/f*(1+(Dt[i]*mk_/110)**2); et=np.hypot(e,.12*Dt[i]); hh=1/(1+(thh[i]/110)**2); z_=(Sv[i]/(f*hh)-Dt[i])/et; rows.append([k,S0[k][0],round(Dt[i],1),round(alt[i],3),S0[k][6] or '',round(Sv[i]/(f*hh),1),round(sv[i]/(f*hh),1),round(z_,2),'yes' if k in T8 else 'no',round(at[i],3),round(Gt[i],1),round(thh[i],1)])
r=np.array([x[7] for x in rows],float); th_=np.array([x[11] for x in rows]); ok=th_<60; belt_=np.array([x[9] for x in rows])<3.6; print(len(rows),'rows; pull scatter (belt, discs < 60 mas) %.2f, mean %.2f'%(1.4826*np.median(abs(r[ok&belt_]-np.median(r[ok&belt_]))),np.median(r[ok&belt_]))); print('beyond 3: %d low %d high; 3.5: %d low %d high; 4: %d low %d high of %d'%(*[(s*r[ok&belt_]>q_).sum() for q_ in (3,3.5,4) for s in (-1,1)],(ok&belt_).sum()))
csv.writer(open('sizes.csv','w',newline='')).writerows([['number','H','table_km','table_albedo','type','light_km','light_err_km','pull','shape_used','a_au','G','disc_mas']]+rows)
B=sorted([x for x,o in zip(rows,ok&belt_) if abs(x[7])>3.3],key=lambda x:x[7]); [print(*x) for x in B[:45]]; print('high'); [print(*x) for x in B[-12:] if x[7]>0]
