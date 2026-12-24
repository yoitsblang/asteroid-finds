"""limits of test C with the two watch-list objects allowed for, and the five known outer dark comets put into the belt"""
import json; src=open('limit.py',encoding='utf8').read().split("for A in (5e-14")[0]; exec(src)
P={}; K={'2001 ME1':2.54e-13,'1998 FR11':2.94e-13,'2005 UY6':6.35e-13,'2003 RM':2.10e-12,'2012 UR158':7.59e-12}
for A in (1e-13,2e-13,3e-13,5e-13,1e-12,2e-12,5e-12,1e-11): p=eff(A); P['%.0e'%A]=float(p.sum()); print('%.0e'%A,int(p.sum()),'%.0f%%'%(100*p.mean()),'1 in',format(int(p.sum()/6.3),','))
q={n:float(eff(A).sum()) for n,A in K.items()}; m=np.mean(list(q.values())); print({n:'%.0f%%'%(100*v/b.sum()) for n,v in q.items()},'mean %.0f%%'%(100*m/b.sum()),'1 in',format(int(m/6.3),',')); json.dump(dict(P=P,known=q,n=int(b.sum())),open('limit2.json','w'))
