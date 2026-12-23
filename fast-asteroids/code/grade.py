"""Final grading of confirmed fast spinners and comparison with every published spin. -> fast_table.json"""
import sys,pickle,json; sys.path.insert(0,'F:/AsteroidPairs/fast'); from compare import *; import numpy as np
S2=pickle.load(open(F_+'s2_real.pkl','rb')); S3=pickle.load(open(F_+'s3_real.pkl','rb')); BF=json.load(open(F_+'bft_spin.json')); BP=json.load(open(F_+'bft.json')); FA=48/2.2; out=[]
import csv as _c; G4={}
from spins import gaia4; G4=gaia4()
for n,o in S2.items():
    if not o['conf'] or n not in S3: continue
    r=S3[n]; p=r['peaks']; f,S=p[0]; close=[x for x in p[1:] if S-x[1]<10]; lead=S-p[1][1]; bad=[]
    if S-r['very_slow'][1]<10: bad.append('slow drift as strong')
    if any(x[0]<FA for x in close): bad.append('an ordinary spin fits nearly as well')
    pp=r['pp']; four=r['humps'][.5]>15 and pp<.2
    if four: bad.append('small swing, may be 4 humps at twice the period')
    ls=r['leave_out_season']; g='A' if not bad and lead>=10 and pp>=.3 else 'B' if not bad else 'C'
    q=[x[0] for x in BF.get(str(n),[])]+[x[1] for x in D.get(n,[])]+([T[n][0]] if n in T else [])+[x[0] for x in F.get(str(n),[])]+([G4[n][0]] if n in G4 else []); R_=[rel(48/f,x) for x in q]; b=BP.get(str(n)) or [None]*6
    out.append(dict(n=n,name=b[0],fam=b[1],D=b[2],alb=b[3],tax=b[4],P=48/f,f=f,S=S,lead=lead,alt=[48/x[0] for x in close],pp=pp,H=o['H'],a=o['a'],noise=o['noise'],slow=o['slow'],good=o['good'],gp=o['gaia']['p'] if o['gaia'] else None,seas=list(ls),grade=g,why=bad,pub=[round(x,4) for x in q],rel=R_,known=any('same' in x for x in R_),anyfast=[x for x in q if x<2.2]))
out.sort(key=lambda d:d['P']); json.dump(out,open(F_+'fast_table.json','w'),default=float)
c=lambda k:sum(k(d) for d in out); print('confirmed',len(out),'A',c(lambda d:d['grade']=='A'),'B',c(lambda d:d['grade']=='B'),'C',c(lambda d:d['grade']=='C'),'| same spin published',c(lambda d:d['known']),'| any published spin',c(lambda d:bool(d['pub'])),'| published under 2.2 h',c(lambda d:bool(d['anyfast'])))
for d in out:
    if d['pub']: print(d['n'],d['grade'],'P %.4f'%d['P'],'S %.0f lead %.0f pp %.2f'%(d['S'],d['lead'],d['pp']),'published',list(zip(d['pub'],d['rel'])))
