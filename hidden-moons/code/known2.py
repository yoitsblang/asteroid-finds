"""all known doubles with a measured period: agreement by class (gap, left, period, separation)"""
import json,re,numpy as np
from circ import greatest
from blindp import PUB
L={}
for q in ('ps1_0.json','ps2_0.json','ps2_1.json'): L.update(json.load(open(q)))
P={k:v for k,v in PUB.items()}; P.update({int(k):p for k,p,e,s in json.load(open('v2.json'))}); jt={int(r[0]):r for r in np.load('jit.npy')}; T=1900; o=[]
for k,p in P.items():
    v=L.get(str(k)); 
    if not v or not v['L']: continue
    z=v['L']; left=(v['c0']-z[0][0])/(v['N']-12); gap=(z[0][0]-(z[1][0] if len(z)>1 else 0))/max(left,1); P1=z[0][1]; eq=abs(P1/p-1)<.01 or abs(1/P1-1/p)<1/T; a=greatest(v['D'],P1)/.0898; sep=a*jt[k][7]; o.append((k,p,P1,gap,left,sep,eq,z[0][4]))
A=[x for x in o if x[3]>12 and x[4]<1.5 and x[2]<10 and x[5]<60 and x[7]<1.2]; B=[x for x in o if x[3]>12 and x[2]>=10 and x[2]<150]
print('clear, short, unresolved:',len(A),'equal',sum(x[6] for x in A)); [print('  %d published %.4f mine %.4f gap %.0f left %.2f sep %.0f mas %s'%x[:7]) for x in A]; print('clear, long:',len(B),'equal',sum(x[6] for x in B)); [print('  %d published %.4f mine %.4f gap %.0f left %.2f sep %.0f mas %s'%x[:7]) for x in B]
M=[x for x in o if x[3]>12 and x not in A and x not in B]; print('other clear:'); [print('  %d published %.4f mine %.4f gap %.0f left %.2f sep %.0f mas %s'%x[:7]) for x in M]
