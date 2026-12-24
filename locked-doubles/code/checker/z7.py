"""job 2 convex routine with ONLY the slope sign corrected, and more rounds"""
import sys,inspect; sys.path[:0]=['F:/Lopside/referee','F:/Lopside/referee/tess']; import joint; from joint import *
src=inspect.getsource(joint.convexfit); a="f=1/(sc[j]*(np.exp(-sl*(d['al']-.3)) if d['al'] is not None else 1.))"; assert a in src
src=src.replace(a,"f=(np.exp(-sl*(d['al']-.3)) if d['al'] is not None else 1.)/sc[j]").replace('range(25)','range(80)').replace('def convexfit','def fixed'); exec(src)
import pickle
for n,ms in ((6916,(19667,19668)),(16941,(23621,23622))):
    _,edge,obl=CASES[n]
    for m in ms:
        sp,h,D=sets(n,m,edge,obl); o=convexfit(D,[0,1,2])[0]; c,x,G=fixed(D,[0,1,2]); rms=[float(np.sqrt(np.mean(((d['y']-d['cx'])/d['y'])**2)))*100 for d in D]; print(n,m,'as reported in job 2',np.round(o),'%.0f'%sum(o),'| sign corrected',np.round(c),'%.0f'%sum(c),'rms %',np.round(rms,1),'edge-on lowest model %.2f seen %.2f'%(D[0]['cx'].min(),D[0]['y'].min()),flush=True); np.savez(f'fx_{n}_{m}.npz',x=x,G=G,y=D[0]['y'],cx=D[0]['cx'],ph=D[0]['ph'])
