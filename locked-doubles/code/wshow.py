import pickle,glob,re,json,csv,numpy as np
L=[]
for f in glob.glob('F:/Lopside/wide/*.pkl'): L+=pickle.load(open(f,'rb'))
J=re.sub(r'<[^>]+>',' ',open('F:/Moons/lit/jo.html',encoding='utf8',errors='replace').read()); known={int(x) for x in re.findall(r'\((\d+)\)',J)}
by={}
for l in L: by.setdefault(l['u'],[]).append(l)
W=[l for l in L if l['better']==0]; print('models',len(L),'asteroids',len(by),'models best of 401:',sum(l['better'] is not None for l in L),'chance %.0f'%(len(L)/401)); tr=np.mean([l['tried'] for l in L if l['better'] is not None]); print('RULE C: models',len(W),'asteroids',len({l['u'] for l in W}),'| tried about %d rates, chance %.2f models'%(tr,len(L)/tr)); el=[l for l in W if l['ax'][0]/l['ax'][1]>1.15]; a=np.array([l['ang'] for l in el]); print('angle to long axis: mean %.1f +- %.1f, within 30 deg %d of %d, within 15 deg %d'%(a.mean(),26/np.sqrt(len(a)),(a<30).sum(),len(a),(a<15).sum()))
best={}
for l in W:
    if l['u'] not in best or l['c2']>best[l['u']]['c2']: best[l['u']]=l
B=sorted(best.values(),key=lambda l:-l['c2']); print('known doubles among them:',[l['u'] for l in B if l['u'] in known])
for l in B:
    o=[k for k in by[l['u']] if k['model']!=l['model']]; print('%6d%s D %3.0f P %8.3f | %5.1f second best rate %5.1f | offset %4.1f +- %3.1f %% %.2f km | axis %2.0f | pole %3.0f %3.0f | other models: %s'%(l['u'],'K' if l['u'] in known else ' ',l['D'],l['P'],l['c2'],l['blind'],100*np.hypot(l['x'],l['y']),100*np.sqrt((l['cov'][0]+l['cov'][2])/2),np.hypot(l['x'],l['y'])*l['D']/2,l['ang'],l['lam'],l['bet'],'; '.join('%.0f %.0f: %.1f'%(k['lam'],k['bet'],k['c2']) for k in o)))
pickle.dump(B,open('F:/Lopside/ruleC.pkl','wb'))
