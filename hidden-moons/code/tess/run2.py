import sys,json; src=open('run.py').read(); c=json.load(open('../catalog.json')); have=eval(src[src.index("W=[k for"):].split(';')[0][2:],dict(json=json,d={x['n']:x for x in json.load(open('F:/Moons/ps1_cv.json'))})) ; W=[z['number'] for z in sorted(c,key=lambda z:z['G']) if z['G']<18.6 and z['P']<14 and z['number'] not in have]; print(len(W),W)
json.dump(W,open('W2.json','w'))
