"""numbers and page texts of the extra-loss test"""
import json; X=json.load(open('F:/Lopside/atlas/extra.json')); q=lambda k:'%.2f +- %.2f'%tuple(X[k][:2]); N=dict(n=X['n'],ng=X['ng'],na=X['na'],a0=X['a0n'][:2],a1=X['a1n'][:2],g0=X['g0n'][:2],g1=X['g1n'][:2],k0=X['a0k'][:2],k1=X['a1k'][:2],no=X['a0('][:2]); json.dump(N,open('F:/Lopside/atlas/extra_num.json','w')); p='F:/Lopside/page_txt.json'; W=json.load(open(p,encoding='utf8'))
W['GAIA5']=f"""- **Gaia says the same.** {N['ng']} of them were also fitted without Gaia and frozen, then compared with what Gaia measured from 2014 to 2020. Same scale: {q('g0n')}.

![Extra light loss foretold by two bodies against the loss measured](forecast-test.png)

*The {N['n']} asteroids together. Across: how much darker than the best single body it should be if it is two bodies. Up: how much darker it was. Each grey dot is one measurement, the black dots are averages. On the blue line: one body. On the red line: two. Neither telescope was used in the fits shown here. (Dots near the middle, where both pictures say nearly the same, are left out.)*
"""
W['ATLAS']=f"""- **A telescope that knew nothing.** The fit alone had picked {N['n']} new asteroids. The five ATLAS telescopes measured them {N['na']:,} times, and none of that was used for the fits. Wherever two bodies and the best single body foretell a different brightness, ATLAS can decide. On a scale where 0 means one body and 1 means two, it says {q('a0n')}. Against two touching bodies: {q('a1n')}. The known pairs, measured the same way, give {q('a0k')}. And (54368), which the fit had thrown out, gives {q('a0(')}. For {N['n']-46} of the {N['n']} ATLAS did not agree well enough. Those are only on the \"possible\" list."""
json.dump(W,open(p,'w',encoding='utf8'),ensure_ascii=False); print(N)
