import sys; sys.path.insert(0,'F:/Lopside/referee2'); from fold import W; from datetime import datetime,timedelta
g=lambda x:(datetime(2000,1,1,12)+timedelta(days=x+2460000-2451545)).strftime('%Y %b %d.')+'%02d'%int(((x+2460000+.5)%1)*100)
for k,v in W.items(): print(k,g(v[0][0]),'to',g(v[-1][1]),len(v))
