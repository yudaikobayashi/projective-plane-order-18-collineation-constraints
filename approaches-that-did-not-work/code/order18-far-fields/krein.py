from fractions import Fraction as F
import math
def chk(v,k,l,m):
    D=(l-m)**2+4*(k-m); s=math.isqrt(D); assert s*s==D
    r=F(l-m+s,2); t=F(l-m-s,2)
    f=F(-k*(t+1)*(k-t),( (k+r*t)*(r-t))); g=v-1-f
    K1=(r+1)*(k+r+2*r*t)-(k+r)*(t+1)**2
    K2=(t+1)*(k+t+2*r*t)-(k+t)*(r+1)**2
    absb = v<=f*(f+3)/2 and v<=g*(g+3)/2
    return dict(r=r,s=t,f=f,g=g,krein=(K1<=0,K2<=0,K1,K2),absolute=absb)
for p in ((27,10,1,5),(343,150,53,75),(1331,610,249,305),(6859,3258,1457,1629)): print(p,chk(*p))
