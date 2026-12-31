"""Alternative compact proof by direct value rather than derivative.
Decimal context at 70 digits. Escape margin on comparisons 1e-32, secondary numerical check."""
from decimal import Decimal as D,getcontext,localcontext
from functools import lru_cache
import sys
from pathlib import Path
@lru_cache(None)
def log(x):return x.ln()
@lru_cache(None)
def exp(x):return x.exp()
def section(v1,v2,R,t0):
    global g,eps
    r=D(R)/100;th=D(t0)/100;g=D('.3369');eps=D('1e-32')
    y0=D('.62');mins=[D(1)]*3;cnt=0
    for i in range(v1*2,v2*2):
        l=D(i)/200;h=l+D('.005')
        u=l/(1-exp(-l));v=h/(1-exp(-h))
        N=(exp(h)-1)/u
        c=max(0,(v-1-g-log(v))/(exp(l)-1))
        def L(y):
            return max(((y+1/m)*log(y+1/m)+1-(1+g)/m)/y for m in [u,v])
        def mod(y):return min(y+th*(y-1-g)/x for x in [u,v])
        f=2+log(r)+g-r
        vals=[mod(f)-c-max(L(y0),L(2*y0)),mod(u+1+log(r/u)+g-r)-c-max(L(y0),L(N))]
        assert min(vals)>eps,(i,vals)
        mins[:2]=[min(x,y) for x,y in zip(mins,vals)]
        stack=[(D(0),v-D('.5'))]
        while stack:
            a,b=stack.pop();cnt+=1
            bot=r*exp(2*a)*(1-a/u)
            # Lower endpoint of y on the possibly shortened rising branch
            if a>u-D('.5'):bot=r*exp(2*a)*(1-b/u)
            top=r*exp(2*b)*(1-b/v)
            if bot>N+eps or top<y0-eps:continue
            y=max(y0,bot)
            cost=2*exp(-b)+(exp(-b)*(1-exp(-a)))/(v-a)+g-r
            low=mod(log(y)+cost)-L(y)-c
            # mod(A)-log y increases in log y for fixed A-log y, and L(y)-log y decreases.
            if low>eps:
                mins[2]=min(mins[2],low)
            else:
                assert b-a>D('1e-8'),(i,a,b,low)
                mid=(a+b)/2;stack.extend([(a,mid),(mid,b)])
    return [v1,v2,cnt,*mins]
def main(out):
    with localcontext(prec=70):
        rows=[section(*args) for args in [(160,200,47,20),(200,400,46,10),(400,600,43,10),(600,1000,41,10)]]
    for r in rows:print(r[:3],list(map(float,r[3:])))
    (out/'alternate.tsv').write_bytes(('lo100\thi100\tboxes\tcomplete\tendpoint\tinterior\n'+''.join('\t'.join(map(str,r))+'\n' for r in rows)).encode('ascii'))
if __name__=='__main__':main(Path(sys.argv[1]))