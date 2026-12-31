"""Integer interval verification for the compact range of Appendix A."""
from pathlib import Path
import sys,math
from functools import lru_cache
B=10**28
def up(n,d):return -(-n//d)
@lru_cache(None)
def ep(x):
    # enclose exp(x/B), using (1+x/n)^n and 1/(1-x/n)^n
    n=1<<42
    assert 0<=x<=21*B
    p=B+x//n;q=up(B*B*n,B*n-x)
    for i in range(42):p=p*p//B;q=up(q*q,B)
    return p,q
@lru_cache(None)
def log(x):
    assert x>0
    if x<B:
        return -log(up(B*B,x))[1],-log(B*B//x)[0]
    if x==B:return 0,0
    t=round(B*math.log(x/B));a=max(0,t-B//10**10);b=t+B//10**10
    assert ep(a)[1]<=x<=ep(b)[0]
    return a,b
P=3369*B//10000
def U(x,t):return x*t//(t-B)
def run(low,high,r0,theta0):
    r=r0*B//100; theta=theta0*B//100; a=62*B//100
    mins=[B*3]*3;nodes=kept=0
    for i in range(low,high):
        x=i*B//100;z=x+B//100
        lo,hi=ep(x)[0],ep(z)[1]
        u=U(x,ep(x)[1]);v=U(z,ep(z)[0])+1
        g=up(B*max(0,v-B-P-log(v)[0]),lo-B)
        N=up((hi-B)*B,u)
        def add(t):return theta*t//(u if t<0 else v)
        def cost(y):
            def aux(h):return up((y+h)*log(y+h)[1]+B*B-(B+P)*h,y)
            return max(aux(B*B//v),aux(up(B*B,u)))
        term=log(r)[0]-r
        d=2*B+term+P+add(B+term)-g-max(cost(a),cost(2*a))
        f=B+term+P+add(term+u-log(u)[1])-2*g
        assert d>0 and f>0,(i,d/B,f/B)
        mins[:2]=min(d,mins[0]),min(f,mins[1])
        def check(l,h):
            nonlocal nodes,kept
            nodes+=1
            assert 0<=l<=h<u
            lower=r*ep(2*l)[0]*(u-h)//(B*u)
            upper=up(r*ep(2*h)[1]*(v-l),B*v)
            if lower>N or upper<a:return
            y=max(a,lower)
            t=up(B**3,y*u)
            b=B*B//ep(h)[1]
            val=b+P-r-g+add(b-r+log(y)[0])-log(B+t)[1]
            if val>0:
                mins[2]=min(mins[2],val);kept+=1;return
            assert h-l>B//10**7,(i,l/B,h/B,val/B)
            mid=(l+h)//2
            check(l,mid);check(mid,h)
        check(0,v-B//2)
    assert kept
    return [low,high,r0,theta0,nodes,kept,*mins]
def main(d):
    h=U(16*B//10,ep(16*B//10)[0])+1
    assert h-B-log(h)[0]<P
    rows=[]
    for arg in [(160,200,47,20),(200,400,46,10),(400,600,43,10),(600,1000,41,10)]:
        row=run(*arg);rows.append(row);print(row[:6],[x/B for x in row[6:]],flush=True)
    (d/'compact.tsv').write_bytes(('lo100\thi100\tr100\ttheta100\tnodes\taccepted\tgroup_1e28\tend_1e28\tderiv_1e28\n'+''.join('\t'.join(map(str,row))+'\n' for row in rows)).encode())
if __name__=='__main__':main(Path(sys.argv[1]))
