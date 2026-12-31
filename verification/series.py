"""Second route to the constants, counterexamples and file comparisons.
No floating point or Decimal logarithms. K = 10^95. Endpoints are rational."""
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
import csv,sys
K=10**95
class I:
    def __init__(self,a,b=None):
        self.l,self.h=F(a),F(b if b!=None else a)
        assert self.h>=self.l
    def __add__(self,x):
        x=box(x);return I(self.l+x.l,self.h+x.h)
    __radd__=__add__
    def __neg__(self):return I(-self.h,-self.l)
    def __sub__(self,x):return self+-box(x)
    def __rsub__(self,x):return box(x)+-self
    def __mul__(self,x):
        x=box(x);p=[a*b for a in (self.l,self.h) for b in (x.l,x.h)]
        return I(F(min(p)*K//1,K),F(-((-max(p))*K//1),K))
    __rmul__=__mul__
    def __truediv__(self,x):
        x=box(x);assert x.l>0
        return self*I(1/x.h,1/x.l)
    def __rtruediv__(self,x):return box(x)/self
    def sqrt(self):
        f=lambda x:isqrt(x*K*K//1)
        return I(F(f(self.l),K),F(f(self.h)+1,K))
    def overlap(self,l,h):
        assert self.l<=F(h) and self.h>=F(l) and F(l)<=F(h)
def box(x):return x if isinstance(x,I) else I(x)
def reduced(x):
    assert 1<=x<=2
    t=(x-1)/(x+1);t=box(t)*1
    term=t;s=I(0)
    for j in range(64):
        s+=term/(2*j+1)
        term*=t*t
    return 2*s+I(0,F(18,8*129*3**129))
L2=reduced(F(2))
@lru_cache(None)
def log(x):
    x=F(x);assert x>0
    k=x.numerator.bit_length()-x.denominator.bit_length()
    if x<F(2)**k:k-=1
    return reduced(x/(F(2)**k))+k*L2
def psi(x):return (1+x)*log(1+x)
def ent(x):return -x*log(x)-(1-x)*log(1-x)
def J(p,x,y):return ent(p*x+(1-p)*y)-p*ent(x)-(1-p)*ent(y)
def read(o,f):
    with (o/(f+'.tsv')).open() as z:
        yield from csv.DictReader(z,delimiter='\t')
def execute(o):
    p=F(187,200);data=[]
    def add(name,interval):
        assert interval.h-interval.l<F(1,10**52)
        data.append((name,interval.l*10**54//1,-(-interval.h*10**54//1)))
    def typ(n,j):return max(n[j],1/n[j])
    Vs={row['file']:int(row['mass_numerator']) for row in read(o,'register')}
    assert len(Vs)==20
    odds=[F(Vs['x0p'+str(i)],Vs['x7p'+str(i)]) for i in range(2)]
    D=max(typ(odds,j) for j in range(2))
    u,v=(7*x/(3+7*x) for x in odds)
    t=D/(1+D)
    I0=J(p,u,v);C=J(p,t,1-t)
    add('measured',I0);add('direct',C);add('gap',I0-C)
    fid=F('0.009420205382609829')
    assert (I0-C).l>fid-F('2e-21') and (I0-C).h<fid+F('2e-21')
    r=(1-v)/(D*(1-u));s1=(D-1)/(D*r-1);s0=r*s1
    bar=1/(p/s0+(1-p)/s1);before=p*bar/s0
    y=(D*r-1)/(D*D-1);x=D*y/r
    for key,val in [('prior',before),('Dfile',D),('s0',s0),('s1',s1),('accepted',bar)]:add(key,box(val))
    add('decision',J(before,s0,s1))
    add('accepted_per_draw',bar*I0)
    parent=J(before,s0,s1)+bar*I0
    add('parent',parent);add('direct_before',J(before,t,1-t))
    add('better',J(p,x,y)-C)
    add('uniform_control',J(F(1,2),u,v)-J(F(1,2),t,1-t))
    assert (J(p,x,y)-I0).l>F('2.23023e-8')
    g=J(p,F(10,11),F(2,7))-J(p,F(5,6),F(1,6));add('intro',g)
    assert F('.0019755')<g.l<g.h<F('.0019765')
    X=6*log(F(3,2));A=L2+X/2;q=A/(2*X)
    for key,w in [('X',X),('rho',X*q*q),('K',X*q*q*(1-q))]:
        row=next(r for r in read(o,'constants') if r['name']==key)
        w.overlap(row['lo'],row['hi']);add(key,w)
    for row in list(read(o,'rare'))[-2:]:
        k=int(row['k']);m=int(row['M'])-1
        t,z=(F(1,24),F(1,200)) if m==5 else (F(8,5),F(1,25))
        T=(k-t)/m;v=1+z;delta=t*z/k
        a=F(row['a_rational'])
        assert a==k/((k+1-1/v)*(1+delta))
        l=(m+1/v)/(k+m+1);lr=(1/v-l)/k;lo=(1-l)/k
        c=((k+1)*log(k+1)-psi(t)-m*psi(T))/(k+m+1)
        merge=psi(t+T)-psi(t)-psi(T)-c
        assert merge.l>0
        merge.overlap(row['margin_lo'],row['margin_hi'])
        # Exact difference after subtracting direct dual prices.
        tr=psi(t)+c
        h=F(k+1,k)*log(k+1)-tr/t
        gain=t/k*log(v)-l*delta*h+lr*z*tr-lr*(psi(t*v+delta)-psi(t))-m*lo*(psi(T+delta)-psi(T))
        h1=1+box(1-a).sqrt();limit=(1-a)*2*L2/(h1*h1)
        assert gain.l>limit.h
        gain.overlap(row['gap_lo'],row['gap_hi']);limit.overlap(row['branch_lo'],row['branch_hi'])
        add('rare'+str(m+1),gain);add('branch'+str(m+1),limit)
    (o/'series.tsv').write_bytes(('quantity\tlower_times_1e54\tupper_times_1e54\n'+''.join('%s\t%d\t%d\n'%r for r in data)).encode())
    print('Rational checks:',len(data))
if __name__=='__main__':execute(Path(sys.argv[1]))