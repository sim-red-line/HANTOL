"""Rational endpoints, integer roots, correctly rounded Decimal logarithms."""
from fractions import Fraction as F
from decimal import Decimal as D, localcontext, getcontext, ROUND_FLOOR, ROUND_CEILING
from math import isqrt
from pathlib import Path
import sys,csv
getcontext().prec=140
Q=10**108
def down(x):return F(x*Q//1,Q)
def up(x):return -down(-x)
def dec(x,sign=0):
    with localcontext(prec=132) as c:
        if sign:c.rounding=ROUND_FLOOR if sign<0 else ROUND_CEILING
        return D(x.numerator)/D(x.denominator)
def bracket(y):
    return y if isinstance(y,B) else B(y)
class B:
    def __init__(self,l,h=None):
        self.l=F(l);self.h=F(l if h is None else h)
        if self.l>self.h:raise ValueError("reversed")
    def __add__(self,x):
        x=bracket(x);return B(self.l+x.l,self.h+x.h)
    __radd__=__add__
    def __neg__(self):return B(-self.h,-self.l)
    def __sub__(self,x):return self+(-bracket(x))
    def __rsub__(self,x):return x+(-self)
    def __mul__(self,x):
        x=bracket(x);v=[a*b for a in (self.l,self.h) for b in (x.l,x.h)]
        return B(down(min(v)),up(max(v)))
    __rmul__=__mul__
    def __truediv__(self,x):
        x=bracket(x)
        if x.l<=0:raise ValueError("division requires positive interval")
        return self*B(1/x.h,1/x.l)
    def __rtruediv__(self,x):return bracket(x)/self
    def sqrt(self):
        l=isqrt(self.l*Q*Q//1);h=isqrt(self.h*Q*Q//1)
        return B(F(l,Q),F(h+1,Q))
    def ln(self):
        if self.l<=0:raise ValueError("log")
        return B(down(F(dec(self.l,-1).ln().next_minus())),up(F(dec(self.h,1).ln().next_plus())))
    def endpoints(self):
        return [str(dec(down(self.l),-1)),str(dec(up(self.h),1))]
    def mid(self):return float((self.l+self.h)/2)
def ln(x):return bracket(x).ln()
def phi(x):return x*ln(x)
def psi(x):return phi(1+x)
def table(out,name,columns,rows):
    with (out/(name+'.tsv')).open('w',encoding='ascii',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(columns.split()); w.writerows(rows)
X1=2*ln(2);X=6*ln(F(3,2));A=ln(2)+X/2;p=A/(2*X);rho=X*p*p
def solve(x,A,a):
    q=(A/x)/(1+(1-a*(A/x)).sqrt())
    return (1-a)*x*q*q
def branch(a,j):return solve(X1,X1,a) if j==1 else solve(X,A,a)
def crossing():
    lo=F(48,100);hi=F(49,100)
    for i in range(240):
        m=(lo+hi)/2;gap=branch(m,1)-branch(m,2)
        if gap.h<0:lo=m
        elif gap.l>0:hi=m
        else:raise AssertionError
    return B(lo,hi)
def rare(n,small=False):
    k=4**n;m=2**n;t=1+F(3,n);zeta=F(1,n*n);v=1+zeta;P=t*zeta/k
    if small==2:k=1024;m=32;t=F(8,5);zeta=F(1,25);v=1+zeta;P=t*zeta/k
    elif small:m=5;t=F(1,24);zeta=F(1,200);v=1+zeta;P=t*zeta/k
    T=(k-t)/m; u=F(k+1,k)*ln(k+1)
    C=(k*u-psi(t)-m*psi(T))/(k+m+1)
    margin=psi(t+T)-psi(t)-psi(T)-C
    assert margin.l>0 and T>=t
    la=(m+1/v)/(k+m+1); r=(1/v-la)/k;o=(1-la)/k
    assert r+m*o==la and r>0 and la+k*r==1/v and la+k*o==1
    S=k/(k+1-1/v);a=S/(1+P)
    assert (1-S/v)==(k+1)*(1-S)
    I=t/k*ln(v)+r*(u*t*v-psi(t*v+P))+m*o*(u*T-psi(T+P))
    # Redo with group posteriors.
    pr=t/k;po=T/k
    def col(l,ar,ac,ab,nc):
        base=pr*ar+po*(ac*nc+ab*(m-nc))
        return l*(pr*ar*ln(ar/base)+po*ac*nc*ln(ac/base)+po*ab*(m-nc)*ln(ab/base))
    I2=col(r,v*(k+1),1,1,0)+m*col(o,v,k+1,1,1)
    c2=col(F(1,k+m+1),F(1+k),F(1),F(1),0)+m*col(F(1,k+m+1),F(1),F(1+k),F(1),1)
    assert (I-I2).l<=0<=(I-I2).h and (C-c2).l<=0<=(C-c2).h
    gap=I-C; g1=branch(a,1);g2=branch(a,2)
    assert g1.l>g2.h and gap.l>0
    if n>=8:assert gap.l>g1.h
    ratio=gap/((1-a)*ln(1/(1-a)))
    return [n,k,m+1,str(a),*margin.endpoints(),*gap.endpoints(),*g1.endpoints(),*ratio.endpoints()]
def run(out):
    ac=crossing();b=1/X1;t=1/X;cost=b*(ln(b)+X1)+t*(ln(t)+A)-1-phi(b+t)
    assert cost.l>F(43,1000)
    const=[('X',X),('A',A),('p',p),('rho',rho),('K',rho*(1-p)),('K2',rho*(p-5*p*p/4)),('K3',rho*(5*p*p/4-7*p*p*p/4)),('ac',ac),('crossing_value',branch(ac,1)),('swap',cost),('half',branch(F(1,2),1))]
    for name,v in const: print(name,round(v.mid(),15))
    table(out,'constants','name lo hi',[[s,*v.endpoints()] for s,v in const])
    end=F(157,1000);q=2*p/(1+(1-2*p*end).sqrt());r=X*q*q
    assert r.h<F(2,5) and q.h<F(40536,100000) and (q*X).h<1
    assert (r*(1-end)).l>F(3369,10000) and (r*(1-end)-rho*F(9,10)).h<0
    assert (2-ln(3)-1/(3*r)-end*r).l>F(4,1000)
    assert (1+ln(rho)).l>F(183,10000)
    assert (2*(r/X1).sqrt()-end*r/X1-1).l>F(28,1000)
    assert (rho-ln(3)/3-1/B(216)).l>0
    # Elementary rational endpoint checks for the analytic tail, A+.
    def expneg(x):
        # geometric control for small nonnegative x using the exponential series
        assert 0<=x<1
        s=F(1);v=F(1)
        for j in range(1,66):v=v*x/j;s+=v
        return B(s,s+v*x/66/(1-x/67))
    a1=1/X1;a2=1/X;a3=1/(12*ln(F(4,3)))
    for y,h,js,limit in [(a1,F(2,5),[1,2],F(8,100)),(a2,F(3,50),[2,3],F(-27,1000))]:
        assert (rho*expneg(2*h)*(1-h/10)-y).l>0
        for j in js:
            c=F(2,5)*(expneg(h)*(h-1)+1)+(ln(j*y)-F(3369,10000)+1/(20*j*y))/j
            assert c.h<limit
    assert (a3*3).l>F(85,100) and (a3*3).h<F(115,100)
    for y in [F(85,100),F(115,100)]:
        assert (ln(y)+1/y).h<F(1015,1000)
    assert (ln(F(115,100))-F(3369,10000)+F(1,17)).h < -F(11,100)*F(115,100)
    for y in (a1,B(30)):
        assert ((rho/(2*y)).sqrt()-F(63,1000)-1/(10*y)).l>F(5,1000)
    assert (ln(F(6,5))+F(5,6)).h<F(1016,1000)
    assert (ln(F(855,1000))+F(1000,855)).h<F(1016,1000)
    # At ln D >= 4, D > 54.5; u - ln k decreases. Keep both Jensen terms.
    assert ln(F(109,2)).h<4
    assert (B(F(109,2))*ln(F(109,2))/F(107,2)-ln(F(107,2))-2-ln(F(149,1000))).h<0
    assert (F(154,1000)+(1+ln(F(11,10))+F(54,1000))/40).h<F(183,1000)
    targets=[]
    for num in [9000,9500,9900,9990,9999]:
        z=F(num,10000)*rho
        q=1-(1-2*p+z/X).sqrt()
        a=1-z/(X*q*q)
        assert 0<a.l<a.h<end and (branch(a,2)-z).l<=0<=(branch(a,2)-z).h
        targets.append([num,*z.endpoints(),*a.endpoints(),*(1/a).endpoints()])
        print(num,a.mid(),(1/a).mid())
    table(out,'targets','fraction_times_10000 gain_lo gain_hi a_lo a_hi cost_lo cost_hi',targets)
    rows=[]
    for n in [4,5,6,7,8,10,16,20,32,48,60,70]:
        x=rare(n);rows.append(x)
        print('rare',n,float(D(x[6])/D(x[8])),float(D(x[10])))
    rows.append(rare(40,True))
    rows.append(rare(5,2))
    table(out,'rare','n k M a_rational margin_lo margin_hi gap_lo gap_hi branch_lo branch_hi scaled_lo scaled_hi',rows)
if __name__=='__main__':run(Path(sys.argv[1]))