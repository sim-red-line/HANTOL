"""Numerical experiments. Not used to certify theorems."""
from math import log,log1p,sqrt
import itertools as it, sys
from pathlib import Path
from decimal import Decimal as D,getcontext
from certify import table
getcontext().prec=515; getcontext().Emax=9999999; getcontext().Emin=-9999999
X=6*D('1.5').ln(); p0=(D(2).ln()+X/2)/(2*X)
getcontext().prec=75
def solve(a,j):
    z=X if j==2 else 2*D(2).ln()
    v=D(j).ln()+z/j;q=(v/z)/(1+(1-a*v/z).sqrt())
    return z*q*q*(1-a)
def high(a):
    def score(x,j,A,B):
        return ((x-j)*B+(j+1-x)*A)/x/(x-a)
    best=D(0);bestj=0
    g=(D(5).sqrt()-1)/2
    for j in range(1,12):
        l=D(j);r=l+1;A=l*l.ln();B=r*r.ln()
        for _ in range(214):
            a1=l+(r-l)*(1-g);a2=l+(r-l)*g
            if score(a1,j,A,B)<score(a2,j,A,B):l=a1
            else:r=a2
        w=score((l+r)/2,j,A,B)
        if w>best:best=w; bestj=j
    val=(1-a)*best;ans=max(solve(a,j) for j in [1,2])
    assert abs(val-ans)<D('1e-61')
    return [a,bestj,val,ans,abs(val-ans)]
def growth(bits,mode):
    # Scale M away. O(1/M) terms dropped, including integer rounding. Numerical only.
    getcontext().prec=max(75,2*len(str(bits))+45)
    M=D(1);l=D(bits)*D(2).ln()
    a={'zero':D(0),'fixed':D('.1'),'moving':1/l.sqrt()}[mode]
    q=2*p0/(1+(1-2*p0*a).sqrt());p=(1-a)*q/(1-a*q);R=p*X*q
    Y=l/(a+1/l); h=(M/Y)//1 if bits<=200 else M/Y
    m=M-h;N=m*(1-(1-p)*Y.ln()/l)/(p*X)
    u=l
    for _ in range(50):
        k=N*u;u=l+k.ln()
    k=N*u;D0=D('1e140')
    dH=a+1/l;dL=(1-(1-p)*dH)/p
    T=(k+M)/(m/dL+h/dH)
    assert dH>a
    W=u/T;I=u-u.ln();L=0;A=0
    tH=k*(1-p)/h;tL=k*p/m
    C0=u-u.ln()-(1-p)*(tH/u).ln()-10
    def psi(x):return (1+x)*(1+x).ln()
    def price(j):return (psi(j*tL)+C0)/(j*tL)
    j=min(range(1,8),key=price)
    assert j<7
    for mass,n,d in [(p,m,dL),(1-p,h,dH)]:
        Z=T/d; w=u/Z;Q=(Z-1)/k;den=W/u+N*mass*w/n
        I+=mass*(w.ln()-w)-n*Q*den*den.ln()
        A+=n*Q
    assert abs(A-1)<D("1e-62")
    du=u-p*price(j)-(1-p)*psi(tH)/tH
    assert du>C0
    gap=I-du
    predicted=(1-a)*(1-p)*R*Y.ln()/l
    ratio=(solve(a,2)-gap)/predicted
    assert ratio>0
    getcontext().prec=75
    return [bits,mode,a,j,gap,predicted,ratio]
def stress(out):
    import numpy as np
    from scipy.optimize import linprog
    rng=np.random.default_rng(380014)
    outrows=[]
    def matrices(m,k):
        return 1.+k*np.array(list(it.product([0,1],repeat=m)),dtype=float).T
    def cols(A,p):return (p @ (A*np.log(A)))-(p@A)*np.log(p@A)
    def pdlp(A,b,c):
        sol=linprog(-c,A_eq=A,b_eq=b,method="highs-ds")
        dual=linprog(b,A_ub=-A.T,b_ub=-c,bounds=(None,None),method="highs-ipm")
        assert sol.success and dual.success
        diff=abs(-sol.fun-dual.fun)
        assert diff<2e-7 and abs(A@sol.x-b).max()<2e-7
        return -sol.fun,diff
    def trial(gap,p,k,s,C):
        v=s.max()/s;P=p@(v-1);eta=1-1/v.max()
        bar=1/(p@(1/s));u=(1+1/k)*log1p(k)
        upper=min((u-C+4)*P,(log1p(C)+6)*P+eta*C/k,12*P+100*eta*C/k)
        assert gap<=upper+2e-7 and gap<.374709
        if bar<=.157:assert gap<=float(solve(D(str(bar)),2))+1e-7
        return bar,upper-gap
    for m in (2,3):
        vals=[]
        for k in [1,3,7,15,31]:
            A=matrices(m,k)
            for x in it.product(range(1,6),repeat=m):
                if sum(x)!=6:continue
                p=np.array(x)/6;C,dif=pdlp(A,np.ones(m),cols(A,p))
                for h in [1,2,3,4]:
                    for ids in it.combinations_with_replacement(range(A.shape[1]),h):
                        H=A[:,ids];s=H.sum(axis=1)
                        scale=k/((k+1)*s.max()-s.min());s=s*scale
                        P=H*scale/s[:,None]
                        gap=cols(P,p).sum()-C
                        bar,resid=trial(gap,p,k,s,C)
                        vals.append([gap,bar,resid,dif])
        x=max(vals,key=lambda z:z[0])
        row=['grid',m,len(vals),x[0],x[1],min(v[2] for v in vals),max(v[3] for v in vals)]
        print(row);outrows.append(row)
    for m in range(2,8):
        vals=[]
        for z in range(75):
            k=float(rng.choice([.2,2.,20.,50.,200.]))
            A=matrices(m,k);p=rng.dirichlet(np.ones(m)*1.4)
            C,dif=pdlp(A,np.ones(m),cols(A,p))
            h=A[:,rng.integers(A.shape[1],size=12)]@rng.dirichlet(np.ones(12)*.7)
            s=h*k/((k+1)*h.max()-h.min())
            I,dif2=pdlp(A,s,cols(A/s[:,None],p))
            bar,resid=trial(I-C,p,k,s,C)
            vals.append([I-C,bar,resid,max(dif,dif2)])
        x=max(vals,key=lambda z:z[0])
        row=['lp',m,len(vals),x[0],x[1],min(v[2] for v in vals),max(v[3] for v in vals)]
        print(row);outrows.append(row)
    table(out,'lp','method M count max_gap a_at_max min_residual max_primal_dual_difference',outrows)
    # Jensen remainder and scalar integer majorant with arbitrary masses and random rounding
    ml=ms=1.
    def phi(x):return x*log(x) if x>0 else 0.
    for l in range(2500):
        a=float(rng.uniform(0,1));m=1+l%5;d=rng.uniform(a,7,m);y=np.exp(rng.uniform(-6,4,m))
        r=max(float(solve(D(str(a)),j))/(1-a) for j in [1,2])
        f=np.floor(d); b=d-f
        value=0
        for pattern in it.product([0,1],repeat=m):
            x=np.array(pattern)
            value+=phi(y@(f+x))*np.prod(np.where(x,b,1-b))
        z=np.array([(1-b0)*phi(f0)+b0*phi(f0+1) for f0,b0 in zip(f,b)])
        ml=min(ml,phi(y@d)+y@(z-d*np.log(d))-value)
        ms=min(ms,float(min(r*(d-a)-z/d)))
    assert min(ml,ms)>-1e-8
    print("rounding",ml,ms)
    table(out,'rounding','cases min_logsum min_slope',[[2500,ml,ms]])
def run(out):
    rows=[high(a) for a in [D(i)/40 for i in range(40)]+[D(x) for x in ['.4806836283220','.4806836283221','.9999','.999999']]]
    table(out,'stationary','a j numerical formula abs_error',rows);print('max golden error',max(t[-1] for t in rows))
    rows=[growth(b,s) for b in [512,4096,65536,1048576,16777216,10**12,10**24,10**48,10**96,10**192] for s in ['zero','fixed','moving']]
    table(out,'growth','log2M mode a j dual_gap_lower predicted_deficit deficit_ratio',rows)
    for t in rows:print(t[0],t[1],round(float(t[-1]),7))
    stress(out)
if __name__=='__main__':run(Path(sys.argv[1]))