"""Independent sufficient statistics from raw terminal widths. Python standard library.
Usage: python condition.py <unpacked supplement> <new results directory>
All accepted/rejected feasibility and support comparisons are rational.
"""
from fractions import Fraction as F
from decimal import Decimal as D,getcontext
import struct,sys,hashlib
from math import prod
from pathlib import Path
from collections import Counter
getcontext().prec=96
def dec(x):return D(x.numerator)/D(x.denominator)
def info(V,p):
    joint=[[p*x for x in V[0]],[(1-p)*x for x in V[1]]]
    return sum(dec(u)*dec(x/sum(r)).ln() for t,cond in zip(joint,V) for u,x,r in zip(t,cond,zip(*joint)) if u)
def binary(b):return [b,1-b]
def table(a,b):return [binary(a),binary(b)]
def reference(K):return max(max(row)/min(row) for row in K)
def total(P,s):return [[si*x for x in row]+[1-si] for row,si in zip(P,s)]
def rr(d):return table(d/(1+d),1/(1+d))
def meets(T,d):return all(max(c)<=d*min(c) for c in zip(*T))
def run(inputs,out):
    out.mkdir(exist_ok=True,parents=True)
    res={}
    def put(k,v):
        res[k]=str(v if not isinstance(v,F) else dec(v))
    W=[[],[]];n=0
    for i in [0,1]:
        for x in range(10):
            root=inputs/'sample'
            raw=(root/('x%d.txt'%x)).read_bytes()
            src=(root/('x%dp%d.tol'%(x,i))).read_bytes()
            assert len(raw)==4851 and len(src)==2082
            assert src[8:40]==hashlib.sha256(raw).digest()
            assert src[-32:]==hashlib.sha256(src[:-32]).digest()
            log=(root/('x%dp%d.bin'%(x,i))).read_bytes()
            pos=0;byt=0;bits=0;v=[]
            for _ in range(53):
                md,flag,wm1,length,r=struct.unpack_from('<IIIII',log,pos)
                pos+=20+2*r;bits+=r;byt+=length
                v.append(1+wm1);n+=1
            assert len(log)==pos+bits//8 and byt==1603
            W[i].append(prod(v))
    put('windows',n)
    for row in W:assert len(set(row[:7]))==len(set(row[7:]))==1
    V=[[F(x,sum(row)) for x in row] for row in W]
    W0,W1=[F(sum(row),256**1603) for row in W]
    P=table(sum(V[0][:7]),sum(V[1][:7]))
    Df=reference(V)
    p=F(187,200)
    r=max(x/y for x,y in zip(P[1],P[0]))/Df
    rh=Df/max(x/y for x,y in zip(P[0],P[1]))
    assert 1<r<rh
    s1=(Df-1)/(Df*r-1);s=[r*s1,s1]
    sbar=1/(p/s[0]+(1-p)/s[1])
    p0=p*sbar/s[0]
    assert meets(total(V,s),Df)
    for k,v in [('Z0',W0),('Z1',W1),('D',Df),('r_min',r),('r_max',rh),('max_success',sbar),('pre_p',p0),('s0',s[0]),('s1',s[1])]:put(k,v)
    baseline=info(rr(Df),p)
    gap=info(V,p)-baseline
    assert abs(gap-D('.009420205382609829'))<D('2e-21')
    put('I',info(V,p));put('local',baseline);put('gap',gap)
    assert abs(info(P,p)-info(V,p))<D('1e-92')
    put('parent',info(total(V,s),p0));put('parent_minus_RR',info(total(V,s),p0)-info(rr(Df),p0))
    # Extreme binary channel with the same acceptance ratio and a free center.
    b=(Df*r-1)/(Df**2-1);a=Df*b/r
    Qmass=(Df*r-1)/((Df-1)*(1+r))
    K=table(a,b)
    assert r==(1+(Df-1)*Qmass)/(1+(Df-1)*(1-Qmass))
    assert a==Df*Qmass/(1+(Df-1)*Qmass)
    assert b==Qmass/(1+(Df-1)*(1-Qmass))
    assert meets(total(K,s),Df)
    assert K[0][0]/K[1][0]==Df/r and K[0][1]/K[1][1]==1/(Df*r)
    assert Qmass<F(7,10)
    obs=[x[0] for x in P]
    # The measured binary observation is a strictly noisy garbling of K.
    beta=(a*obs[1]-b*obs[0])/(a-b)
    alpha=beta+(obs[0]-obs[1])/(a-b)
    assert 0<beta<alpha<=1 and all(v[0]*alpha+v[1]*beta==z for v,z in zip(K,obs))
    assert beta==0 or alpha==1
    put('free_Q_group_mass',Qmass);put('free_gain',info(K,p)-baseline)
    put('improvement_at_equal_rate',info(K,p)-info(V,p));put('garbling_alpha',alpha);put('garbling_beta',beta)
    put('new_parent_minus_RR',info(total(K,s),p0)-info(rr(Df),p0))
    assert abs(info(total(K,s),p0)-info(rr(Df),p0))<D('1e-88')
    # Native row masses would not implement the reported channel as a private parent.
    assert not meets(total(P,[W0,W1]),Df)
    put('native_accepted_min_D',max(F(max(c),min(c)) for c in zip(*W)))
    put('native_acceptance_ratio',W0/W1)
    put('native_acceptance_if_prior_p',p*W0+(1-p)*W1)
    # Direct enumeration of the nonempty subsets; no orbit counts used.
    ctr=Counter()
    for subset in range(1,1<<10):
        J=[i for i in range(10) if (subset>>i)&1]
        VV=[[F(row[i],sum(row[j] for j in J)) for i in J] for row in W]
        d=reference(VV)
        val=info(VV,p)-info(rr(d),p)
        if d==1:assert abs(val)<D('1e-88');ctr['zero']+=1
        else:
            assert abs(val)>D('1e-25')
            ctr['positive' if val>0 else 'negative']+=1
    for k,v in ctr.items():put(k,v)
    assert sum(ctr.values())==1023
    (out/'files.tsv').write_text('item\tvalue\n'+''.join(k+'\t'+v+'\n' for k,v in res.items()),encoding='utf8')
    print('\n'.join(k+' '+v[:32]+(' E'+v.split('E')[-1] if 'E' in v else '') for k,v in res.items()))
if __name__=='__main__':
    if not __debug__: raise RuntimeError("Use Python without -O")
    run(*map(Path,sys.argv[1:3]))