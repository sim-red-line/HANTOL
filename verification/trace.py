"""Independent inclusive-register arithmetic test; no import from the manuscript.
Run on the unmodified 'sample' folder. Alternative traces exist only in memory.
"""
from pathlib import Path
from math import prod,comb,factorial
import struct,sys,hashlib
from decimal import Decimal as D,getcontext
from fractions import Fraction as F
from collections import Counter,defaultdict
if not __debug__: raise RuntimeError("Enable assertions")
getcontext().prec=83
directory=Path(sys.argv[1]);out=Path(sys.argv[2])
def save(fn,rows):
    (out/fn).write_bytes(('\n'.join('\t'.join(map(str,r)) for r in rows)+'\n').encode())
def dec(x):return D(x.numerator)/D(x.denominator)
def h(t):
    t=dec(t)
    return -t*t.ln()-(1-t)*(1-t).ln()
def J(a,b,p=F(187,200)):return h(p*a+(1-p)*b)-dec(p)*h(a)-dec(1-p)*h(b)
def comp(v,a,b):
    r=max(*v,1/v[0],1/v[1])
    j,k=(a*x/(b+a*x) for x in v)
    return [dec(r),J(j,k),J(r/(1+r),1/(1+r)),J(j,k)-J(r/(1+r),1/(1+r)),
            int(max(j/k,k/j,(1-j)/(1-k),(1-k)/(1-j))<=r)]
mask=2**32-1
def run(ts,packet,y,change=0):
    lo=0;hi=mask;r=4;src=bytearray();c=0
    val=int.from_bytes(packet[:4],'big')
    for idx,t in enumerate(ts,1):
        if change and idx==len(ts): t=change
        assert 0<t<65536 and lo<=val<=hi
        cut=lo+(((hi-lo)*t)>>16)
        assert lo<=cut<hi
        bit=int(val<=cut)
        c=2*c+bit
        if idx%8==0:src.append(c);c=0
        if bit:hi=cut
        else:lo=cut+1
        while (lo^hi)<1<<24:
            assert lo>>24==packet[r-4]
            lo=(lo<<8)&mask;hi=((hi<<8)&mask)+255
            val=((val<<8)&mask)+packet[r];r+=1
    assert len(ts)==8*len(y) and bytes(src)==y
    assert r==len(packet) and lo==val and packet[-4:]==lo.to_bytes(4,'big')
    return hi-lo+1
rows=[('file','raw','size','windows','normalizations','mass_numerator','mass_denominator_pow256','distinct_packet_sizes')]
T={};C=Counter();sched=set();attributes=set();freq=defaultdict(Counter)
for i in range(2):
    for x in range(10):
        name=f'x{x}p{i}';raw=(directory/f'x{x}.txt').read_bytes()
        file=(directory/(name+'.tol')).read_bytes()
        trace=(directory/(name+'.bin')).read_bytes()
        assert hashlib.sha256(file[:-32]).digest()==file[-32:] and hashlib.sha256(raw).digest()==file[8:40]
        data=bytes.fromhex('000100000000f42501780a')+raw.replace(b'x',b'A')+b'\0'
        assert trace.endswith(data)
        pos=0;ptr=186;idx=0;total=0;W=1;s0=[];s1=[]
        for z in range(53):
            m,f,last,n,r=struct.unpack_from('<5I',trace,pos);pos+=20
            ts=struct.unpack_from(f'<{r}H',trace,pos);pos+=r*2
            if z!=1:
                t,l,a,b=file[ptr:ptr+4];ptr+=4
                assert t==18 and a==(11 if z==0 else 0)
                end=ptr+b
                s0.append((l,a));s1.append((l,a,b))
            assert file[ptr]==m==(15 if z else 0) and r%8==0
            pkt=file[ptr+1:ptr+1+n];ptr+=1+n;total+=n
            if z:assert ptr==end
            y=data[idx:idx+r//8];idx+=len(y)
            w=run(ts,pkt,y);assert w==last+1
            if 2<=z<=51:
                assert (ts,pkt,w)==T.setdefault((i,y),(ts,pkt,w))
                freq[i,x][y]+=1
            W*=w
        sched.add(tuple(s0));attributes.add(tuple(s1))
        assert idx==len(data) and pos==len(trace)-len(data) and ptr==2050 and total==1603 and len(file)==2082
        assert W==C.setdefault((i,x//7),W)
        rows.append([name,len(raw),len(file),53,total-212,W,total,len(set(s1))])
assert len(sched)==1 and len(C)==4
save('register.tsv',rows)
v=[F(C[i,0],C[i,1]) for i in range(2)]
score=comp(v,7,3)
print('D,I,Cloc,gap,already_local',score,'different header-size layouts',len(attributes))
assert abs(score[3]-D('0.009420205382609829'))<D('2e-21')
sub=[('first','second','multiplicity','D','I','local','gap','already_local')]
cnt=Counter()
for a in range(8):
    for b in range(4):
        if a+b==0:continue
        n=comb(7,a)*comb(3,b)
        w=comp(v,a,b) if a*b else [1,0,0,0,1]
        sub.append([a,b,n,*w])
        cnt['positive' if w[3]>0 else 'negative' if w[3]<0 else 'zero']+=n
        if a==b:assert w[-1] and w[3]<0
print('subsets',cnt,'3+3',comp(v,3,3))
assert sum(cnt.values())==1023
save('subsets.tsv',sub)
# Counterfactual free, causal, integer predictions. The terminal-bit change
# depends on the program, block length and all PREVIOUS bits in the block.
# No original data or prediction file is ever modified.
keys=sorted(T)
assert len(keys)==20
other=[('row','type','nbytes','delta_count','last_t','test_t','old_width','new_width','D','I','local','gap','already_local')]
for q,(i,y) in enumerate(keys):
    ts,pkt,old=T[i,y]
    if y[-1]%2!=1:continue
    assert all(a!=i or b==y or len(b)!=len(y) or b[:-1]!=y[:-1] or b[-1]//2!=y[-1]//2 for a,b in T)
    d=freq[i,0][y]-freq[i,7][y]
    for x in range(10):assert freq[i,x][y]==freq[i,0 if x<7 else 7][y]
    l=1;r=ts[-1]
    while l<r:
        z=(l+r)//2
        try:nw=run(ts,pkt,y,z)
        except (AssertionError,IndexError):l=z+1
        else:r=z
    nw=run(ts,pkt,y,l)
    alt=v.copy();alt[i]*=F(nw,old)**d
    other.append([i,q,len(y),d,ts[-1],l,old,nw,*comp(alt,7,3)])
    for x in range(10):
        if freq[i,x][y]:assert nw==run(ts,pkt,y,l)
save('alternative.tsv',other)
print('number alternatives, negative',len(other)-1,sum(r[-2]<0 for r in other[1:]))
for r in other[1:]:
    if r[-2]<0: print('one example',r);break
for i in [0,1]:
    assert all(freq[i,x]==freq[i,0 if x<7 else 7] for x in range(10))
    c0,c1=freq[i,0],freq[i,7]
    print('multiset difference',sorted((len(y),c0[y],c1[y]) for a,y in keys if a==i))
    # identical number of slots per length, so the multinomial prefactors cancel
    ratio=F(prod(factorial(n) for n in c1.values()),prod(factorial(n) for n in c0.values()))
    print('permutation ratio and comparison (conditional extrapolation only)',ratio,*comp(v,ratio,1)[3:])
# Optimal acceptance in an LDP parent at fixed CONDITIONAL prior.
a,b=[7*o/(7*o+3) for o in v];p=F(187,200);bound=max(v[0],1/v[1])
lower=(1-b)/(1-a)/bound;upper=bound*b/a
assert lower>1 and upper>=lower
s1=(bound-1)/(bound*lower-1);s0=lower*s1
st=1/(p/s0+(1-p)/s1);p0=st*p/s0
for x,y in [(s0*a,s1*b),(s0*(1-a),s1*(1-b)),(1-s0,1-s1)]:
    assert x<=bound*y and y<=bound*x
r=['r_min','r_max','s0','s1','accept_max','prior0','I_all','Clocal_prior0','accepted_contribution']
allinformation=J(s0,s1,p0)+dec(st)*score[1]
values=[*map(dec,[lower,upper,s0,s1,st,p0]),allinformation,J(bound/(1+bound),1/(1+bound),p0),dec(st)*score[1]]
assert values[6]<=values[7]
print('lifting',[float(t) for t in values])
save('acceptance.tsv',[r,values])
# Locate one stationary prior for the measured binary witness.
def deriv(p):
    c=bound/(1+bound)
    def d(x,y):
        z=dec(p*x+(1-p)*y)
        return dec(x-y)*((1-z)/z).ln()-h(x)+h(y)
    return d(a,b)-d(c,1-c)
lo=F(4,5);hi=F(99,100)
assert deriv(lo)>0 and deriv(hi)<0
for _ in range(100):
    p=(lo+hi)/2
    if deriv(p)>0:lo=p
    else:hi=p
def gap(p):return J(a,b,p)-J(bound/(1+bound),1/(1+bound),p)
save('stationary.tsv',[['p_low','p_high','gap','gain_vs_measured'],[dec(lo),dec(hi),gap(hi),gap(hi)-score[3]]])
print('stationary',float(hi),float(gap(hi)))
