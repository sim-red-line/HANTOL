"""Data for the vector panels and tables. Decimal independent of interval branch."""
from pathlib import Path
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
import sys,csv
getcontext().prec=125
def read(d,n):
    with (d/(n+'.tsv')).open() as f:return list(csv.reader(f,delimiter='\t'))[1:]
def save(d,name,rows):
    (d/name).write_bytes(('\n'.join(rows)+'\n').encode())
def dec(x):
    f=F(x)
    return D(f.numerator)/f.denominator
def opt(a,j):
    j=D(j)
    x=j*(j+1)*(1+1/j).ln()
    A=j.ln()+x/j
    d=(x+(x*(x-a*A)).sqrt())/A
    return (1-a)*x/d**2
def main(d):
    ta=[]
    for z,lo,hi,a,b,l,h in read(d,'targets'):
        assert abs(opt(D(a),2)/opt(D(0),2)-D(z)/10000)<D('1e-95')
        assert D(l)<1/((D(a)+D(b))/2)<D(h)
        ta.append(f'{D(z)/10000:.4f} & {D(a):.9f} & {D(l):.5f} '+r'\\')
    save(d,'targets.tex',ta)
    boxes=[]
    for line in read(d,'compact'):
        i,j,r,t,n,z,g,h,deriv=map(int,line)
        assert g>9*10**25 and h>4*10**26
        assert deriv>10**22
        boxes.append(f'${i/100:.1f}$--${j/100:.1f}$ & {r/100:.2f} & {t/100:.1f} & {n} & ${deriv//10**21 /10:.1f}'+r'\cdot10^{-6}$ \\')
    save(d,'boxes.tex',boxes)
    con={n:D(lo) for n,lo,hi in read(d,'constants')}
    x=[D(n)/200 for n in range(201)]+[D('.157'),con['ac']]
    pairs=[(a,max(opt(a,1),opt(a,2))) for a in sorted(x)]
    assert abs(opt(con['ac'],1)-opt(con['ac'],2))<D('1e-62')
    assert abs(con['rho']-pairs[0][1])<D('1e-95')
    save(d,'left.tsv',['a\tlimit_nat']+[f'{a:.12f}\t{b:.12f}' for a,b in pairs])
    def pp(x):return ' '.join('('+format(a,'.7f')+','+format(b,'.8f')+')' for a,b in x)
    a0=D('.157')
    save(d,'limit.tex',[
        r'\draw[black!60,densely dotted,thick] (.157,'+str(round(opt(a0,2),8))+') -- (1,'+str(round(opt(a0,2),8))+');',
        r'\draw[line width=1.25pt] plot coordinates {'+pp([(a,b) for a,b in pairs if a<=a0])+'};',
        r'\draw[line width=.85pt,dashed] plot coordinates {'+pp([(a,b) for a,b in pairs if a>=a0])+'};',
        r'\fill (.157,'+str(round(opt(a0,2),8))+') circle (1.5pt);',
        r'\draw[fill=white,thick] '+pp([(con['ac'],con['crossing_value'])])+r' circle (1.75pt);'])
    pts=[];base=[]
    for n,k,m,s,_,_,g,h,b,b1,y,z in read(d,'rare')[:-2]:
        a=dec(s); e=1-a; l=-(e.ln())
        assert abs(D(y)-D(g)/(e*l))<D('1e-49')
        assert abs(D(b)-max(opt(a,1),opt(a,2)))<D('1e-100')
        # The symbols at n=5 would overlap at print resolution.
        if int(n)==5:continue
        pts.append((l/D(10).ln(),D(y)));base.append((l/D(10).ln(),D(b)/(e*l)))
    save(d,'right.tsv',['log10_inv_rejection\tconstruction\tlimit']+[f'{a:.12f}\t{y:.12f}\t{b:.12f}' for (a,y),(x,b) in zip(pts,base)])
    save(d,'points.tex',[r'\fill '+pp([v])+' circle (1.55pt);' for v in pts]+
        [r'\draw[thick,fill=white] '+pp([v])+' circle (1.6pt);' for v in base])
if __name__=='__main__':main(Path(sys.argv[1]))