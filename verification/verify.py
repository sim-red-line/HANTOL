"""Run with Python 3.11+ without -O. Stdlib except for optional --stress."""
import argparse,csv,hashlib,os,subprocess,sys,tempfile
from fractions import Fraction as F
from pathlib import Path
from decimal import Decimal as D
root=Path(__file__).resolve().parent
def demand(x,why):
    if not x:raise ValueError(why)
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def inventory():
    expected={}
    for line in (root/'SHA256SUMS.txt').read_text('ascii').splitlines():
        h,n=line.split('  ',1)
        demand(n not in expected,"duplicate digest")
        expected[n]=h
    actual={p.relative_to(root).as_posix():digest(p) for p in root.rglob('*') if p.is_file() and '__pycache__' not in p.parts and p.name!='SHA256SUMS.txt'}
    demand(expected==actual,"unexpected file, omission or SHA-256 mismatch")
def relations(name,rows):
    limit={'constants':(1,), 'rare':(4,6,8,10), 'targets':(1,3,5), 'series':(1,)}.get(name,())
    demand(rows and len(rows)>1,"empty output")
    for row in rows[1:]:
        demand(len(row)==len(rows[0]),"column count")
        for col in limit:demand(F(row[col])<=F(row[col+1]),"inverted interval")
def same(got,ref):
    a=got.read_bytes().replace(b'\r\n',b'\n')
    b=ref.read_bytes().replace(b'\r\n',b'\n')
    if got.suffix=='.tsv':relations(got.stem,list(csv.reader(a.decode('ascii').splitlines(),delimiter='\t')))
    demand(a==b,got.name+' data differ')
def call(name,*args,success=True):
    r=subprocess.run([sys.executable,'-B',str(root/name),*map(str,args)],capture_output=True,env={**os.environ,'PYTHONOPTIMIZE':'0'})
    if success and r.returncode:raise RuntimeError(name+' '+r.stderr.decode(errors='replace')[-800:])
    demand((r.returncode==0)==success,name+' regression')
    if success:print('OK',name,flush=True)
def negative(tmp):
    from certify import B
    n=0
    for f in (lambda:B(2,1),lambda:B(-1).ln(),lambda:B(1)/B(-1,1),lambda:relations('series',[['k','l','u'],['x','2','1']])):
        try:f()
        except ValueError:n+=1
    for name in ['compact.tsv','rare.tsv','targets.tex','points.tex']:
        r=root/'reference'/name
        z=tmp/name
        z.write_bytes(r.read_bytes().replace(b'1',b'2',1))
        try:same(z,r)
        except ValueError:n+=1
        z.unlink()
    for ext,offset in [('tol',201),('bin',8)]:
        from shutil import copytree
        # Write only to a new private test directory.
        d=tmp/('mutation_'+ext);copytree(root/'sample',d)
        p=d/('x0p0.'+ext);data=bytearray(p.read_bytes());data[offset]^=1;p.write_bytes(data)
        call('trace.py',d,tmp,success=False);n+=1
    demand(n==10,"negative test failure")
    print('OK negative tests',n,flush=True)
def stress(t):
    call('stress.py',t)
    for file in (root/'numerics').glob('*.tsv'):
        def rows(p):return list(csv.reader(p.read_text().splitlines(),delimiter='\t'))
        a,b=rows(t/file.name),rows(file)
        demand(a[0]==b[0] and len(a)==len(b),'unexpected stress table')
        for r,s in zip(a[1:],b[1:]):
            demand(len(r)==len(s),'unexpected number of columns')
            for x,y in zip(r,s):
                if x==y:continue
                demand(abs(D(x)-D(y))<D('2e-7')*(1+abs(D(y))),file.name+' tolerance failure')
def decode(exe,t):
    demand(digest(exe)=='54d5e9f0a7c27ecf2c56c09e650ea91bb48ae69d5849c7f1e9c0c4421e41e706','unexpected executable hash')
    for i in range(10):
        for j in range(2):
            archive=root/'sample'/('x%dp%d.tol'%(i,j));dst=t/('x%dp%d.txt'%(i,j))
            subprocess.run([str(exe.resolve()),'unpack',str(archive),str(dst),'--threads','1'],capture_output=True,check=True,cwd=t)
            demand(dst.read_bytes()==(root/'sample'/('x%d.txt'%i)).read_bytes(),'decoder output')
    print('OK decoder byte match 20/20',flush=True)
def main():
    if not __debug__:raise ValueError('Run without -O')
    p=argparse.ArgumentParser()
    p.add_argument('--restore',type=Path);p.add_argument('--source',type=Path);p.add_argument('--stress',action='store_true')
    a=p.parse_args()
    inventory()
    with tempfile.TemporaryDirectory() as tmp:
        t=Path(tmp);d=t/'new';d.mkdir()
        for n in ['certify','compact','alternate']:call(n+'.py',d)
        call('trace.py',root/'sample',d);call('condition.py',root,d)
        call('series.py',d);call('graphics.py',d)
        ref=root/'reference'
        demand(sorted(p.name for p in d.iterdir())==sorted(p.name for p in ref.iterdir()),'different file list')
        for f in d.iterdir():
            same(f,ref/f.name)
            if a.source and f.suffix=='.tex':same(f,a.source/f.name)
        print('OK all',len(list(d.iterdir())),'reference artifacts and intervals',flush=True)
        negative(t)
        if a.stress:stress(t)
        if a.restore:decode(a.restore,t)
    print("PASS")
if __name__=='__main__':main()