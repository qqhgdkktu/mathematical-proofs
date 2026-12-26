"""Optional proposal search. The proof checker does not use any floating search output except the JSON certificates."""
import sys, os, shutil, tempfile, subprocess
from pathlib import Path
src=Path(__file__).resolve().parent
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',
         OMP_NUM_THREADS='1',PRICE='0')
env.pop('Z',None)
env.pop('WARM',None)
def main():
    with tempfile.TemporaryDirectory() as d:
        wd=Path(d)/'search'
        shutil.copytree(src,wd)
        def run(*cmd):
            subprocess.run([sys.executable,'-Bu',*map(str,cmd)],cwd=wd,check=True,env=env)
        run('build5.py')
        run('gamma.py')
        if sys.argv[1:]==['degree']:
            import gzip,json
            from fractions import Fraction
            env.update(WT='4,1,1,1,1')
            run('low.py','.21967','1.8e-8',1450,'first')
            env['WARM']='first'
            run('low.py','.21967','1.8e-8',200,'second')
            file=src.parent/'check/degree.json.gz'
            with gzip.open(file,'rt') as stream:
                goal=Fraction(json.load(stream)['q'])
            name='second'
            if goal==Fraction('.21966992'):
                env['WARM']='second'
                run('low.py','.21966992','1e-9',1350,'third')
                name='third'
            else:assert goal==Fraction('.21967')
            run('packlow.py',name,'degree.json.gz')
            if (wd/'degree.json.gz').read_bytes()==file.read_bytes():
                print('degree.json.gz identical compressed file',flush=True)
            else:
                print('degree.json.gz rechecking different numerical rounding',flush=True)
                for flag in [[],['--alternate']]:
                    run(src.parent/'check/degree.py','--file',wd/'degree.json.gz',*flag)
            return
        assert not sys.argv[1:]
        q='.2213922215771'
        def step(k,lam,eps,n,old,new,wt='6,3,1,.65,.5',tail=False):
            env.update(WT=wt,ORDER=str(k),TAIL='1' if tail else '0')
            print('SEARCH',new,flush=True)
            run('anova.py','.22139222' if tail else q,lam,eps,n,old,new)
        def pack(k,old,margin):
            name=('W' if k<0 else 'E')+str(abs(k))+'.json.gz'
            run('pack.py',old,name,k,margin)
            if (wd/name).read_bytes()==(src.parent/'check'/name).read_bytes():
                print(name,'identical compressed file',flush=True)
            else:
                print(name,'rechecking different numerical rounding',flush=True)
                run(src.parent/'check/verify.py',name)
                run(src.parent/'check/alternate.py',name)
        step(-1,.00031,.000141,100,'seed','old1','3,1.5,1,1,1')
        pack(-1,'old1','.00014001')
        step(3,2,1e-5,600,'none','a2',tail=True)
        step(3,2,8e-5,10,'a2','a3',tail=True)
        step(1,.02,.00015,700,'a3','b1')
        pack(1,'b1','.00012001')
        step(2,.25,.00022,400,'a3','exact2')
        step(2,.25,.000123,100,'exact2','b2')
        pack(2,'b2','.00012001')
        step(3,2,.0002,500,'a3','exact3')
        step(3,2,.000142,10,'exact3','b3')
        pack(3,'b3','.00013801')
        step(-2,.01,.000107,200,'b2','supp2')
        step(-2,.0025,.000103,300,'supp2','tight2')
        pack(-2,'tight2','.00010251')
        step(-3,.01,.000107,300,'b3','supp3')
        step(-3,.005,.000103,400,'supp3','tight3')
        step(-3,.005,.0001035,1,'tight3','polish3','1,1,1,1,1')
        pack(-3,'polish3','.00010251')
if __name__=='__main__':main()
