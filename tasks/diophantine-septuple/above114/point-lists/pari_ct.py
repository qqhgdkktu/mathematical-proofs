"""Run rStation 263's generator with an alternate positive-definite Gram reducer.
Checks surrounding the reducer remain unchanged, including the exact test of
the returned transformed Gram matrix and determinant. Run upstream verify.py
on the generated certificate and data companion separately.
"""
import csv,sys
from fractions import Fraction
from pathlib import Path
import subprocess, ast
if hasattr(sys,"set_int_max_str_digits"): sys.set_int_max_str_digits(0)
sys.path.insert(0,str(Path(sys.argv[1]).resolve()))
from ctpairing import arith,cli
calls=0
def pari_gram(G,delta=Fraction(3,4),_return_gram=False):
    global calls
    H,_=arith._clear_gram(G)
    n=len(H)
    M='['+';'.join(','.join(str(int(x)) for x in r) for r in H)+']'
    gp="M="+M+";U=qflllgram(M);T=U~;R=T*M*U;print([matdet(T),Vec(T),Vec(R)])"
    gp=gp.replace("Vec(T),Vec(R)","vector(#T,i,Vec(T[i,])),vector(#R,i,Vec(R[i,]))")
    out=subprocess.run(['gp','-fq','-s','128M'],input=gp+'\n',text=True,capture_output=True,check=True)
    if out.stderr:
        raise RuntimeError(out.stderr[:250])
    d,T,R=ast.literal_eval(out.stdout.strip())
    assert d in (1,-1)
    calls+=1
    return (T,R) if _return_gram else T
arith._lll_gram_fast=pari_gram
rows={r['id']:r['entries'] for r in csv.DictReader(open(sys.argv[2]))}
row=sys.argv[3]
rc=cli.main(['run','--sextuple='+rows[row].replace(' ',','),'--out',row+'.json'])
print('PARI reductions',calls)
raise SystemExit(rc)
