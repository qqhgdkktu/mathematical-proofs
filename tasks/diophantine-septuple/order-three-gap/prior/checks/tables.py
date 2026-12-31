"""Cross-check displayed coefficients, matrices and minors with the exact logs."""
from curves import forms,primes,ranks
from sage.all import matrix,GF
from pathlib import Path
from ast import literal_eval
import re
tex=Path('../../order-three-gap.tex').read_text().split(r'\pdfbookmark[0]{Appendix H}{appH}')[-1]
F=[int(v) for v in re.findall(r'-?\d+',tex.split('Coefficients in ascending order')[1].split(r'\bottomrule')[0])]
assert F==sum(([j]+v for j,v in forms.items()),[])
logs=Path('tangent.log').read_text().splitlines()
extra=Path('frontier.log').read_text().splitlines()
def rows(log):
    return [literal_eval(line.split(' row ')[1])[:-1] for line in log if ' row ' in line]
blocks=re.findall(r'\\begin{pmatrix}(.*?)\\end{pmatrix}_{\\!(\d)}',tex,re.S)
assert len(blocks)==4
def minor(j,p,data):
    M=matrix(GF(p),data)
    piv=list(M.pivots())
    d=M.matrix_from_columns(piv).det()
    assert d and M.nrows()==ranks.get(j,5)
    print(j,'prime',p,'columns',','.join(str(k+1) for k in piv),'det',d)
for (s,p),j in zip(blocks,forms):
    data=[list(map(int,r.split('&'))) for r in s.strip().split(r'\\')]
    assert int(p)==primes[j]
    assert data==rows([l for l in logs if l.startswith(str(j)+' ')])
    minor(j,int(p),data)
front=rows(extra)
assert len(front)==10
minor(65,3,front[:5])
minor(4001,3,front[5:])
print('PASS')
