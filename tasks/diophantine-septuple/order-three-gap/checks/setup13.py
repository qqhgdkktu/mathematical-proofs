from curves import T,x
from ast import literal_eval
from pathlib import Path
import curves
def get(c):
 for l in Path(curves.__file__).with_name('joint.log').read_text().splitlines():
    if l.startswith('required square '):
        f=T(literal_eval(l[l.index('['):]))
        if f[0]==c:return f
 raise ValueError(c)
