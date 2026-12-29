import census as c
from pathlib import Path
c.A+=(61,)
c.P=c.A+(2,)+c.B
E=c.census()
with Path(__file__).with_name('upto61.txt').open('w')as f:
 for r in E:print(*r,file=f)
