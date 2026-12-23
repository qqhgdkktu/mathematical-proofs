from contact import *
def metric(c):
 wt=np.array([0.,*map(float,os.getenv('WT','14,4,1.8,1,.75').split(','))])
 U=np.array([wt[5-np.array([scalar[row[0]][row[j]] for row in labels],int)[c.tup].sum(axis=1)] for j in (1,2)]).prod(axis=0)
 def scale(x,h=0,exp=1):
    m,mt=(c.M,c.MT) if h==0 else (c.LT,c.L)
    return mt@(U**exp*(m@x))
 return scale
