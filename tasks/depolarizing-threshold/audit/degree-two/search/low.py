from anova import *
def lowmask(C,keep):
 h=C.tup
 l,r=[np.isin(np.array([not scalar[j][row[k]] for row in labels for j in [row[0]]])[h].sum(axis=1),keep) for k in (1,2)]
 def project(x,t=0):
    m,mt=(C.M,C.MT) if t==0 else (C.LT,C.L)
    return mt@((l&r)*(m@x))
 return project
