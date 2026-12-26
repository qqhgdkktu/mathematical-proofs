from low import *
from scipy import linalg as sl
def unit(c,k):
 if k<2:return c.I
 return c.L@(c.weights*np.trace(B,axis1=1,axis2=2)[c.tup].prod(axis=1))
