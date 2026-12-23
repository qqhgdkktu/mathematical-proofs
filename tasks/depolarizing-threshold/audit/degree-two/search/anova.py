import os
os.environ['PRICE']='0'
from check import *
def projw(c,cut):
 w=np.array([not scalar[j][r] for j,_,r in labels])[c.tup].sum(axis=1)
 return c.MT@(c.weights*np.trace(B,axis1=1,axis2=2)[c.tup].prod(axis=1)*(w>=cut))
