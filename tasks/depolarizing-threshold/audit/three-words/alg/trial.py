from math import comb
import numpy as np
t=1-4*.22139222157712458/3
h=(1-t)/2;k=1-h
def channelGap(n,m,z):
    a=[k**(n-i)*h**i for i in range(n+1)]
    f=1-z
    d=[a[i]*f+a[-1-i]*z for i in range(n+1)]
    j=t**n
    x=t**m*k**(n-m);y=t**(n-m)*k**m
    v=t**(n-m)*h**m;w=t**m*h**(n-m)
    def pair(i,x,y,c,b):
        l=d[0]+d[i];r=d[n]+d[i]
        return (c*x*x*r+b*y*y*l-2*f*z*x*y*j)/(l*r-f*z*j*j)
    S=pair(m,x,y,f,z)+pair(n-m,v,w,z,f)
    for i in range(1,n-m):
        S+=f*comb(n-m,i)*(t**m*k**(n-m-i)*h**i)**2/(d[m+i]+d[i])
    for i in range(1,m):
        S+=z*comb(m,i)*(t**(n-m)*k**i*h**(m-i))**2/(d[i]+d[n-m+i])
    return 1-2*S
if __name__=="__main__":
    z=np.linspace(0,1,1001)
    for n in range(2,15):
        print(n,[(round(float(v.min()),6),float(z[v.argmin()])) for m in range(1,n//2+1) if (v:=channelGap(n,m,z)) is not None])
