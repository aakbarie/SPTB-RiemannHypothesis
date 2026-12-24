import sys
from scipy.special import digamma
from scipy.linalg import cholesky,solve_triangular
import numpy as np
N=8192
G=np.empty((N-1,N-1));G[np.tril_indices(N-1)]=np.fromfile(sys.argv[1]);G=np.tril(G)+np.tril(G,-1).T
def ip(a,b=0):
 l=np.lcm(a,b or 4);n=np.arange(1,l+1); w=np.diff(digamma(np.arange(1,l+2)/l))/l
 return w@((n%a/a)*((n%b/b) if b else (n%4==3)))
print(G[0,0],ip(2,2),max(abs(G[i-2,j-2]-ip(i,j)) for i,j in [(2,3),(15,21),(19,93),(100,101),(29,929),(512,1024)]))
v=np.array([ip(i) for i in range(2,N+1)])
L=cholesky(G,lower=True)
z=solve_triangular(L,v,lower=True)
e=np.r_[0,.75*np.log(2)-np.pi/8,.75*np.log(2)-np.pi/8-np.cumsum(z*z)]
for k in range(3,13):
 n=2**k;a=n-1;b=2*n-1;j=np.arange(n+1,2*n+1)
 W=e[n];r=v[a:b]-L[a:b,:a]@z[:a];scale=np.log(n)/W
 T=G[a:b,a:b]-np.outer(G[a-1,a:b],n/j)-np.outer(n/j,G[a-1,a:b])+G[a-1,a-1]*np.outer(n/j,n/j)
 direct=v[a:b]-(n/j)*v[a-1]-(G[0,a:b]-(n/j)*G[0,a-1])
 old=direct-r
 from scipy.linalg import solve
 print(n,*(round(t*scale,8) for t in [W-e[2*n],r@solve(T,r,assume_a='pos'),r@r,old@old]),np.linalg.norm(direct)*n**1.5,flush=True)
