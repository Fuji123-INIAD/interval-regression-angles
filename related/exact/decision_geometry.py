"""Finite counterchecks for the two Schur complements, DP lower key, and sharp merge constant."""
from fractions import Fraction as F
from itertools import product
from random import Random

def diff(u,v):
    return tuple(x-y for x,y in zip(u,v))
def dot(u,v):
    return sum(x*y for x,y in zip(u,v))
def mv(M,v):
    a,b,c=M
    return a*v[0]+b*v[1],b*v[0]+c*v[1]
def det(M):
    a,b,c=M
    return a*c-b*b
def inv(M,v):
    a,b,c=M
    return tuple(F(t,det(M)) for t in mv((c,-b,a),v))
def psd(M):
    return M[0]>=0 and M[2]>=0 and det(M)>=0

def trial():
    rng=Random(4071)
    def r(): return rng.randrange(-4,5)
    def pd():
        x,y,z=r(),r(),r()
        return (x*x+1,x*y,y*y+z*z+1)
    def matrix():
        M,N=pd(),pd()
        return tuple(-w for w in M),(r(),r()),r(),N
    cases=[0]*4
    for i in range(6000):
        U,p,c,W=matrix()
        V,q,f,_=matrix()
        h=(r(),r())
        if i%5==0:
            V=U
            f=c
            p=h
            if i%10==0:q=h
        B=diff(W,U)
        D=diff(U,V)
        v=diff(h,p)
        y=inv(B,v)
        z=diff(h,q)
        l=f-dot(z,inv(diff(W,V),z))-(c-dot(v,y))
        e=diff(diff(p,q),mv(D,y))
        d=f-c-2*dot(diff(p,q),y)+dot(y,mv(D,y))
        if d==0:
            ok=(e==(0,0))
            cases[0 if ok else 1]+=1
        elif d<0:
            ok=False
            cases[2]+=1
        else:
            u,v=e
            M=diff((u*u/d,u*v/d,v*v/d),D)
            S=diff(B,M)
            a,b,t=S
            ok=a+t>=0 and (a+t)**2>=(a-t)**2+4*b*b
            assert ok==psd(S)
            cases[3]+=1
        assert (l>=0)==ok
    print("Schur d=0 legal, d=0 illegal, d<0, d>0",cases)
    def fit(R):
        M=tuple(sum(w*x**k for w,x,y in R) for k in range(3))
        h=tuple(sum(w*y*x**k for w,x,y in R) for k in range(2))
        if det(M):
            u=inv(M,h)
        elif R:
            u=F(h[0],M[0]),F(0)
        else:u=F(0),F(0)
        return sum(w*(y-u[0]-x*u[1])**2 for w,x,y in R),M,u
    count=sing=0
    for i in range(1400):
        def group(k): return [(rng.randint(1,5),r(),r()) for _ in range(k)]
        A,M,B=group(2),group(i%5),group(2)
        _,U,_=fit(A)
        _,V,_=fit(B)
        c,H,g=fit(M)
        l,_,a=fit(A+M)
        h,_,b=fit(M+B)
        f,_,w=fit(A+M+B)
        low=l+h-c-2*dot(diff(a,g),mv(H,diff(b,g)))
        def sq(N,v): return dot(v,mv(N,v))
        err=sq(U,diff(a,w))+sq(V,diff(b,w))+sq(H,diff(diff(a,g),diff(w,b)))
        assert 0<=low<=f and f-low==err
        count+=1
        sing+=det(H)==0
    print("square identity",count,sing)
def sharp():
    def gain(y):
        n=len(y)
        return F(sum(y)**2,n)+(F(3*sum((2*i-n+1)*t for i,t in enumerate(y))**2,n*(n*n-1)) if n>1 else 0)
    best=F(0)
    count=0
    for l,u in product(range(1,8),repeat=2):
        for s in product((0,1),repeat=l+u):
            p=(0,)+s # complement symmetry
            y=[b-a for a,b in zip(p,p[1:])]
            best=max(best,gain(y[:l])+gain(y[l:])-gain(y))
            count+=1
    assert best==F(16,5)
    print("merge by complement",count,best)
if __name__=='__main__':
    trial()
    sharp()
