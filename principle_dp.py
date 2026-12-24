"""Rational audit of the angular bound, transitions, group replacement and exact search.
The envelope subroutine here enumerates, deliberately, to check logical invariants.
All intervals use Python half-open indices. No third-party libraries or network.
"""
from fractions import Fraction as F
from functools import lru_cache
from random import Random
from collections import Counter
from heapq import heappop,heappush
rng=Random(122234)
count=Counter()
def sub(A,B): return tuple(a-b for a,b in zip(A,B))
def det(A): a,b,c=A;return a*c-b*b
def mul(A,x):
    a,b,c=A;u,v=x
    return a*u+b*v,b*u+c*v
def dot(x,y): return x[0]*y[0]+x[1]*y[1]

def response(data):
    P=[(0,0,0,0,0,0)]
    for x,y,w in data:
        P.append(tuple(a+b for a,b in zip(P[-1],(w,w*x,w*x*x,w*y,w*x*y,w*y*y))))
    @lru_cache(None)
    def gram(i,j):
        return sub(P[j][:3],P[i][:3])
    @lru_cache(None)
    def fit(i,j):
        if i==j: return F(0),(F(0),F(0))
        a,b,c,u,v,q=sub(P[j],P[i])
        if j==i+1: return F(0),(F(u,a),F(0))
        D=a*c-b*b
        assert D>0
        U=F(c*u-b*v,D); V=F(a*v-b*u,D)
        return q-u*U-v*V,(U,V)
    return gram,fit
def small(U,H,V,eta):
    # P=(H+U)^(-1)U, Q=(H+V)^(-1)V. Eigenvalues of PQ are squared correlations.
    def normalized(A):
        a,b,c=tuple(x+y for x,y in zip(A,H))
        e,f,g=A
        return (c*e-b*f,c*f-b*g,a*f-b*e,a*g-b*f),a*c-b*b
    (a,b,c,d),p=normalized(U); (e,f,g,h),q=normalized(V)
    t=a*e+b*g+c*f+d*h; s=p*q; w=eta**2
    return 2*w*s>=t and w*w*s-w*t+det(U)*det(V)>=0

def planes(points,gram,fit,eta):
    n=len(points)-1
    boxes=[]; lower={}
    u=1
    while u<n:u*=2
    def go(a,b,c,d):
        if a>=n or c>=n:return
        if a==c:
            if b-a>1:
                k=(a+b)//2
                go(a,k,a,k);go(a,k,k,b);go(k,b,k,b)
                return
        if a!=c and points[c]-points[b]>=2:
            l=points[a]; r=points[min(d,n)]; i,j=points[b],points[c]
            H=gram(i,j)
            if small(gram(l,i),H,gram(j,r),eta):
                cen,B=fit(i,j); term={}
                for x in points[a:b]:
                    left,C=fit(x,j); term[x]=(left,mul(H,sub(C,B)))
                xlist=tuple(term)
                for y in points[c+1:min(n,d)+1]:
                    right,D=fit(i,y)
                    for x,(left,w) in term.items():
                        bound=left+right-cen-2*dot(w,sub(D,B))
                        real=fit(x,y)[0]
                        assert 0<=real-bound<=eta**2*(real-cen)
                        assert (x,y) not in lower
                        lower[x,y]=bound
                        count['local lower bound tested']+=1
                        count['strict lower']+=int(real>bound)
                    boxes.append((y,xlist))
                return
        if b-a==1:
            x=points[a]; y=points[d]
            lower[x,y]=fit(x,y)[0]
            boxes.append((y,(x,)))
        else:
            for z in (a,(a+b)//2):
                for t in (c,(c+d)//2):
                    go(z,z+(b-a)//2,t,t+(d-c)//2)
    go(0,u,0,u)
    assert len(lower)==n*(n+1)//2
    return boxes,lower

def reference(n,fit,pen):
    exact=[F(0)]; strong=[F(0)]
    live=None
    for t in range(1,n+1):
        exact.append(min(exact[i]+pen+fit(i,t)[0] for i in range(t)))
        if live is None and fit(0,t)[0]<=pen:
            strong.append(pen+fit(0,t)[0])
            count['quick PELT']+=1
        else:
            if live is None: live=list(range(t))
            raw={i:strong[i]+fit(i,t)[0] for i in live}
            strong.append(pen+min(raw.values()))
            live=[i for i in live if raw[i]<strong[-1]]+[t]
        assert strong[-1]==exact[-1]
        count['PELT vs full']+=1
    return exact

def certify(n,gram,fit,pen,opt):
    e=F(1,4)
    boxes,L=planes(list(range(n+1)),gram,fit,e)
    bucket=[[] for _ in range(n+1)]
    for j,xs in boxes:bucket[j].append(xs)
    exact=[F(0)]
    for j in range(1,n+1):
        queue=[]; B=exact[-1]+pen
        def add(xs):
            nonlocal B
            k,i=min((exact[l]+pen+L[l,j],l) for l in xs)
            B=min(B,exact[i]+pen+fit(i,j)[0])
            heappush(queue,(k,xs,i))
        for xs in bucket[j]:add(xs)
        while queue[0][0]<B:
            v,xs,i=heappop(queue)
            real=fit(i,j)[0]
            assert v<=opt[j] and 0<=exact[i]+pen+real-opt[j]<4*e**2*real
            count['expanded']+=1
            if len(xs)>1:
                mid=len(xs)//2
                add(xs[:mid]);add(xs[mid:])
            if not queue:break
        assert B==opt[j]
        exact.append(B)
        count['certified']+=1

def groups(n,gram,fit,pen,K,opt):
    base=[]; start=[0]; u=0; h=0
    for j in range(1,n+1):
        if fit(u,j)[0]>pen:
            u=j-1;h+=1;start.append(u)
        base.append(h)
    A=[F(0)]; true=[F(0)]
    eta=F(1,4)
    assert eta**2<=F(1,K)
    s=0
    while s<n:
        h=base[s]; forced=(h//K)*K
        f=start[forced]; stop=start[forced+K] if forced+K<len(start) else n
        e=min(s+K,stop)
        # Rebuild representatives explicitly for independent verification.
        reps=set()
        def take(ids,l):
            first=None; last=None
            for i in ids:
                if first is None or A[i]-A[first]>pen*F(l,K):
                    if last is not None: reps.add(last)
                    first=i
                last=i
            if last is not None:reps.add(last)
        for r in (h,h-1):take([i for i in range(f,s) if base[i]==r],1)
        l=1
        while l<=K:
            for q in (h//l-2,h//l-3):
                take([i for i in range(f,s) if base[i]//l==q],l)
            l*=2
        for i in range(f,s):
            assert any(r>=i and A[r]-A[i]<=2*(pen+fit(i,s+1)[0])/K for r in reps)
        count['replaced']+=s-f-len(reps)
        if f==s and s>0: count['forced']+=1
        points=sorted(reps)+list(range(s,e+1))
        _,L=planes(points,gram,fit,eta)
        for t in range(s+1,e+1):
            best,i=min([(A[i]+pen+L[i,t]/(1-eta**2),i) for i in points if i<t]+
                       [(A[start[base[t-1]]]+pen+fit(start[base[t-1]],t)[0],start[base[t-1]])])
            A.append(max(A[-1],best))
            true.append(true[i]+pen+fit(i,t)[0])
            assert opt[t]<=true[t]<=A[t]<=(1+F(4,K))*(1+F(2,K))*opt[t]
            count['rounded']+=1
            count['nonoptimal returned']+=int(true[t]!=opt[t])
        s=e

def streamtest(n,gram,fit,pen,opt):
    # The index convention for j is a prefix length.
    # Build neither the completed rectangles nor a future design Gram.
    e=F(1,4); split=set(); accepted=set(); bound=[F(0)]; actual=[F(0)]
    width=1
    while width<n:width*=2
    for j in range(1,n+1):
        row={}
        def visit(a,b,c,d):
            assert b<=c<j<=d and b-a==d-c
            key=(a,b,c,d)
            if c-b>=2:
                H=gram(b,c)
                good=small(gram(a,b),H,gram(c,j),e)
                assert not (good and key in split)
                if good:
                    accepted.add(key)
                    cen,B=fit(b,c); right,D=fit(b,j)
                    for i in range(a,b):
                        left,C=fit(i,c)
                        L=left+right-cen-2*dot(mul(H,sub(C,B)),sub(D,B))
                        real=fit(i,j)[0]
                        assert i not in row and 0<=real-L<=e**2*(real-cen)
                        row[i]=L
                        count['stream L']+=1
                    return
                if key in accepted and key not in split:count['late split']+=1
                split.add(key)
            if b==a+1:
                assert a not in row
                row[a]=fit(a,j)[0]
                return
            h=(a+b)//2; k=(c+d)//2
            lo,hi=(c,k) if j<=k else (k,d)
            visit(a,h,lo,hi);visit(h,b,lo,hi)
        a=0;b=width
        while b>a+1:
            h=(a+b)//2
            if j>h:
                visit(a,h,h,b);a=h
            else:b=h
        assert a==j-1 and a not in row
        row[a]=fit(a,j)[0]
        assert set(row)==set(range(j))
        val,i=min((bound[i]+pen+row[i],i) for i in row)
        bound.append(val);actual.append(actual[i]+pen+fit(i,j)[0])
        assert val<=opt[j]<=actual[j]<=val/(1-e**2)
        count['stream prefixes']+=1

def run():
    n=80
    for k in range(6):
        x=0; data=[]
        for j in range(n):
            x+=1 if k<3 else rng.randrange(1,11)
            y=[j//17*27, (-1)**j, 2*j+1, rng.randrange(-6,8),x//43,rng.randrange(-5,5)][k]
            w=1 if k<4 else rng.randrange(1,8)
            data.append((x,y,w))
        gram,fit=response(data)
        for pen in (F(2,3),F(15),F(240)):
            opt=reference(n,fit,pen)
            certify(n,gram,fit,pen,opt)
            groups(n,gram,fit,pen,16,opt)
            streamtest(n,gram,fit,pen,opt)
        fit.cache_clear();gram.cache_clear()
    assert count['late split']>0
    print('PASS',dict(count))
if __name__=='__main__': run()

def separation(n):
    # Curvature plus an alternating component. Prefix gains use integer scaling.
    assert n%6==0 and n>=192
    data=[(i, (1 if i%2 else -1)*10*n*n+i*i,1) for i in range(1,n+1)]
    gram,fit=response(data)
    unit=(10*n*n)**2
    fee=n*unit//2
    live=None; seen=0; smallgap=0
    vals=[F(0)]
    for j in range(1,n+1):
        z=fit(0,j)[0]
        if live is None and z<=fee:
            assert j<3*n//4
        else:
            if live is None:live=list(range(j))
            raw={i:vals[i]+fit(i,j)[0] for i in live}
            seen+=len(raw)
            assert min(raw.values())==z
            live=[i for i in live if raw[i]<z+fee]+[j]
            assert all(i in live for i in range(1,j+1,2))
        vals.append(fee+z)
        for i in range(1,j):
            C=fit(i,j)[0]
            gap=vals[i]+fee+C-vals[j]
            assert gap>=F(3*n*unit,8) and gap>=C/4
            smallgap+=int(gap<C/4)
    assert seen>=n*n//16 and not smallgap
    print('PASS curvature',n,'active evaluations',seen,'positive-start small gaps',smallgap)
if __name__=='__main__':
    for n in (192,384):separation(n)
