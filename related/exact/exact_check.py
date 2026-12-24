"""Exact arithmetic checks of identities and finite DP routing, not a geometry library."""
from fractions import Fraction as F
from itertools import product, combinations
from collections import Counter
from random import Random

stat = Counter()
rng = Random(31415926)

def dot(x, y):
    return sum(a*b for a,b in zip(x,y))

def sub(x,y):
    return tuple(a-b for a,b in zip(x,y))

def neg(x):
    return tuple(-a for a in x)

def mul(B,x):
    a,b,c = B
    return a*x[0]+b*x[1], b*x[0]+c*x[1]

def invmul(B,x):
    a,b,c = B
    d = a*c-b*b
    assert a>0 and d>0
    return ((c*x[0]-b*x[1])/d, (a*x[1]-b*x[0])/d)

def fit(site,query):
    G,g,A = site
    H,h = query
    c = sub(h,g)
    return A-dot(c,invmul(sub(H,G),c))

def lorentz(B):
    a,b,c=B
    return (a+c)/2,((a-c)/2,b)

def norm2(z):
    return dot(z,z)

def above(a,b,c,d):
    """a+sqrt(b) >= c+sqrt(d), with exact rationals."""
    assert b>=0 and d>=0
    t = a-c
    if t==0:
        return b>=d
    if t>0:
        v=d-t*t-b
        return v<=0 or v*v<=4*t*t*b
    v=b-t*t-d
    return v>=0 and v*v>=4*t*t*d

def audit_cone(sites,query):
    costs=[fit(s,query) for s in sites]
    opt=min(costs)
    stat['query']+=1
    if costs.count(opt)>1:
        stat['multiple']+=1
    H,h=query
    for a,(G,g,A) in enumerate(sites):
        B=sub(H,G)
        beta=invmul(B,sub(h,g))
        u,z=lorentz(B)
        ab=[]
        for k,(K,j,C) in enumerate(sites):
            D,p=sub(G,K),sub(g,j)
            e=sub(p,mul(D,beta))
            d=C-A-2*dot(p,beta)+dot(beta,mul(D,beta))
            assert d-dot(e,invmul(sub(H,K),e))==costs[k]-costs[a]
            legal = d>0 or (d==0 and e==(0,0))
            if a!=k:
                stat['positive' if d>0 else 'negative' if d<0 else
                     'zero_ok' if legal else 'zero_bad']+=1
            if legal:
                xx,xy,yy = (e[0]*e[0],e[0]*e[1],e[1]*e[1])
                M=sub(tuple(v/(d or F(1)) for v in (xx,xy,yy)),D)
                t,y=lorentz(M)
                test=above(u,F(0),t,norm2(sub(z,y)))
                ab.append((t,norm2(sub(z,y)),y))
            else:
                test=False
            assert test==(costs[a]<=costs[k])
            stat['congruence']+=1
        if costs[a]!=opt:
            continue
        assert len(ab)==len(sites)
        k=0
        for i,(t,r,y) in enumerate(ab):
            if above(t,r,*ab[k][:2]):
                k=i
        uk,r2,zk=ab[k]
        if r2==0:
            stat['zero_ray']+=1
        assert above(u,F(0),uk,r2)
        for ub,d2,zb in ab:
            assert above(uk,r2,ub,d2)
            # Above and beyond the selected point, direction kept fixed.
            for lam in [F(1),F(5,4),F(3)]:
                vec=tuple(s+lam*e-t for s,e,t in zip(zk,sub(z,zk),zb))
                assert above(uk,r2*lam**2,ub,norm2(vec))
                assert above(uk,r2*(lam*F(17,16))**2,ub,norm2(vec))
                stat['ray_test']+=1

def one_segment(points):
    # Independent residual calculation, directly on raw observations.
    W=sum(w for x,y,w in points)
    xm=sum(w*x for x,y,w in points)/W
    ym=sum(w*y for x,y,w in points)/W
    v=sum(w*(x-xm)**2 for x,y,w in points)
    slope=sum(w*(x-xm)*(y-ym) for x,y,w in points)/v if v else F(0)
    return sum(w*(y-ym-slope*(x-xm))**2 for x,y,w in points)

def reference(points,pen,L,U):
    n=len(points)
    V=[(F(0),-1)]
    for j in range(1,n+1):
        if j<n and points[j-1][0]==points[j][0]:
            V.append(None)
            continue
        options=[]
        for i in range(j):
            if V[i] is None:
                continue
            d=len({x for x,y,w in points[i:j]})
            if L<=d<=U:
                options.append((V[i][0]+pen+one_segment(points[i:j]),i))
        V.append(min(options,default=None))
    return V

def atom_prefix(points):
    i=0
    P=[((F(0),)*3,(F(0),)*2,F(0),F(0),0)]
    while i<len(points):
        x=points[i][0]
        W=S=T=F(0)
        while i<len(points) and points[i][0]==x:
            _,y,w=points[i]
            W+=w
            S+=w*y
            T+=w*y*y
            i+=1
        (a,b,c),(e,f),Q,Z,_=P[-1]
        P.append(((a+W,b+W*x,c+W*x*x),(e+S,f+S*x),Q+S*S/W,Z+T-S*S/W,i))
    return P

def check(points,pen,L=1,U=10**6,deep=False):
    points=[tuple(map(F,p)) for p in points]
    ref=reference(points,pen,L,U)
    P=atom_prefix(points)
    n=len(P)-1
    costs=[None]*(n+1)
    costs[0]=(F(0),-1)
    events=[[] for _ in range(n)]
    def tree(a,b,parent):
        J=set(range(b+max(L,2),min(n,a+U)+1))
        if J-parent:
            events[b].append((list(range(a,b+1)),sorted(J-parent)))
        if a<b:
            c=(a+b)//2
            tree(a,c,J)
            tree(c+1,b,J)
    tree(0,n-1,set())
    seen=Counter()
    def site(i):
        G,g,Q,_,_=P[i]
        return G,g,costs[i][0]-Q
    def upd(j,i):
        v=costs[i][0] if j==i+1 else fit(site(i),P[j][:2])+P[j][2]
        val=(v+pen,i)
        if costs[j] is None or val<costs[j]:
            costs[j]=val
    blocks=[]
    for b in range(n+1):
        if b:
            if L<=1<=U and costs[b-1] is not None:
                upd(b,b-1)
            raw=ref[P[b][4]]
            want=None if raw is None else (raw[0]-P[b][3],raw[1])
            got=None if costs[b] is None else (costs[b][0],P[costs[b][1]][4])
            assert want==got,(want,got,points,pen,b,L,U)
            stat['prefix']+=1
            if b>=2 and L==1 and U>=n:
                blocks.append([b-2])
                while len(blocks)>1 and len(blocks[-1])==len(blocks[-2]):
                    blocks[-2:]=[blocks[-2]+blocks[-1]]
                assert sum(blocks,[])==list(range(b-1))
                alt=[(pen+costs[b-1][0],b-1)]
                for I in blocks:
                    alt.append(min((pen+P[b][2]+fit(site(i),P[b][:2]),i) for i in I))
                assert min(alt)==costs[b]
                stat['stream']+=1
        if b==n:
            break
        for I,J in events[b]:
            for i in I:
                for j in J:
                    assert i<=b<j
                    seen[i,j]+=1
            I=[i for i in I if costs[i] is not None]
            if not I:
                continue
            sites=[site(i) for i in I]
            # Artificial finite sample, tests preservation only, no net bound.
            S=I[::2]
            val={j:min(fit(site(i),P[j][:2]) for i in S) for j in J}
            T=J[::2]
            E={i for i in I if any(fit(site(i),P[t][:2])<val[t] for t in T)}
            if E:
                stat['exception_rectangle']+=1
            for j in J:
                if deep:
                    audit_cone(sites,P[j][:2])
                for i in I:
                    g=fit(site(i),P[j][:2])
                    if g<val[j] and i not in E:
                        assert val[j]-g>max(val[t]-fit(site(i),P[t][:2]) for t in T)
                        stat['reverse_keep']+=1
                    upd(j,i)
            if deep:
                invsites=[(neg(P[j][0]),neg(P[j][1]),-val[j]) for j in J]
                for i in I:
                    q=neg(P[i][0]),neg(P[i][1])
                    for c,j in enumerate(J):
                        assert fit(invsites[c],q)==fit(site(i),P[j][:2])-site(i)[2]-val[j]
                    audit_cone(invsites,q)
    assert seen==Counter((i,j) for j in range(1,n+1) for i in range(j)
                         if max(2,L)<=j-i<=U)
    stat['cases']+=1
    return costs

def layers(points,k):
    n=len(points)
    prev=[F(0)]+[None]*n
    out=[]
    for _ in range(k):
        cur=[None]*(n+1)
        for j in range(2,n+1):
            cur[j]=min((prev[i]+one_segment(points[i:j]) for i in range(j-1)
                        if prev[i] is not None), default=None)
        prev=cur
        out.append(cur[-1])
    return out

def det(M):
    if not M:
        return F(1)
    return sum((-1)**j*a*det([r[:j]+r[j+1:] for r in M[1:]])
               for j,a in enumerate(M[0]))

def high_degree():
    # Weighted Gram-Schmidt residual versus a bordered determinant.
    for d in range(1,6):
        for rep in range(9):
            xs=sorted(rng.sample(range(-20,21),8))
            xs=[F(x)+10**5*(rep%2) for x in xs]
            ws=[F(rng.randrange(1,8),rng.randrange(1,5)) for _ in xs]
            ys=[F(rng.randrange(-6,7),rng.randrange(1,4)) for _ in xs]
            for i in range(8):
                for j in range(i+1,9):
                    def inner(a,b):
                        return sum(a[t]*b[t]*ws[i+t] for t in range(j-i))
                    basis=[]
                    powers=[[x**k for x in xs[i:j]] for k in range(d)]
                    residual=ys[i:j]
                    for col in powers[:j-i]:
                        v=col[:]
                        for q in basis:
                            c=inner(v,q)/inner(q,q)
                            v=[x-c*y for x,y in zip(v,q)]
                        basis.append(v)
                        c=inner(residual,v)/inner(v,v)
                        residual=[x-c*y for x,y in zip(residual,v)]
                    direct=inner(residual,residual)
                    if j-i<d:
                        assert not direct
                        stat['short']+=1
                    else:
                        cols=powers+[ys[i:j]]
                        M=[[inner(v,w) for v in cols] for w in cols]
                        denom=det([r[:-1] for r in M[:-1]])
                        assert denom>0 and direct==det(M)/denom
                        stat['gram']+=1

def extra():
    # A genuinely unsupported segment count, shortest permitted length 2.
    p=[(F(i),F(y),F(1)) for i,y in enumerate([0,0,1,0,1,0])]
    a,b,c=layers(p,3)
    assert (a,b,c)==(F(134,105),F(7,10),F(0)) and a+c<2*b
    for n in range(6,14):
        pts=[(F(i),F(rng.randrange(-4,5)),F(1)) for i in range(n)]
        v=layers(pts,4)
        for k in range(1,5):
            values=[]
            for cuts in combinations(range(2,n-1),k-1):
                seq=(0,)+cuts+(n,)
                if min(y-x for x,y in zip(seq,seq[1:]))>=2:
                    values.append(sum(one_segment(pts[x:y]) for x,y in zip(seq,seq[1:])))
            assert min(values,default=None)==v[k-1]
            stat['fixed_k']+=1
    # Independent enumeration of integer assignments and subset capacities.
    for m,K,cap in [(3,3,1),(4,2,2)]:
        for membership in product(range(1<<K),repeat=m):
            bound=min((K-mask.bit_count())*cap+sum(bool(bits&mask) for bits in membership)
                      for mask in range(1<<K))
            best=0
            for dest in product(range(-1,K),repeat=m):
                if any(d>=0 and not (bits>>d & 1) for bits,d in zip(membership,dest)):
                    continue
                if all(dest.count(d)<=cap for d in range(K)):
                    best=max(best,m-dest.count(-1))
            assert best==bound
            stat['capacity']+=1
    # Negative Gram determinant between nonintegral prefixes.
    l=F(1,2)
    assert l*l*(l*l-1)/12==F(-1,64)
    # Stress-test the weight/angle translation in the constant case.
    for rep in range(400):
        H=F(rng.randrange(8,20))
        h=F(rng.randrange(-11,12))
        sites=[(F(i),F(rng.randrange(-10,11)),F(rng.randrange(-9,10))) for i in range(7)]
        costs=[A-(h-g)**2/(H-G) for G,g,A in sites]
        v=min(costs)
        u,z=lorentz((H,h,-v))
        for idx,(G,g,A) in enumerate(sites):
            ui,zi=lorentz((G,g,-A))
            diff=(u-ui)**2-norm2(sub(z,zi))
            assert u>=ui and diff>=0 and (diff==0)==(costs[idx]==v)
            stat['constant']+=1
    # Delayed switching to the largest ready dyadic blocks in Section 12.
    for u in range(1,1025):
        blocks=[]
        for level in range(u.bit_length()):
            m=1<<level
            at_level=0
            for e in range(m,u+1,m):
                parent_end=e+(m if e//m%2 else 0)
                if (m==1 or e+m<=u) and parent_end+2*m>u:
                    blocks.append((e-m,e))
                    at_level+=1
            assert at_level<=3
        assert [x for l,h in sorted(blocks) for x in range(l,h)]==list(range(u))
        stat['dyadic']+=1

def probe():
    for n in range(1,8):
        for ys in product((0,1),repeat=n):
            for pen in [F(1,10),F(1,2),F(1)]:
                check([(i,y,1) for i,y in enumerate(ys)],pen,deep=(pen==1 and n<=5))
    for rep in range(100):
        x= -40
        data=[]
        for i in range(rng.randrange(7,16)):
            x+=rng.randrange(1,8)
            for _ in range(1+(rng.randrange(5)==0)):
                data.append((x,rng.randrange(-8,9),rng.randrange(1,6)))
        pen=F(rng.randrange(1,25),rng.randrange(1,9))
        check(data,pen,deep=True)
        check(data,pen,3,5)
    v=check([(i,y,1) for i,y in enumerate([0,0,0,1,1])],F(1,10))
    assert v[5]==(F(1,5),3)
    I,Z,e=(F(1),F(0),F(1)),(F(0),)*3,(F(0),)*2
    for h,A in [((F(-1),F(0)),F(0)),(e,F(-1)),(e,F(0))]:
        audit_cone([(I,e,F(0)),(Z,h,A),(I,e,F(0))],(tuple(2*v for v in I),e))
    # Artificial matrices without a DP hypothesis.
    for _ in range(120):
        sites=[]
        for j in range(6):
            G=tuple(F(rng.randint(-4,4)) for i in range(3))
            g=tuple(F(rng.randint(-4,4)) for i in range(2))
            sites.append((G,g,F(rng.randint(-4,4))))
        audit_cone(sites,((F(12),F(1),F(13)),(F(1),F(-2))))
    for name in ['zero_ok','zero_bad','negative','positive','multiple',
                 'zero_ray','exception_rectangle','reverse_keep']:
        assert stat[name]>0
    extra()
    high_degree()
    print('PASS',dict(sorted(stat.items())))

if __name__=='__main__':
    probe()

