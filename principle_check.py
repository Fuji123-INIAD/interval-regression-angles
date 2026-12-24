"""Exact finite checks for principal angles in interval regression. No project imports. Python 3, -I -B."""
from fractions import Fraction as F
from math import comb
from random import Random
from itertools import combinations, product
from collections import Counter
rng=Random(122240)
report=Counter()

def zeros(n,m): return [[F(0) for _ in range(m)] for _ in range(n)]
def eye(n): return [[F(i==j) for j in range(n)] for i in range(n)]
def diag(v): return [[F(x) if i==j else F(0) for j in range(len(v))] for i,x in enumerate(v)]
def add(A,B,s=1): return [[x+s*y for x,y in zip(a,b)] for a,b in zip(A,B)]
def scale(A,s): return [[s*x for x in a] for a in A]
def tr(A): return [list(c) for c in zip(*A)]
def mm(A,B):
    Bt=tr(B)
    return [[sum((x*y for x,y in zip(a,b)),F(0)) for b in Bt] for a in A]
def dot(A,B): return sum((sum(x*y for x,y in zip(a,b)) for a,b in zip(A,B)),F(0))
def sub(A,i,j): return [a[i:j] for a in A[i:j]]
def inv(A):
    n=len(A); M=[list(map(F,a))+b for a,b in zip(A,eye(n))]
    for i in range(n):
        piv=next(k for k in range(i,n) if M[k][i])
        M[i],M[piv]=M[piv],M[i]
        M[i]=[x/M[i][i] for x in M[i]]
        for k in range(n):
            if k!=i and M[k][i]:
                M[k]=[x-M[k][i]*y for x,y in zip(M[k],M[i])]
    return [r[n:] for r in M]
def det(A):
    M=[list(map(F,r)) for r in A]; D=F(1)
    for i in range(len(A)):
        piv=next((k for k in range(i,len(A)) if M[k][i]),None)
        if piv is None: return F(0)
        if piv!=i:
            M[piv],M[i]=M[i],M[piv]; D=-D
        D*=M[i][i]
        for k in range(i+1,len(A)):
            c=M[k][i]/M[i][i]
            M[k]=[x-c*y for x,y in zip(M[k],M[i])]
    return D
def psd(A):
    # all principal minors for the small matrices used here
    return all(det([[A[i][j] for j in J] for i in J])>=0
               for k in range(1,len(A)+1) for J in combinations(range(len(A)),k))
def gram(A,w): return mm(tr(A),mm(diag(w),A))
def weighted(A,w): return [[x*y for y in a] for x,a in zip(w,A)]
def ldl(A):
    n=len(A); L=eye(n); D=[]
    for i in range(n):
        for j in range(i):
            L[i][j]=(A[i][j]-sum(L[i][k]*D[k]*L[j][k] for k in range(j)))/D[j]
        D.append(A[i][i]-sum(L[i][k]**2*D[k] for k in range(i)))
        assert D[-1]>0
    assert mm(mm(L,diag(D)),tr(L))==A
    return L,D
def difference(n,d,h=None):
    T=zeros(n-d,n)
    for i in range(n-d):
        if h is None:
            T[i][i:i+d+1]=[F((-1)**(d-k)*comb(d,k)) for k in range(d+1)]
        else:
            assert d==2
            T[i][i:i+3]=[1/h[i],-1/h[i]-1/h[i+1],1/h[i+1]]
    return T
def realize(T0,w,R,y):
    n=len(w); m=len(T0); d=n-m; p=len(y[0])
    V=mm(T0,y)
    H=add(gram(tr(T0),[1/x for x in w]),R)
    E=[a[:d] for a in T0]
    L,D=ldl(add(H,gram(tr(E),[1/x for x in w[:d]]),-1))
    T=[a+b for a,b in zip(E,L)]; wt=w[:d]+[1/x for x in D]
    assert gram(tr(T),[1/x for x in wt])==H
    X=eye(d); Y=zeros(d,p)
    for i,row in enumerate(T):
        assert row[i] and row[i+d]==1 and not any(row[:i]+row[i+d+1:])
        X.append([-sum(row[t]*X[t][j] for t in range(i,i+d)) for j in range(d)])
        Y.append([V[i][j]-sum(row[t]*Y[t][j] for t in range(i,i+d)) for j in range(p)])
    assert mm(T,X)==zeros(m,d) and mm(T,Y)==V
    assert all(det(X[i:i+d])!=0 for i in range(n-d+1))
    return H,V,X,Y,wt

def cost(X,Y,w):
    if len(X)<=len(X[0]): return F(0)
    B=gram(X,w); c=mm(tr(X),weighted(Y,w))
    return dot(Y,weighted(Y,w))-dot(c,mm(inv(B),c))

def direct(T,w,R,y):
    # independent primal solve, dense system for small examples only
    M=add(diag(w),mm(tr(T),mm(inv(R),T)))
    u=mm(inv(M),weighted(y,w)); e=add(y,u,-1); z=mm(T,u)
    return dot(e,weighted(e,w))+dot(z,mm(inv(R),z)),u
def cssd_direct(h,w,y,rho):
    # independent Hermite energy. Variables are value and slope at every knot.
    n=len(y); M=zeros(2*n,2*n); f=zeros(2*n,len(y[0]))
    for i in range(n):
        M[2*i][2*i]=w[i]; f[2*i]=[w[i]*v for v in y[i]]
    for i,t in enumerate(h):
        r=[-1/t,-F(1,2),1/t,-F(1,2)]; s=[0,-1,0,1]
        for a,b in product(range(4),repeat=2):
            M[2*i+a][2*i+b]+=(12*r[a]*r[b]+s[a]*s[b])/(rho*t)
    val=dot(y,weighted(y,w))-dot(f,mm(inv(M),f))
    return val

def dp(tab,n,fee):
    v=[F(0)]; parent=[]
    for b in range(1,n+1):
        t,a=min((v[a]+fee+tab[a,b],a) for a in range(b))
        v.append(t); parent.append(a)
    return v,parent
def band_tests():
    for d,cssd in [(1,False),(2,False),(3,False),(4,False),(2,True)]:
        for k in range(5):
            n=8+k%3; m=n-d; p=1+k%2
            w=[F(rng.randint(1,5),rng.randint(1,4)) for _ in range(n)]
            y=[[F(rng.randint(-7,7)) for _ in range(p)] for i in range(n)]
            if k==0: y=[[F(4)]*p for _ in range(n)]
            h=[F(rng.randint(1,9),rng.randint(1,8)) for _ in range(n-1)] if cssd else None
            T=difference(n,d,h); rho=F(1+3*k,3)
            R=scale(eye(m),rho)
            if cssd:
                for i in range(m):
                    R[i][i]=rho*(h[i]+h[i+1])/3
                    if i: R[i-1][i]=R[i][i-1]=rho*h[i]/6
            H,V,X,Y,wt=realize(T,w,R,y)
            orig={}; via={}
            for a in range(n):
                for b in range(a+1,n+1):
                    c=cost(X[a:b],Y[a:b],wt[a:b]); q=F(0)
                    ans=F(0)
                    if b-a>d:
                        q=dot(V[a:b-d],mm(inv(sub(H,a,b-d)),V[a:b-d]))
                        local=[r[a:b] for r in T[a:b-d]]
                        ans,u=direct(local,w[a:b],sub(R,a,b-d),y[a:b])
                        if cssd:
                            assert cssd_direct(h[a:b-1],w[a:b],y[a:b],rho)==ans
                            report['Hermite']+=1
                    assert q==ans==c
                    via[a,b]=c; orig[a,b]=ans; report['band intervals']+=1
            for penalty in (F(1,9),F(4),F(700)):
                assert dp(orig,n,penalty)==dp(via,n,penalty)
                report['prefix optima']+=n
            for b in range(d+1,n+1):
                HH,VV,XX,YY,ww=realize([r[:b] for r in T[:b-d]],w[:b],sub(R,0,b-d),y[:b])
                assert (XX,YY,ww)==(X[:b],Y[:b],wt[:b])
                report['stream rebuilds']+=1
    H=add(gram(tr(difference(5,2)),[F(1)]*5),scale(eye(3),10))
    assert inv(H)[0][2]==0
    print('exception H',[[int(x) for x in row] for row in H],'inverse corner',inv(H)[0][2])

def qcoeff(f,k):
    # values on 0..k -> ascending power basis
    nxt=[F(f(t)) for t in range(k+1)]
    out=[F(0)]*(k+1); basis=[F(1)]
    for j in range(k+1):
        for i,b in enumerate(basis): out[i]+=b*nxt[0]
        nxt=[b-a for a,b in zip(nxt,nxt[1:])]
        basis=[(x-j*y)/(j+1) for x,y in zip([F(0)]+basis,basis+[F(0)])]
    return out
def good(U,H,V,eta):
    d=len(H)
    def coeffs(t):
        G=add(H,scale(eye(d),t))
        M=add(G,U); N=add(G,V)
        return qcoeff(lambda x:det([a+b for a,b in zip(scale(M,x+eta**2),U)]+
                                    [a+b for a,b in zip(V,N)]),d)
    if det(H): return min(coeffs(0))>=0
    rows=[coeffs(t) for t in range(2*d+1)]
    def leading(i):
        p=qcoeff(lambda t:rows[t][i],2*d)
        return next((c for c in p if c),F(0))
    return all(leading(i)>=0 for i in range(d+1))

def pivot_columns(X,w):
    J=[]
    for i in range(len(X[0])):
        A=[[r[j] for j in J+[i]] for r in X]
        if det(gram(A,w)): J.append(i)
    return J
def makecost(X,w,y):
    n=len(w); d=len(X[0]); tab={}; grams={}
    for a in range(n+1):
        tab[a,a]=F(0); grams[a,a]=zeros(d,d)
        for b in range(a+1,n+1):
            Z=X[a:b]; W=w[a:b]; Y=y[a:b]; J=pivot_columns(Z,W)
            M=[[r[j] for j in J] for r in Z]
            if J:
                coeff=mm(inv(gram(M,W)),mm(tr(M),weighted(Y,W)))
                E=add(Y,mm(M,coeff),-1)
            else: E=Y
            tab[a,b]=dot(E,weighted(E,W)); grams[a,b]=gram(Z,W)
    return tab,grams

def rectangle(n,eta,grams):
    # no response, no call to cost
    leaves=[]; queries=set()
    def visit(a,b,c,d):
        s=b-a
        if a==c:
            if s==1:
                leaves.append((a,b,c,d,True)); queries.add((a,d)); return
            mid=(a+b)//2
            visit(a,mid,a,mid); visit(a,mid,mid,b); visit(mid,b,mid,b)
            return
        if good(grams[a,b],grams[b,c],grams[c,d],eta):
            leaves.append((a,b,c,d,False))
            queries.update((i,c) for i in range(a,b))
            queries.update((b,j) for j in range(c+1,d+1)); queries.add((b,c))
        elif s==1:
            leaves.append((a,b,c,d,True)); queries.add((a,d))
        else:
            x=(a+b)//2; y=(c+d)//2
            for l,r in ((a,x),(x,b)):
                for u,v in ((c,y),(y,d)): visit(l,r,u,v)
    visit(0,n,0,n)
    return leaves,{q for q in queries if q[0]!=q[1]}
def decode(leaves,query,n,fee,tab,eta):
    observed={q:tab[q] for q in query}; observed.update({(i,i):F(0) for i in range(n+1)})
    starts=[[] for _ in range(n)]; approx={}; vals=[F(0)]+[None]*n; parents=[0]*(n+1)
    for a,b,c,d,single in leaves:
        starts[c].append((a,b,d,single))
        for i,j in product(range(a,b),range(c+1,d+1)):
            assert (i,j) not in approx
            v=observed[i,j] if single else observed[i,c]+observed[b,j]-observed[b,c]
            approx[i,j]=v
            assert abs(v-tab[i,j])<=eta*(tab[i,j]-(F(0) if single else tab[b,c]))
            report['all costs checked']+=1
            report['strict errors']+=int(v!=tab[i,j])
    for c,bucket in enumerate(starts):
        for a,b,d,single in bucket:
            if single: value,i=vals[a]+observed[a,d],a
            else: value,i=min((vals[l]+observed[l,c],l) for l in range(a,b))
            for j in range(c+1,d+1):
                alt=value+fee+(0 if single else observed[b,j]-observed[b,c])
                if vals[j] is None or (alt,i)<(vals[j],parents[j]):
                    vals[j],parents[j]=alt,i
    assert (vals,parents[1:])==dp(approx,n,fee)
    actual=[F(0)]; opt=dp(tab,n,fee)[0]
    for j,i in enumerate(parents[1:],1):
        actual.append(actual[i]+fee+tab[i,j])
        assert opt[j]<=actual[j] and actual[j]*(1-eta)<=opt[j]*(1+eta)
        report['rectangle optima']+=1
        report['changed cost optima']+=int(opt[j]!=actual[j])
    report['observed']+=len(query)
    report['available']+=n*(n+1)//2

def angle_tests():
    for d,k in product((1,2,3),range(5)):
        n=16 if k!=4 else 32
        w=[F(1) if k==0 else F(2)**rng.randint(-9,10) for i in range(n)]
        X=[[F(i+1)**j for j in range(d)] for i in range(n)]
        if k==1: X=[[F(rng.randint(-4,4)) for j in range(d)] for i in range(n)]
        if k==2: X=[[F(i%2)]*d if i%5 else [F(0)]*d for i in range(n)]
        if k==3:
            X=[[F(i)**j for j in range(d)] for i in [-10**6]+list(range(1,n-1))+[10**6]]
        y=[[F(rng.randint(-3,3)) for _ in range(2)] for i in range(n)]
        tab,g=makecost(X,w,y)
        for eta in (F(1,4),F(1,2)):
            leaves,q=rectangle(n,eta,g)
            decode(leaves,q,n,F(61),tab,eta)
            report['nonsingle rectangles']+=sum(a+1<b for a,b,_,_,_ in leaves)
    # all column orientations allowed. Compare characteristic-polynomial decision
    # with a direct, larger symmetric block test when H is positive definite.
    for d in (1,2,3):
        for _ in range(36):
            A,B,Z=([ [F(rng.randint(-3,3)) for _ in range(d)] for k in range(2)] for _ in range(3))
            H=add(eye(d),mm(tr(Z),Z)); e=F(rng.randint(1,5),6)
            AA=add(eye(2),mm(A,mm(inv(H),tr(A))))
            BB=add(eye(2),mm(B,mm(inv(H),tr(B))))
            AB=mm(A,mm(inv(H),tr(B)))
            big=[a+b for a,b in zip(scale(AA,e),AB)]+[a+b for a,b in zip(tr(AB),scale(BB,e))]
            assert good(mm(tr(A),A),H,mm(tr(B),B),e)==psd(big)
            report['PSD tests']+=1
    # threshold equality and singularity
    assert good([[F(1)]],[[F(1)]],[[F(1)]],F(1,2))
    assert not good([[F(1)]],[[F(0)]],[[F(1)]],F(1,2))
    assert good(diag([1,0]),zeros(2,2),diag([0,1]),F(1,4))
def inverse_impulse(d, L, N, rho=F(0)):
    # Unit q with all larger intervals zero, computed from actual inverse blocks.
    H=add(gram(tr(difference(L+2*N,d)),[F(1)]*(L+2*N)),scale(eye(L+2*N-d),rho))
    M=zeros(N,N)
    for w in range(2*N-1):
        r=L-d+w
        Z=inv(sub(H,0,r))
        assert Z[0][-1]
        for s in range(max(0,w-N+1),min(N,w+1)):
            t=w-s
            if w==0: M[0][0]=F(1); continue
            M[s][t]=-sum(M[a][b]*Z[s-a][r-1-(t-b)] for a in range(s+1)
                         for b in range(t+1))/Z[0][-1]
    return M

def oracle_tests():
    for L in range(3,18):
        M=inverse_impulse(2,L,5)
        assert M[4]==[F(0)]*5 and tr(M)[4]==[F(0)]*5
        if L==7:
            assert [det(sub(M,0,i)) for i in (2,3,4)]==[F(1,14),-F(325,1053696),F(25,1416167424)]
        for s,t in product(range(5),repeat=2):
            ans=F(0)
            for a in range(min(s+1,4)):
                for b in range(min(t+1,4)):
                    x=s-a; y=t-b
                    ans+=M[a][b]*(x+1)*(x+2)*(y+1)*(y+2)*(3*(L+s+t-1)*(L-2+a+b)+2*x*y)
            assert ans==(0 if s+t else 12*(L-1)*(L-2))
            report['inverse identities']+=1

if __name__=='__main__':
    band_tests()
    angle_tests()
    oracle_tests()
    print('PASS')
    for k,v in sorted(report.items()): print(k,v)

# Rotation check. All projections are evaluated on Gram entries.
def rotations(H,d):
    m=len(H)
    X={(i,j):inv(sub(H,i,j+1)) for i in range(m) for j in range(i,m)}
    def outerM(i,j):
        M=zeros(m,m)
        if i==j:
            for k in range(m):
                M[k][i]+=H[k][i]/2
                M[i][k]+=H[i][k]/2
            return M
        D=H
        if j>i+1:
            C=[r[i+1:j] for r in H]
            D=add(H,mm(mm(C,X[i+1,j-1]),tr(C)),-1)
        assert D[i][j]
        for k in range(i+1):
            for t in range(j,m):
                M[k][t]=M[t][k]=(D[k][j]*D[t][i]-D[k][i]*D[t][j])/(2*D[i][j])
        return M
    M={ij:outerM(*ij) for ij in X}
    ans={}
    for i,j in X:
        D=M[i,j]
        for key,c in [((i-1,j),-1),((i,j+1),-1),((i-1,j+1),1)]:
            if key in M: D=add(D,M[key],c)
        for (a,b),W in X.items():
            assert dot(W,sub(D,a,b+1))==int((a,b)==(i,j))
            report['rotation measurements']+=1
        C=[r[j:] for r in D[:i+1]]
        if i==j: C[i][0]/=2
        assert all(not any(r) for r in C[:max(0,i-d-1)])
        assert all(not any(r[d+2:]) for r in C)
        piv=pivot_columns(C,[F(1)]*len(C))
        assert len(piv)<=4
        if i>=3 and j<=m-4 and i<j and d>=2:
            assert det([r[:4] for r in C[-4:]])!=0
            report['rotation four minors']+=1
        ans[i,j]=D
    return ans,X

def row_decode(D,X,m):
    for p in (2,3):
        b=p+1
        V=[[F(rng.randint(-4,4)) for _ in range(p)] for _ in range(m)]
        G=mm(V,tr(V))
        q={(i,j):dot(sub(G,i,j+1),Z) for (i,j),Z in X.items()}
        # Small test: allow p=3 below the safe length only for the concrete sample.
        missing={(i,j) for i,j in X if (i+1)%b==0 and j>=i+b and j<=m-4 and (p==2 or j%2==0)}
        known=zeros(m,m)
        for ij in set(X)-missing: known=add(known,scale(D[ij],q[ij]))
        for i in sorted({i for i,j in missing},reverse=True):
            A=list(range(i,i-b,-1)); AA=[[known[k][l] for l in A] for k in A]
            J=pivot_columns(AA,[F(1)]*b)
            e=next(u for u in range(b) if u not in J)
            w=[F(k==e) for k in range(b)]
            if J:
                P=[[AA[k][l] for l in J] for k in J]
                v=mm(inv(P),[[AA[k][e]] for k in J])
                for k,z in zip(J,v): w[k]=-z[0]
            assert not any(mm([w],AA)[0])
            prod=lambda Y:mm([w],[Y[k][i+1:] for k in A])[0]
            keys=sorted(ij for ij in missing if ij[0]==i)
            rows=[prod(D[key]) for key in keys]
            u=mm(inv(mm(rows,tr(rows))),mm(rows,[[x] for x in prod(known)]))
            for key,c in zip(keys,u):
                assert q[key]==-c[0]
                known=add(known,scale(D[key],-c[0]))
                report['row decoded '+str(p)]+=1
        assert known==G

def rotation_tests():
    for d in range(1,6):
        m=10
        x=[F(i*i+3*i-11) for i in range(m+d)]
        T=zeros(m,m+d)
        for i in range(m):
            for k in range(i,i+d+1):
                den=F(1)
                for j in range(i,i+d+1):
                    if j!=k: den*=x[k]-x[j]
                T[i][k]=1/den
        H=gram(tr(T),[F(rng.randint(1,7)) for i in x])
        rotations(H,d)
    m=18
    H=gram(tr(difference(m+2,2)),[F(1)]*(m+2))
    D,X=rotations(H,2)
    row_decode(D,X,m)
if __name__=='__main__':
    rotation_tests()
    print('PASS rotation and decoding', {k:v for k,v in report.items() if k.startswith(('row','rotation'))})

def singular_cross():
    # Central, left and right fits can have different null spaces.
    rr=Random(122272)
    for d in (1,2,3):
        for k in range(6):
            n=10
            X=[[F(rr.randint(-1,1)) if i%(d+1)>j or (k+i)%7==1 else F(0)
                for j in range(d)] for i in range(n)]
            y=[[F(rr.randint(-7,7)),F(rr.randint(-7,7))] for i in range(n)]
            w=[F(rr.randint(1,7)) for i in range(n)]
            tab,grams=makecost(X,w,y)
            coef={}
            for a in range(n+1):
                for b in range(a,n+1):
                    C=zeros(d,2)
                    if a<b:
                        T=X[a:b]; J=pivot_columns(T,w[a:b])
                        if J:
                            R=[[r[t] for t in J] for r in T]
                            V=mm(inv(gram(R,w[a:b])),mm(tr(R),weighted(y[a:b],w[a:b])))
                            for t,row in zip(J,V): C[t]=row
                    coef[a,b]=C
            for a,b,c,z in combinations(range(n+1),4):
                H=grams[b,c]
                if det(H):continue
                left=add(coef[a,c],coef[b,c],-1)
                right=add(coef[b,z],coef[b,c],-1)
                L=tab[a,c]+tab[b,z]-tab[b,c]-2*dot(mm(H,left),right)
                C=tab[a,z]
                assert 0<=L<=C
                report['singular L']+=1
                eta=F(2,3)
                if good(grams[a,b],H,grams[c,z],eta):
                    assert C-L<=eta**2*(C-tab[b,c])
                    report['singular good']+=1
                    if C>L:report['singular strict']+=1
    assert report['singular strict']
if __name__=='__main__':
    singular_cross()
    print('PASS singular cross', {k:v for k,v in report.items() if k.startswith('singular')})
