"""Causal exact-rational regression audit. The consumer only accepts one row.
No files written. From the repository root, run python3 -IB -X utf8 stream_order.py
"""
from fractions import Fraction as F
from collections import Counter
from random import Random
from runpy import run_path
G=run_path('stream_planes.py')
Envelope=G['Envelope']
add,sub,mul,sg=map(G.get,('plus','minus','mul','sg'))
zero=(0,0,0,0,0,0)

def moments(row):
    w,a,b,y=row
    if isinstance(y,tuple): # isotropic 2-coordinate regression = two constants
        c,d=y
        return (w,0,w,w*c,w*d,w*(c*c+d*d)),0
    if a==b==0: return zero,w*y*y
    return (w*a*a,w*a*b,w*b*b,w*a*y,w*b*y,w*y*y),0

def fit(h):
    a,b,c,r,s,q=h
    det=a*c-b*b
    assert det>=0
    if det: x,y=F(r*c-s*b,det),F(a*s-b*r,det)
    elif a: x,y=F(r,a),0
    elif c: x,y=0,F(s,c)
    else: x=y=0
    assert a*x+b*y==r and b*x+c*y==s
    return q-x*r-y*s,x,y

def fullcost(h):
    # Separate residual evaluation for the quadratic oracle.
    a,b,c,r,s,q=h
    if not a: return q-F(s*s,c) if c else q
    z=a*c-b*b
    return q-F(r*r,a)-(F((a*s-b*r)**2,a*z) if z else 0)

def good(h,u,v,theta):
    # det of shifted Gram, numerator of (G+U)^-1 U.
    def data(u):
        a,b,c=(h[k]+u[k] for k in range(3))
        e,f,g=u[:3]
        return (a*c-b*b,a+c,1),((c*e-b*f,e),(c*f-b*g,f),(a*f-b*e,f),(a*g-b*f,g)),e*g-f*f
    d,p,du=data(u)
    e,q,dv=data(v)
    de=mul(d,e)
    tr=()
    for a,b in zip(p,(q[0],q[2],q[1],q[3])):
        tr=add(tr,mul(a,b))
    return sg(sub(mul((2*theta,),de),tr))>=0 and sg(add(
        mul((theta,),sub(mul((theta,),de),tr)),(du*dv,)))>=0

class Stats:
    def __init__(self):
        self.pref=[zero]
        self.shift=[0]
    def push(self,row):
        m,s=moments(row)
        self.pref.append(tuple(a+b for a,b in zip(self.pref[-1],m)))
        self.shift.append(self.shift[-1]+s)
    def block(self,i,t):
        assert 0<=i<=t<len(self.pref),('unread',i,t)
        return tuple(a-b for a,b in zip(self.pref[t],self.pref[i]))
    def cost(self,i,t):
        return fit(self.block(i,t))[0]

class Groups:
    def __init__(self,K):
        self.K=K
        self.tab={1<<k:{} for k in range(K.bit_length())}
    def insert(self,i,num,A):
        for l,d in self.tab.items():
            key=num//l
            d.pop(key-4,None)
            s=d.setdefault(key,[])
            if not s or A[i]-A[s[-1][0]]>F(l,self.K): s.append([i,i])
            else: s[-1][1]=i
            assert len(s)<=2*self.K+1
    def take(self,num):
        out=set()
        for l,d in self.tab.items():
            for z in ([0,1,2,3] if l==1 else [2,3]):
                out.update(last for first,last in d.get(num//l-z,[]))
        return sorted(out)

class Unit:
    def __init__(self,D,base,num,s,res,chosen):
        self.D=D
        self.s=s
        self.base=base
        self.bound=chosen+list(range(s,s+res+1))
        self.end=s+res
        self.root=1<<(len(self.bound)-2).bit_length()
        self.P=len(chosen)
        self.cache={}
        self.split=set()
        self.seen=set()
        self.calls=Counter()
        self.assign={}
        self.partial=0
        # Independent reconstruction of groups, checking the snapshot.
        A=D.A
        brute=set()
        for l in D.groups.tab:
            for offset in ([0,1,2,3] if l==1 else [2,3]):
                key=num//l-offset
                block=[i for i in range(base,s) if D.nums[i]//l==key]
                if block:
                    first=last=block[0]
                    for i in block[1:]:
                        if A[i]-A[first]>F(l,D.K):
                            brute.add(last)
                            first=i
                        last=i
                    brute.add(last)
        assert sorted(brute)==chosen
        for i in range(base,s):
            j=next(x for x in chosen if x>=i)
            self.assign[i]=j
        self.loss=s-base-len(chosen)
        C=D.c
        C['dropped']+=self.loss
        C['units']+=1
        C['reserved']+=self.root
    def prepare(self,i,j,w,t):
        b=self.bound
        D=self.D
        h=D.block(b[i+w],b[j])
        c,x,y=fit(h)
        a,g,d=h[:3]
        D.c['singular_build']+=(a*d==g*g)
        f=1/(1-D.theta)
        planes=[]
        for k in range(i,i+w):
            start=b[k]
            assert start<t and b[j]<t
            L,p,q=fit(D.block(start,b[j]))
            dx,dy=p-x,q-y
            planes.append((-2*f*(a*dx+g*dy),-2*f*(g*dx+d*dy),D.A[start]+1+f*(L-c)))
        env=Envelope(planes,D.c)
        return env,c,x,y,b[i+w],b[j]
    def query(self,t):
        b=self.bound
        D=self.D
        theta=D.theta
        col=self.P+t-1-self.s
        assert b[col]+1==t and t<=self.end
        got={}
        candidates=[]
        def direct(k):
            r=b[k]
            assert r not in got
            got[r]=D.A[r]+1+D.cost(r,t)
            candidates.append((got[r],r))
        def go(i,j,w):
            key=(i,j,w)
            self.seen.add(key)
            self.calls[key]+=1
            assert self.calls[key]<=w and j<=col<j+w
            if w==1:
                direct(i)
                return
            z=w//2
            if i==j:
                if col<i+z: go(i,i,z)
                else:
                    go(i,i+z,z)
                    go(i+z,i+z,z)
                return
            assert i+w<=j and b[j]<t
            if key not in self.split:
                if good(D.block(b[i+w],b[j]),D.block(b[i],b[i+w]),D.block(b[j],t),theta):
                    if key not in self.cache:
                        self.cache[key]=self.prepare(i,j,w,t)
                        if t>b[j]+1: D.c['late_activation']+=1
                    env,c,x,y,l,r=self.cache[key]
                    right,u,v=fit(D.block(l,t))
                    val,who=env.query(u-x,v-y)
                    cand=val+right/(1-theta)
                    candidates.append((cand,b[i+who]))
                    D.c['geom_query']+=1
                    for pos in range(i,i+w):
                        a=b[pos]
                        assert a not in got
                        aa,bb,cc=env.raw[pos-i]
                        keyval=aa*(u-x)+bb*(v-y)+cc+right/(1-theta)
                        got[a]=keyval
                        assert keyval>=cand
                        if pos==i+who: assert keyval==cand
                        # Direct original L from the unscaled normal equations.
                        left,p,q=fit(D.block(a,r))
                        h0,h1,h2=D.block(l,r)[:3]
                        L=left+right-c-2*((p-x)*(h0*(u-x)+h1*(v-y))+(q-y)*(h1*(u-x)+h2*(v-y)))
                        true=D.cost(a,t)
                        assert 0<=true-L<=theta*(true-c)
                        assert keyval==D.A[a]+1+L/(1-theta)
                        D.c['good_edges']+=1
                        D.c['strict_L']+=L<true
                    return
                self.split.add(key)
                if key in self.cache:
                    self.partial+=1
                    D.c['switch']+=1
                    if self.loss: D.c['switch_with_drop']+=1
                    del self.cache[key]
            qj=j if col<j+z else j+z
            go(i,qj,z)
            go(i+z,qj,z)
        go(0,0,self.root)
        assert sorted(got)==b[:col+1]
        for i,r in self.assign.items():
            old=D.cost(i,t)
            assert i<=r<self.s and D.cost(r,t)<=old
            assert D.A[r]-D.A[i]<=F(2,D.K)*(1+old)
        return min(candidates)
    def finish(self,t):
        if t<self.end: self.D.c['truncated']+=1
        # Complete only retrospectively, with zero rows on all unused positions.
        b=self.bound
        D=self.D
        def at(k): return min(t,b[min(k,len(b)-1)])
        visited=set()
        def rec(i,j,w):
            visited.add((i,j,w))
            if w==1: return
            z=w//2
            if i==j:
                rec(i,i,z); rec(i,i+z,z); rec(i+z,i+z,z)
            elif not good(D.block(at(i+w),at(j)),D.block(at(i),at(i+w)),
                          D.block(at(j),at(j+w)),D.theta):
                for ii in (i,i+z):
                    for jj in (j,j+z): rec(ii,jj,z)
        rec(0,0,self.root)
        assert self.seen<=visited
        D.c['dynamic_nodes']+=len(self.seen)
        D.c['static_nodes']+=len(visited)
        D.c['node_calls']+=sum(self.calls.values())
        D.c['completed_width']+=sum(w for i,j,w in visited)

class Online(Stats):
    def __init__(self,K,mode,warm,c):
        super().__init__()
        self.K=K
        self.theta=F(1,1<<((K.bit_length())//2*2))
        assert self.theta<=F(1,K)
        self.mode=mode
        self.warm=warm
        self.c=c
        self.A=[0]; self.P=[0]; self.par=[None]
        self.F=[0]; self.Fo=[0]; self.nums=[]
        self.base=self.u=self.num=0
        self.unit=None
        self.groups=Groups(K)
        self.length=1
    def consume(self,row):
        t=len(self.pref)
        self.push(row)
        if self.cost(self.u,t)>1:
            self.u=t-1
            self.num+=1
        if self.num==self.K:
            if self.unit: self.unit.finish(t-1)
            self.unit=None
            self.length=1
            self.num=0
            self.base=t-1
            self.groups=Groups(self.K)
            self.c['forced']+=1
        self.nums.append(self.num)
        if t>self.warm and (not self.unit or self.unit.end<t):
            if self.unit: self.unit.finish(t-1)
            old=self.groups.take(self.num)
            res=self.K if self.mode=='fixed' else self.length
            if self.mode!='fixed' and t==self.warm+1: res=min(self.K*self.K.bit_length(),t-self.base)
            self.length=min(2*res,self.K*self.K.bit_length())
            self.unit=Unit(self,self.base,self.num,t-1,res,old)
        self.groups.insert(t-1,self.num,self.A)
        if t>self.warm:
            candidate=self.unit.query(t)
            direct=(self.A[self.u]+1+self.cost(self.u,t),self.u)
            val,r=min(candidate,direct)
            assert val<=min(self.A[i]+(1+F(4,self.K))*(1+self.cost(i,t)) for i in range(self.base,t))
        # Quadratic reference, kept separate from all geometry and groups.
        costs=[fullcost(self.block(i,t)) for i in range(t)]
        best,parent=min((self.F[i]+1+v,i) for i,v in enumerate(costs))
        self.F.append(best)
        self.Fo.append(min(self.Fo[i]+1+costs[i] for i in range(self.base,t)))
        if t<=self.warm: val,r=best,parent
        self.P.append(self.P[r]+1+self.cost(r,t))
        self.A.append(max(self.A[-1],val))
        self.par.append(r)
        assert self.F[t]<=self.P[t]<=self.A[t]<=(1+F(4,self.K))*self.Fo[t]
        assert self.Fo[t]<=(1+F(2,self.K))*self.F[t]
        assert self.A[t]<=self.A[self.u]+2
        x=t; total=0
        while x:
            q=self.par[x]
            assert 0<=q<x
            total+=1+fullcost(self.block(q,x))+self.shift[x]-self.shift[q]
            x=q
        assert total==self.P[t]+self.shift[t]
        self.c['prefixes']+=1
        self.c['strict_P']+=self.P[t]>best
        self.c['zero_shift']+=self.shift[-1]!=self.shift[-2]
        self.c['forced_cost']+=self.Fo[t]>best
        self.c['monotonized']+=self.A[t]>val
        return total,r
    def close(self):
        if self.unit: self.unit.finish(len(self.P)-1)

def source(kind,seed,length):
    rng=Random(seed)
    for t in range(1,length+1):
        w=rng.choice([1,2,3,32,256])
        y=F(rng.randint(-6,6),rng.choice([9,25,75]))
        if kind=='const2': yield w,1,0,(y,F((t//15)%3,8))
        elif kind=='rank':
            a,b=rng.choice([(1,0),(1,0),(0,1),(0,0),(1,t//11)])
            yield w,a,b,y
        elif kind=='flat': yield 1,1,0,0
        elif kind=='step': yield 1,1,t,F((t//10)%3,1)+y/20
        elif kind=='jump': yield 2,1,t,(-1)**t*5
        elif kind=='delay': yield (10**14 if t%19==0 else 1),1,t//5,y/3
        elif kind=='line': yield w,1,t,y/5
        else: raise ValueError(kind)

def test():
    c=Counter()
    for j,kind in enumerate(('flat','line','rank','const2','step','jump','delay')):
        for mode,K in (('fixed',16),('grow',32)):
            warm=(0 if mode=='fixed' or j%2==0 else 23)
            d=Online(K,mode,warm,c)
            # The generator is never passed to d. No length or look-ahead.
            for row in source(kind,983+j,113+2*j):
                d.consume(row)
            if kind=='line' and mode=='fixed':
                # Publishing exact parents through 59 and reusing the private
                # cost at 60 would misreport the cost of the returned chain.
                assert d.par[60]==58
                bad=d.P[60]-(d.F[58]+1+d.cost(58,60))
                assert bad==d.P[58]-d.F[58]>0
                print('mixed-history excess',bad)
            d.close()
    for k in ('strict_P','strict_L','switch_with_drop','forced','truncated','zero_shift',
              'singular_build','late_activation','dropped','geom_query'):
        assert c[k],(k,c)
    print('online',dict(sorted(c.items())))
if __name__=='__main__':
    test()
