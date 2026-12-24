"""Exact lower envelopes over an ordered infinitesimal. No future query box.
Face chains and edge clipping use shared vertex references at each merge.
It uses a persistent AVL for the actual point location. Run with -I -B.
"""
from fractions import Fraction as F
from bisect import bisect_right
from collections import Counter, defaultdict
from functools import total_ordering
from itertools import groupby
from random import Random

def plus(a,b):
    if len(a)<len(b): a,b=b,a
    return tuple(x+y for x,y in zip(a,b))+a[len(b):]
def minus(a,b):
    return plus(a,tuple(-x for x in b))
def mul(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                if y: c[i+j]+=x*y
    return tuple(c)
def sg(a):
    for x in a:
        if x: return 1 if x>0 else -1
    return 0

@total_ordering
class Height:
    __slots__=('n','d')
    def __init__(self,n,d=(1,)):
        k=sg(d)
        assert k
        self.n,self.d=(n,d) if k>0 else (minus((),n),minus((),d))
    def cmp(self,b):
        return sg(minus(mul(self.n,b.d),mul(b.n,self.d)))
    def __eq__(self,b): return self.cmp(b)==0
    def __lt__(self,b): return self.cmp(b)<0
    def mid(self,b):
        return Height(plus(mul(self.n,b.d),mul(b.n,self.d)),mul((2,),mul(self.d,b.d)))
lo=Height((-1,),(0,0,0,0,1))
hi=Height((1,),(0,0,0,0,1))

class Line:
    """x=(a*y+b)/d. Winner i on the left and j on the right."""
    __slots__=('i','j','a','b','d')
    def __init__(self,planes,i,j):
        p,q=planes[i],planes[j]
        self.i,self.j=i,j
        self.a=minus(q[1],p[1])
        self.b=minus(q[2],p[2])
        self.d=minus(p[0],q[0])
        assert sg(self.d)>0
    def diff(self,f):
        return (minus(mul(self.a,f.d),mul(f.a,self.d)),
                minus(mul(self.b,f.d),mul(f.b,self.d)))
    def cmp(self,f,y):
        a,b=self.diff(f)
        return sg(plus(mul(a,y.n),mul(b,y.d)))
    def cross(self,f):
        a,b=self.diff(f)
        return Height(minus((),b),a)
    def left_of(self,x,y):
        return sg(plus(mul(self.a,y.n),mul(minus(self.b,mul((x,),self.d)),y.d)))<0

def bottom(P,indices):
    stack=[]
    for i in indices:
        while len(stack)>=2:
            if Line(P,stack[-2],stack[-1]).cmp(Line(P,stack[-1],i),lo)<0: break
            stack.pop()
        stack.append(i)
    return stack

def diagram(P,idx,counts):
    if len(idx)==1: return []
    m=len(idx)//2
    left,right=idx[:m],idx[m:]
    high=set(left)
    old=[diagram(P,left,counts),diagram(P,right,counts)]
    chains=defaultdict(list)
    links=defaultdict(dict)
    for sub in old:
        # Heights at one vertex are the same object. Distinct vertices can
        # have equal y coordinates. Identity is used only as a pointer.
        for e,l,h in sub:
            for key in ((e.i,1),(e.j,-1)):
                assert id(l) not in links[key]
                links[key][id(l)]=(l,e,h)
    for key,edges in links.items():
        a=min(row[0] for row in edges.values())
        while id(a) in edges:
            _,e,b=edges.pop(id(a))
            chains[key].append((e,b))
            a=b
        assert not edges
    at=Counter()
    cuts=defaultdict(list)
    start=bottom(P,idx)
    i,j=next((i,j) for i,j in zip(start,start[1:]) if i in high and j not in high)
    seam=[]
    y=yl=lo
    s=Line(P,i,j)
    while y<hi:
        bound=[]
        top=hi
        for face in (i,j):
            for side in (-1,1):
                key=face,side
                ll=chains[key]
                if not ll: continue
                while at[key]<len(ll) and ll[at[key]][1]<=y:
                    at[key]+=1
                    counts['pointer']+=1
                e,t=ll[at[key]]
                top=min(top,t)
                bound.append((e,side,face))
        best=top
        moved=None
        for e,side,face in bound:
            if s.cmp(e,best)*side>0:
                best=s.cross(e)
                moved=e,face
        assert y<best
        y=best
        if moved is not None:
            e,face=moved
            cuts[e].append(y)
            seam.append((s,yl,y))
            counts['cross']+=1
            new=e.j if face==e.i else e.i
            if face==i: i=new
            else: j=new
            s=Line(P,i,j)
            yl=y
    seam.append((s,yl,hi))
    out=seam[:]
    for sign,sub in zip((-1,1),old):
        # Propagate the side on the old graph. Frame vertices have their own
        # identity, even though their y is the shared lo/hi sentinel.
        adj=defaultdict(list)
        state={}
        todo=[]
        def record(key,value):
            if key in state: assert state[key]==value
            else: state[key]=value; todo.append(key)
        def point(e,y): return (id(e),id(y)) if y is lo or y is hi else id(y)
        for e,l,h in sub:
            left,right=point(e,l),point(e,h)
            if l is lo: record(left,e.cmp(seam[0][0],lo))
            if h is hi: record(right,e.cmp(seam[-1][0],hi))
            parity=-1 if len(cuts[e])%2 else 1
            adj[left].append((right,parity))
            adj[right].append((left,parity))
        while todo:
            v=todo.pop()
            assert state[v]
            for u,parity in adj[v]: record(u,state[v]*parity)
        assert len(state)==len(adj)
        counts['vertices_classified']+=len(state)
        for e,l,h in sub:
            side=state[point(e,l)]
            ends=[l]+cuts[e]+[h]
            for a,b in zip(ends,ends[1:]):
                assert a<b
                if side==sign: out.append((e,a,b))
                side=-side
    assert len(out)<=3*len(idx)
    return out

# Functional AVL. The x-order for comparison is fixed within one open band.
def height(t): return 0 if t is None else t[3]
def node(l,e,r): return (l,e,r,1+max(height(l),height(r)))
def balance(l,e,r):
    if height(l)>height(r)+1:
        a,f,b,_=l
        if height(a)>=height(b): return node(a,f,node(b,e,r))
        c,g,d,_=b
        return node(node(a,f,c),g,node(d,e,r))
    if height(r)>height(l)+1:
        a,f,b,_=r
        if height(b)>=height(a): return node(node(l,e,a),f,b)
        c,g,d,_=a
        return node(node(l,e,c),g,node(d,f,b))
    return node(l,e,r)
def change(t,e,y,add):
    if t is None:
        assert add
        return node(None,e,None)
    l,f,r,_=t
    c=e.cmp(f,y)
    if c<0: return balance(change(l,e,y,add),f,r)
    if c>0: return balance(l,f,change(r,e,y,add))
    assert not add and e is f
    if not l: return r
    if not r: return l
    k=r
    while k[0]: k=k[0]
    return balance(l,k[1],change(r,k[1],y,False))

class Envelope:
    def __init__(self,planes,counts=None):
        self.raw=tuple(planes)
        assert self.raw
        if counts is None: counts=Counter()
        P=[((a,i),(b,i*i),(c,i**3)) for i,(a,b,c) in enumerate(planes,1)]
        idx=sorted(range(len(P)),key=lambda i:P[i][0],reverse=True)
        self.first=idx[0]
        edges=diagram(P,idx,counts)
        visible={self.first}
        ev=[(lo,None,False),(hi,None,False)]
        for e,l,h in edges:
            visible.update((e.i,e.j))
            ev.extend(((l,e,True),(h,e,False)))
        counts['empty']+=len(P)-len(visible)
        events=[(y,list(g)) for y,g in groupby(sorted(ev,key=lambda t:t[0]),key=lambda t:t[0])]
        self.ys=[]; self.roots=[]
        root=prev=None
        for k,(y,group) in enumerate(events):
            for _,e,add in group:
                if e and not add: root=change(root,e,prev,False)
            if k==len(events)-1:
                assert root is None
                break
            prev=y.mid(events[k+1][0])
            for _,e,add in group:
                if add: root=change(root,e,prev,True)
            self.ys.append(y); self.roots.append(root)
        counts['built']+=1
        counts['bands']+=len(self.ys)
    def query(self,x,y):
        Y=Height((y,0,0,1))
        k=bisect_right(self.ys,Y)-1
        assert k>=0 and Y<hi
        t=self.roots[k]
        i=self.first
        while t:
            if t[1].left_of(x,Y):
                i=t[1].j
                t=t[2]
            else:
                t=t[0]
        a,b,c=self.raw[i]
        return a*x+b*y+c,i

def test():
    rng=Random(721)
    count=Counter()
    cases=[[(0,0,3)]*9,[(0,0,i) for i in range(8)],
           [(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,0),(0,0,1)],
           [(i,i*i,-i**3) for i in range(-5,6)],
           [(1,0,2),(1,0,2),(0,0,2),(0,0,3),(0,1,2),(-1,1,2)]]
    for k in range(90):
        cases.append([tuple(rng.randint(-2,2) for _ in range(3)) for _ in range(1+k%24)])
    for planes in cases:
        env=Envelope(planes,count)
        # These points first enter the computation after the diagram is built.
        pts=[(10**60,-10**120),(-10**95,10**95),(0,0),(1,0),(0,1)]
        pts.extend((F(rng.randint(-20,20),3),F(rng.randint(-20,20),5)) for _ in range(25))
        for x,y in pts:
            v,i=env.query(x,y)
            vals=[a*x+b*y+c for a,b,c in planes]
            assert v==min(vals)==vals[i],(planes,x,y,i,vals)
            count['queries']+=1
            count['ties']+=vals.count(v)>1
    print('planes',dict(sorted(count.items())))
if __name__=='__main__':
    test()
