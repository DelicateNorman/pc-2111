"""Exact checks for PC-2111. Standard library only."""
from fractions import Fraction as F
from math import floor
from itertools import product

def require(b):
    if not b: raise ArithmeticError("certificate rejected")

def reject(fn):
    try: fn()
    except ArithmeticError: return
    raise RuntimeError("changed certificate passed")

def routing(n,sign=1,read_sign=-1):
    # Partial trace of the restored pair on every |x><x'|.
    # Both shifted labels in ket and bra must match.
    for x,z in product(range(n),repeat=2):
        match=sum((i+x-j-z)%n==0 and (i+sign*x-j-sign*z)%n==0
                  for i,j in product(range(n),repeat=2))
        require(F(match,n)==1)
    for r,x in product(range(n),repeat=2):
        require((r+x+read_sign*r)%n==x)

def chsh():
    # Phi+ with Z,X and (5Z +/- 12X)/13 has these correlators.
    c=[[F(5,13),F(5,13)],[F(12,13),-F(12,13)]]
    return {(x,y,a,b):(1+(-1)**(a+b)*c[x][y])/4
            for x,y,a,b in product(range(2),repeat=4)}

def score(p):
    # A fair coin decides whether to accept unconditionally or play CHSH.
    return F(1,2)+sum(t for (x,y,a,b),t in p.items() if a^b==x*y)/8

def signed_expansion(p):
    # All-default index 0000. Build direction vectors using only switches.
    base=(0,)*4
    def switch(*labels): return tuple(int(j in labels) for j in range(4))
    w={j:F(0) for j in product(range(2),repeat=4)}
    w[base]=F(1)
    for k in range(4):
        z=sum(p[k,0,1,b] for b in range(2)) if k<2 else sum(p[0,k-2,a,1] for a in range(2))
        w[switch(k)]+=z
        w[base]-=z
    for x,y in product(range(2),repeat=2):
        z=p[x,y,1,1]
        w[switch(x,y+2)]+=z
        w[switch(x)]-=z
        w[switch(y+2)]-=z
        w[base]+=z
    return w

def table(w):
    return {(x,y,a,b):sum(t for j,t in w.items() if j[x]==a and j[2+y]==b)
            for x,y,a,b in product(range(2),repeat=4)}

def round_test(p,K=16384,compensate=True,slack=F(1,16)):
    w=signed_expansion(p)
    require(sum(w.values())==1 and table(w)==p)
    require(min(w.values())<0 and score(p)>F(7,8))
    m=len(w)
    for last in w:
        t={j:(1-slack)*a+slack/m for j,a in w.items()}
        rounded={j:F(floor(a*K),K) for j,a in t.items()}
        if compensate: rounded[last]+=1-sum(rounded.values())
        delta={j:rounded[j]-t[j] for j in w}
        local={j:slack/m+delta[j] for j in w}
        require(min(local.values())>=0 and sum(local.values())==slack)
        require(sum(map(abs,delta.values()))<=F(2*(m-1),K))
        grid=table(rounded)
        require(all(0<=z<=1 and (K*z).denominator==1 for z in grid.values()))
        require(grid=={k:(1-slack)*p[k]+a for k,a in table(local).items()})
        require(score(grid)>=F(3,4))

def endpoints():
    # 4(m-1)<=m^2 by the square (m-2)^2. Maximum score loss <=1/128.
    require(F(15,16)*F(7,8)-F(1,128)>F(3,4))
    # Gap in bits after using ln(2)<1
    require((F(3,4)-F(1,2))**2/2==F(1,32))
    # Positive error intervals stop when L>0, never by equality at zero.
    for n in range(1,65):
        e=F(1,2**n)
        require(not (0+e>e))
        require(3*e-e>e)

if __name__=="__main__":
    for n in range(1,15): routing(n)
    endpoints()
    q=chsh()
    round_test(q)
    print("routing sizes 1..14, coherent matrix units and readout passed")
    print("padded CHSH score",score(q),"signed min",min(signed_expansion(q).values()))
    print("all 16 final-coordinate choices passed")
    reject(lambda:routing(3,sign=-1))
    reject(lambda:routing(3,read_sign=1))
    reject(lambda:round_test(q,K=8))
    reject(lambda:round_test(q,compensate=False))
    reject(lambda:round_test(q,slack=F(0)))
    changed=q.copy()
    changed[0,1,0,0]+=F(1,100)
    changed[0,1,1,0]-=F(1,100)
    reject(lambda:round_test(changed))
    print("six changed controls rejected")
