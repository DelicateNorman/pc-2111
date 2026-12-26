"""Supplemental independent matrix tests. Requires NumPy."""
from itertools import product
import numpy as np
from numpy.linalg import eigvalsh,norm

rng=np.random.default_rng(2111)
def rand(shape):
    return rng.normal(size=shape)+1j*rng.normal(size=shape)
def unitary(n):
    return np.linalg.qr(rand((n,n)))[0]
def check(b):
    if not b: raise ArithmeticError
def outer(v):
    return np.outer(v,v.conj())

def choi_test(X,Y,A,B):
    # Last input label per player is test. Answer labels follow the inputs.
    p=rng.random((X,Y,A,B))
    p/=p.sum(axis=(2,3),keepdims=True)
    xdim,ydim=X+1,Y+1
    din=xdim*ydim
    dout=(xdim+A)*(ydim+B)
    J=np.zeros((din,dout,din,dout))
    def out(a,b): return a*(ydim+B)+b
    def inp(x,y): return x*ydim+y
    # Matrix-unit definition.
    for x,y,z,w in product(range(xdim),range(ydim),range(xdim),range(ydim)):
        if (x==X,y==Y)!=(z==X,w==Y): continue
        if x==X or y==Y:
            J[inp(x,y),out(x,y),inp(z,w),out(z,w)]=1
        elif x==z and y==w:
            for a,b in product(range(A),range(B)):
                i=out(xdim+a,ydim+b)
                J[inp(x,y),i,inp(z,w),i]=p[x,y,a,b]
    check(norm(np.einsum('ijlj->il',J)-np.eye(din))<1e-12)
    check(eigvalsh(J.reshape(din*dout,-1)).min()>-1e-12)
    # Independent sector maps. Keep the whole test-sector vector in one Kraus term.
    K=np.zeros_like(J)
    for t,s in [(1,0),(0,1),(1,1)]:
        V=np.zeros((din,dout))
        for x,y in product(range(xdim),range(ydim)):
            if (x==X,y==Y)==(t,s): V[inp(x,y),out(x,y)]=1
        K+=outer(V.ravel()).reshape(K.shape)
    for x,y,a,b in product(range(X),range(Y),range(A),range(B)):
        V=np.zeros((din,dout))
        V[inp(x,y),out(xdim+a,ydim+b)]=np.sqrt(p[x,y,a,b])
        K+=outer(V.ravel()).reshape(K.shape)
    check(norm(J-K)<1e-12)
    # A classical copier would dephase on the test slice.
    test_ref=J[[inp(x,Y) for x in range(X)],:,:,:][:,:,[inp(x,Y) for x in range(X)],:]
    test_ref=test_ref.reshape(X*dout,X*dout)/X
    check(abs(norm(test_ref)**2-1)<1e-12)
    dephased=np.diag(np.diag(test_ref))
    check(norm(test_ref-dephased)>.5)

def procrustes():
    # Rows retained, columns outgoing. Construct independently rotated purifications
    # and recover the local transformation only from the two coefficient matrices.
    def vectors(m,n,k):
        T=rand((m,n))
        T=T/norm(T)
        return [unitary(m)@T for _ in range(k)]
    def fit(P,Q):
        check(norm(P.conj().T@P-Q.conj().T@Q)<1e-11)
        u,_,vh=np.linalg.svd(Q@P.conj().T)
        return u@vh
    a=vectors(7,4,5)
    b=vectors(6,3,4)
    def swap(A,B):
        return np.einsum('ij,kl->ilkj',A,B).reshape(21,24)
    base=swap(a[0],b[0])
    worst=0
    for A,B in product(a,b):
        L=np.kron(fit(a[0],A),np.eye(3))
        R=np.kron(fit(b[0],B),np.eye(4))
        worst=max(worst,norm(L@base@R.T-swap(A,B)))
    check(worst<1e-11)
    return worst

def estimates():
    n=0
    for d in range(2,9):
        for temp in (.01,.2,1,8,50):
            for _ in range(8):
                s=rng.dirichlet(np.full(d,temp))
                psi=np.diag(np.sqrt(s)).ravel()
                S=-np.sum(s[s>0]*np.log2(s[s>0]))
                diff=outer(psi)-np.diag(np.kron(s,s))
                dist=np.abs(eigvalsh(diff)).sum()/2
                check(dist**2<=1-np.sum(s**3)+1e-11)
                check(dist**2<=2*np.log(2)*S+1e-11)
                n+=1
    return n

def observables():
    # Independent verification of the exact rational quantum table.
    from verify import chsh
    p=chsh()
    X=np.array([[0,1],[1,0]])
    Z=np.diag([1,-1])
    psi=np.eye(2).ravel()/np.sqrt(2)
    for x,y,a,b in p:
        U=(Z,X)[x]
        V=(5*Z+(-1)**y*12*X)/13
        prob=psi@np.kron(np.eye(2)+(-1)**a*U,np.eye(2)+(-1)**b*V)@psi/4
        check(abs(prob-float(p[x,y,a,b]))<1e-12)

choi_test(2,2,2,2)
choi_test(3,2,1,2)
observables()
print("two Choi and test-slice checks, dephasing control, rational strategy verified")
print("largest of 200 reconstructed post-exchange vector errors",max(procrustes() for _ in range(10)))
print("Schmidt tests",estimates())
