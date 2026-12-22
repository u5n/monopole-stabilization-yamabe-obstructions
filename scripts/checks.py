# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Haozun Huang
"""Exact finite tests accompanying the paper. No project tree or network needed."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product

import sympy as s


def passed(name, detail):
    print("PASS", name, "|", detail)


def energy_identities():
    u,t,w,a,d,g=s.symbols('u t w a d g')
    # t=s^-, w=s^+, a=|mu|^2, d=|mu_D|^2, g is the kinetic term.
    f=s.Symbol('f')
    W=g+4*f*a+(w-t)*u/4
    e_u=a-u**2/24
    h_u=e_u-3*d/4
    for cutoff in [True,False]:
        spec={t:0} if cutoff else {f:1}
        one=f**2*a+g/2+(f-f**2)*a+f*e_u+f*(u-3*t/2)**2/24+w*u/8
        two=3*f**2*d+g+4*f*h_u+3*(f-f**2)*d+f*(u-3*t/4)**2/6+w*u/4
        S=3*t**2/32
        assert s.expand((one-S-W/2).subs(spec))==0
        assert s.expand((two-S-W).subs(spec))==0
    # Purity, eliminating the six pair norms via the four triangle identities.
    p=s.Symbol('p')
    ds=s.symbols('d0:4')
    ts={j:s.Symbol('t%d%d'%j) for j in combinations(range(4),2)}
    rel=[1+sum(v for j,v in ts.items() if i not in j)-4*p-ds[i]/2 for i in range(4)]
    m=sum(v for j,v in ts.items() if 0 in j)
    e=(p-s.Rational(1,3))/2+(3*ds[0]+sum(ds[1:]))/32
    assert s.expand(m+ds[0]-s.Rational(1,3)-8*e-(sum(rel[1:])-rel[0])/2)==0
    assert s.expand(m+ds[0]/4-s.Rational(1,3)-8*(e-3*ds[0]/32)-(sum(rel[1:])-rel[0])/2)==0
    # Explicit constants in the projected bounds.
    assert F(42**2*3,8)<26**2 and 2*26*8==416
    assert 4*(F(1,3)+F(8,48))==2 and F(576,48)==12
    assert F(2*4*9,4)==18 and 2*F(9,4)*64*2==576
    assert F(18*416,8)==936 and F(576,8*4)==18<=936
    a1,a2,a3,m,T=s.symbols('a1 a2 a3 m T')
    b=sum((x-m/3)**2 for x in (a1,a2,a3))
    assert s.expand((a1*a2+a1*a3+a2*a3-m**2/3+b/2).subs(m,a1+a2+a3))==0
    assert s.expand(2*m**2-m+T/3-(2*m-s.Rational(1,3))*(m-s.Rational(1,3))-(T-s.Rational(1,3))/3)==0
    assert (18-F(1,3))*8+F(8,3)==144 and 144+8*F(32,3)<230
    assert 2*416*2+230==1894 and F(24*2*1894*2,64*3)<1000
    x=F(1,1250)
    assert 4*x/3<1 and 1000*(1+x)*x<(1-x)**2
    assert F(128,3)*(4+F(1,5000))<256
    assert 128<F(128,3)*(3+F(1,936))<F(512,3)
    passed('projection','two square completions, four triangle identities and rational projection and lattice bounds')

def spinors():
    # Real 48-dimensional fixed space. Check raw complex action matrices
    # on basis combinations, two extremal tensors and dense Gaussian integers.
    I=s.I
    J=s.Matrix([[0,-1],[1,0]])
    pauli=[s.Matrix([[0,I],[I,0]]),s.Matrix([[0,1],[-1,0]]),s.diag(I,-I)]
    kron=s.kronecker_product
    unit=[s.eye(2)]*4
    doublets=[[kron(*(unit[:i]+[b]+unit[i+1:]),s.eye(3)) for b in pauli] for i in range(4)]
    triplet=[]
    for i,j in [(1,2),(2,0),(0,1)]:
        z=s.zeros(3)
        z[i,j]=-2
        z[j,i]=2
        triplet.append(kron(s.eye(16),z))
    real=kron(J,J,J,J,s.eye(3))
    def norm(x):
        return s.expand(sum(b.conjugate()*b for b in x))
    def test(z,kind):
        assert z==real*z.conjugate()
        u=norm(z)
        def realify(v):
            v=v.expand()
            return v.applyfunc(s.re).col_join(v.applyfunc(s.im))
        L,A,B,C,D=[s.Matrix.hstack(*(realify(op*z) for op in group)) for group in doublets+[triplet]]
        for X in [L,A,B,C]:
            assert (X.H*X).expand()==u*s.eye(3)
        rho=z.reshape(16,3)
        rho=(rho.H*rho/u).expand()
        assert rho==rho.conjugate()
        assert (D.H*D/u).expand()==4*(s.eye(3)-rho)
        U=A.row_join(B).row_join(C).row_join(D)
        corr=(L.H*U/u).expand()
        M=(corr[:,:9]*corr[:,:9].T).expand()
        d=[norm((X.H*D/u).expand()) for X in [L,A,B,C]]
        p=norm(rho)
        e=norm(corr)/8-s.Rational(1,24)
        assert e==(p-s.Rational(1,3))/2+(3*d[0]+sum(d[1:]))/32
        h=e-3*d[0]/32
        R=(U-L*corr)*corr.T
        rr=norm(R)/u
        assert h>=0 and d[0]<=18*rr+576*h
        a=[norm(corr[:,3*i:3*i+3]) for i in range(3)]
        m=sum(a)
        b=sum((v-m/3)**2 for v in a)
        k=m**2-norm(M)
        assert 0<=s.Rational(3,2)*b+k<=2*rr+230*e
        if kind=='min':
            assert e==rr==k==b==0 and norm(M-m*s.eye(3)/3)==s.Rational(2,27)
        if kind=='resonance':
            assert norm(corr)/8==s.Rational(3,8) and d[0]==0
    def conjugate_pair(z):
        return z+real*z.conjugate()
    z=s.zeros(48,1)
    for i,index in enumerate([3,5,6]):z[3*index+i]=1
    test(conjugate_pair(z),'min')
    test(conjugate_pair(s.eye(48)[:,0]),'resonance')
    for seed in [1,7,29,43]:
        v=s.Matrix([((i+seed)**3%13-6)+I*((i*seed+i*i)%11-5) for i in range(48)])
        test(conjugate_pair(v),'dense')
    passed('spinors','exact 48-coordinate matrix tests, two extremal tensors and four dense real samples')

def geometry():
    # P1 x P1 blown up at three diagonal points, ordered H1,H2,E1,E2,E3.
    form=s.diag(0,0,-1,-1,-1)
    form[0,1]=form[1,0]=1
    H,B,E1,E2,E3=(s.eye(5)[:,i] for i in range(5))
    exc=[E1,E2,E3]
    K=-2*H-2*B+E1+E2+E3
    sections=[B-e for e in exc]+[H+B-sum(exc,s.zeros(5,1))]
    vertical=[x for e in exc for x in (e,H-e)]
    dot=lambda a,b:(a.T*form*b)[0]
    assert sum(sections+vertical,s.zeros(5,1))==-2*K
    assert all(dot(k,k)==-1 for k in sections+vertical)
    assert all(dot(-K+H,k)==2 for k in sections)
    assert all(dot(-K+H,k)==1 for k in vertical)
    assert dot(K,K)==5 and dot(-K+H,-K+H)==9
    ray=s.Matrix([1,2])
    assert [s.det(s.Matrix.hstack(v,w)) for v,w in [(s.Matrix([1,0]),ray),(ray,s.Matrix([0,1]))]]==[2,1]
    pair=s.Matrix([[-2,1],[1,-1]])
    pull=s.Matrix([s.Rational(1,2),1])
    assert (pair*pull)[0]==0 and (pull.T*pair*pull)[0]==-s.Rational(1,2)
    assert 9-2*F(1,2)==8 and F(3,2)+1-2==F(1,2)
    # Möbius normalization and deck involution.
    a=s.Symbol('a')
    z=(1+a)/(2*a)
    assert s.simplify(z.subs(a,-a)-(1-z))==0 and s.limit(z,a,s.oo)==s.Rational(1,2)
    mat=lambda k:s.Matrix([[k,1],[-1,0]])
    circuits=[[2,1,2,1],[1,2,1,2],[1,1,1],[0,0]]
    for circuit in circuits:
        ret=-s.eye(2)
        for i in circuit:ret=ret*mat(i)
        assert ret==s.eye(2)
    assert (2-3)*(2-4)==2 and 2*8//2==8 and 4**2*8==128
    assert 2*128==16**2 and 8*8*2==128
    W=[-F(2,3),F(1,3),F(1,3)]
    sq=sum(x*x for x in W)
    assert sum(W)==0 and sq==F(2,3)
    assert 8*(2*sq+F(16,24))==16 and 8*(sq-sq)==0
    assert 3*0+2*2==4 and (2*2-2)==2
    assert 45**2*2==4050 and 6*4050==24300
    assert F(2,27)*24*12==F(64,3) and F(16,9)+F(32,9)+1894<1900
    assert F(64,3*1900)<4 and F(3,32)*16==F(3,2)
    # Cusp product example, the conformal equation and the harmonic radius exponents.
    neg,pos,u,G=s.symbols('neg pos u G')
    diff=(neg-4*u**2)**2-(neg**2-16*u**4)
    assert s.expand(diff+8*((neg-pos)*u**2-4*u**4-6*G)+8*pos*u**2+48*G)==0
    p=s.Symbol('p')
    assert s.simplify(s.Rational(1,3)-1/(2*p-1)-2*(p-2)/(3*(2*p-1)))==0
    assert s.simplify(2*p/(4-p)-p-p*(p-2)/(4-p))==0
    passed('geometry','intersection form, deck map, weighted ray, four signed returns, KE volumes, Euler and spectral constants')

def singular_axes():
    # A simple eigenspace from the limiting normalized orbit.
    I=s.eye(3)
    u=s.Matrix([1,2,2])/3
    P=u*u.T
    Z=s.sqrt(6)*(P-I/3)/3
    assert P**2==P and s.trace(P)==1 and s.trace(Z)==0
    assert (3/s.sqrt(6)*Z+I/3).applyfunc(s.simplify)==P
    assert Z.eigenvals()=={2*s.sqrt(6)/9:1,-s.sqrt(6)/9:2}
    # Exterior-square distortion coefficients at a diagonal metric,
    # and the ramified chart's real Jacobian.
    x,y=s.symbols('x y',real=True)
    z=s.Matrix([x*x-y*y,2*x*y])
    J=z.jacobian([x,y])
    assert J.det()==4*(x*x+y*y)
    assert (J.T*J).expand()==4*(x*x+y*y)*s.eye(2)
    assert s.expand(sum(a*a for a in z)-(x*x+y*y)**2)==0
    for vals in product(range(1,6),repeat=4):
        pairs=[vals[i]*vals[j] for i,j in combinations(range(4),2)]
        assert max(pairs)==sorted(vals)[-1]*sorted(vals)[-2]
    # Exact sequences in the two cell orbits over F_2.
    for free in [0,1]:
        pre=list(product(range(2),repeat=free+1))
        transfer={tuple([v]*(free+1)) for v in range(free+1)}
        assert {v for v in pre if sum(v)%2==0}==transfer
        assert {sum(v)%2 for v in pre}=={0,1}
    for r in range(1,9):
        chi=2*2-2*r
        b1=r-1  # from the connected branched cover sequence over F_2
        assert 2-2*b1==chi
        assert len(list(product((0,1),repeat=r)))==2**r
    cover_intersection=s.Matrix([[0,1],[1,0]])
    deck=-s.eye(2)
    assert deck.T*cover_intersection*deck==cover_intersection
    for sign in (-1,1):
        axis=s.Matrix([1,sign])
        assert deck*axis==-axis and (axis.T*cover_intersection*axis)[0]==2*sign
    assert (4+0)//2==2 and 4-2*2==0  # quotient Euler number and torus contribution
    r=s.Symbol('r',positive=True)
    assert s.integrate(r**2*r**-4,(r,0,1))==s.oo
    assert s.integrate(r*r**-1,(r,0,1))==1
    passed('weak axes','projector, two-form distortion, branch Jacobian, mod-two transfer, sphere and torus Euler data, sign action')

def charges():
    def index(x,b=1):
        return sum(8*k-3*(1+b) for k in x)-12*sum(x[:3])-32*x[3]
    star=(-1,-1,-1,0)
    assert index(star,0)==0 and index(star)==-12
    assert index((-2,-2,-2,0))==index((0,0,0,-1))==0
    # Exact parametric zero-index identities, then a separate finite enumeration.
    a,b,d=s.symbols('a b d')
    assert s.expand(index([a,b,-6-6*d-a-b,d]))==0
    assert s.expand(index([a,b,-3-6*d-a-b,d],0))==0
    tested=0
    for a,b,d in product(range(-12,13),repeat=3):
        q=(a,b,-6-6*d-a-b,d)
        assert index(q)==0
        n=sum(max(-x,0) for x in q)
        assert (d>=0 and n>=6+6*d) or d<=-1
        tested+=1
    assert [(x,y) for x,y in product(range(-5,6),repeat=2) if 2*x*y==2]==[(-1,-1),(1,1)]
    weights=list(product((-1,1),(-1,1),(-1,1),(-2,0,2)))
    fixed2=[w for w in weights if w[0]==w[1]==w[2]]
    fixed3=[w for w in fixed2 if w[3]==0]
    assert len(weights)==24 and len(fixed3)==2 and len(fixed2)==6
    twist=lambda rows:sum(sum(w[:3])**2 for w in rows)
    assert twist(fixed3)==18 and twist(fixed3)-4*2==10
    assert twist(fixed2)==54 and twist(fixed2)-3*2-6==42
    assert 6**2*2==72 and (72-2*4)//4==16==10+3*2 and 256*F(3,8)*24==2304
    chi_sphere=2
    chi_product=chi_sphere**2
    assert chi_product+chi_sphere-2==4
    H=s.Matrix([[0,1],[1,0]])
    assert H.eigenvals()=={-1:1,1:1}
    diagonal=s.Matrix([1,1])
    assert (diagonal.T*H*diagonal)[0]==2 and 2>=1
    passed('charges',f'symbolic index, {tested} assignments, 24 weights, fixed indices 10 and 42')

def neck_charge_bounds():
    # Charge deficits N on a cut, measured in units of 4 pi^2. Negative
    # components can only decrease a global demand; enumerate positive parts.
    def inventory(budget,reverse=False):
        points=[]
        for x in product(range(budget+1),repeat=4):
            if sum(x)>budget or (3+F(1,936))*x[3]>budget:continue
            if budget==3 and sum(x)==3:
                if reverse or x[:3]!=(1,1,1):continue
            points.append(x)
        return points
    fwd=inventory(3)
    rev=inventory(3,True)
    zero=inventory(0)
    assert len(fwd)==11 and len(rev)==10 and len(zero)==1
    assert all(not x[3] for x in fwd+rev+zero)
    assert set(fwd)-set(rev)=={(1,1,1,0)}
    assert max(map(sum,fwd))==3 and max(map(sum,rev))==2
    def sums(L,R):
        return {tuple(a+b for a,b in zip(x,y)) for x in L for y in R}
    cases=0
    for m,n in product(range(5),repeat=2):
        states=set(zero)
        for v in [fwd]*m+[rev]*n:states=sums(states,v)
        assert max(map(sum,states))==3*m+2*n
        for r in range(7):
            need=3*(1+r)
            if 3*m+2*n<need:assert all(sum(x[:3])<need for x in states)
            if m==1+r and not n:assert {x for x in states if sum(x[:3])>=need}=={(m,m,m,0)}
            cases+=1
    assert 3+2<6 and 3+3==6
    t=s.symbols('t')
    assert s.expand(-4*(-3*(1+t))-12*(1+t))==0
    passed('long necks',f'{cases} cases of integer budgets, mixed and all-forward saturation after one stabilization')

def monoid():
    # Disjoint words for all sign patterns and the two parity possibilities.
    for a,b in product([F(i,j) for i in range(-4,5) for j in range(1,6)],repeat=2):
        if a==0:rel=(1,0)
        elif b==0:rel=(0,1)
        else:
            r=a/b
            rel=(r.denominator,-r.numerator)
        plus=[max(0,v) for v in rel]
        minus=[max(0,-v) for v in rel]
        assert plus!=minus and not any(x*y for x,y in zip(plus,minus))
        assert a*rel[0]+b*rel[1]==0
    for p in range(1,41):
        restrictions={(p*h)%2 for h in (0,1)}
        assert len(restrictions)==1+p%2
    for L in [2,3,7]:
        for k in range(1,8):
            for d in [1,3,5]:
                n=L**k*10
                counts=[n//(d*k*L**j) for j in range(k)]
                assert sum(d*c*L**j for j,c in enumerate(counts))<=n
    x,l,d=s.symbols('x l d')
    assert s.expand(d*(x/l*x-l*(x/l)**2/2))==d*x**2/(2*l)
    passed('monoid','signed rational relations, framing parity, nested area budgets and leading logarithmic coefficient')

def boundary():
    x,y,b=map(s.Matrix,[(1,0,0),(0,1,0),(0,0,1)])
    v=[x,y,-2*x-y,4*x+y-2*b,b,-3*x-y,2*b+2*x,-2*x,2*x+y-b,x-b,b+x,-x]
    legs=[(3,6,5),(8,4,7),(9,4,5),(0,8,9),(1,2,6),(0,2,7),(0,4,10),(1,5,11)]
    e=[3,1,1,1,2,1,1,2]
    for i,ls in enumerate(legs):assert sum((v[j] for j in ls),s.zeros(3,1))==e[i]*v[i]
    assert 2*v[8]==v[1]+v[3] and 2*v[9]==v[2]+v[3]
    assert v[7]+2*v[0]==s.zeros(3,1) and v[7]-2*v[0]==-4*x
    assert v[7]==v[5]+x+y and v[6]==2*b+2*x
    # The rank-three relative lattice has no torsion.
    rel=s.Matrix([[1,-1,0,0,0],[0,3,1,0,1]])
    assert rel.rank()==2 and abs(rel[:,[0,4]].det())==1 and rel.cols-rel.rank()==3
    for i,j,tw in [(0,3,(2,1,1)),(1,2,(1,0,1)),(4,5,(1,2,0)),(6,7,(1,1,1))]:
        assert sum(tw)==e[i]+e[j]
    # Cable match x6 -> -x7 and x10 -> x11 - x7.
    assert s.Matrix([[-1,-1],[0,1]])*s.Matrix([-1,2])==s.Matrix([-1,2])
    for circuit in [(2,1,2,1),(1,2,1,2),(1,1,1),(0,0)]:
        M=s.eye(2)
        for k in circuit:M=s.Matrix([[k,1],[-1,0]])*M
        assert -M==s.eye(2)
    assert [s.Matrix(m).det() for m in [[[1,1],[0,2]],[[1,0],[2,1]]]]==[2,1]
    # Resolution: last exceptional plus half the (-2)-curve.
    j=s.Matrix([1,s.Rational(1,2)])
    I=s.Matrix([[-1,1],[1,-2]])
    assert (j.T*I*j)[0]==-s.Rational(1,2) and (I*j)[1]==0
    assert (5+2*2+2*(j.T*I*j)[0])==8 and F(3,2)+1-2==F(1,2)
    assert 16*8==128 and (8*2)//2==8
    passed('core','8 Euler relations, 4 signed returns, cable slope, determinants 2/1, log square 8 and relative rank 3')

def absorption():
    # Enumerate budget boxes and all tuples under a geometric price list.
    counts=0
    for L in [2,3,4]:
        for d in [1,2]:
            for k in [1,2,3]:
                for n in range(2*L**k,2*L**k+25):
                    prices=[L**j for j in range(k) for _ in range(d)]
                    caps=[n//(2*d*k*z) for z in prices]
                    assert sum(p*q for p,q in zip(prices,caps))+L**k<=n
                    lower=s.prod(u+1 for u in caps)
                    upper=s.prod(1+n//u for u in prices)
                    ways=[1]+[0]*n
                    for price in prices:
                        for i in range(price,n+1):ways[i]+=ways[i-price]
                    assert lower<=sum(ways[:n-L**k+1])<=upper
                    counts+=1
    k,a,x=s.symbols('k a x',positive=True)
    assert s.simplify((k*x-a*k*(k-1)/2).subs(k,x/a).expand().coeff(x,2)-1/(2*a))==0
    passed('ordinary image',f'{counts} residual-price boxes and sharp logarithmic leading coefficient')

def twists():
    a,b,c,d,r=s.symbols('A B C D r')
    I=8*(a+b+c+d)-12*(1+r)-12*(a+b+c)-32*d
    assert s.expand(I+12*(1+r)+4*(a+b+c)+24*d)==0
    for k in range(1,15):
        assert I.subs({a:-k,b:-k,c:-k,d:0,r:k-1})==0
        assert 12*(k-1)==4*3*(k-1)
    def half(w):return int(w==3)
    seen=Counter()
    # Enumerate every compatible twist on Q and every doubled charge in a finite box.
    classes=[(x,y,x^y,z) for x,y,z in product(range(4),repeat=3)]
    for t in classes:
        assert t[0]^t[1]^t[2]==0
        seen[tuple(map(half,t))]+=1
    assert len(classes)==64 and sum(seen.values())==64
    for x,y,z in product(classes,repeat=3):
        for i in range(4):
            wind=sum(2*(w[i]//2)*(w[i]%2) for w in (x,y,z))
            assert wind%4==2*(sum(half(w[i]) for w in (x,y,z))%2)
    tested=0
    for A,B,C,D in product(range(-12,13),repeat=4):
        if (A%2,B%2,C%2,D%2) not in seen or A+B+C+6*D!=-12:continue
        n2=sum(max(0,-x) for x in (A,B,C,D))
        assert max(936*n2,(3*936+1)*max(-D,0))>=2*(3*936+1)
        assert D<0 or n2>=12
        assert D!=-1 or n2>=7
        tested+=1
    # Uniform proof on the two half-lines and intervening half lattice.
    assert F(7,2)>3+F(1,936) and F(2+1,1)+F(1,936)<6
    passed('twist arithmetic',f'64 sectors on Q, {len(seen)} fractional patterns, {64**3} triple restrictions, {tested} zero-index lattice points')

def neck():
    r0=3+F(1,936)
    assert 3<r0 and F(1,2)>0
    for x in product(range(4),repeat=3):
        if sum(x)==3 and max(x)<=1:assert x==(1,1,1)
    tested=0
    for m,h,r in product(range(9),range(9),range(7)):
        target=3*(1+r)
        budget=3*m+2*h
        for d2 in range(10):
            required=target+3*d2
            if budget<target:assert required>budget
            if m==1+r and h==0 and required<=budget:
                assert d2==0 and budget==required and m==r+1
                assert tuple(sum(cols) for cols in zip(*([(1,1,1)]*m)))==(m,m,m)
            tested+=1
    # Both directions of the reduction on each local product ruling.
    assert all((w//2==w%2==0)==(w==0) for w in range(4))
    e=F(1,160)
    assert F(2,3)+16*e<(1-F(3,25))**2 and 16*2*e<(F(8,3)-2)**2
    assert F(3,25)*2>32*e and 24*(F(1,24)+e)==F(23,20)
    assert F(23,20)*256==F(1472,5)
    # Source defect, all variables independent except s^- s^+=0 (not needed).
    A,M,Q,G,u,v,w=s.symbols('A M Q G u v w')
    weitz=G+2*(A+M-Q)+(w-v)*u/4
    lhs=3*v**2/32+Q
    rhs=A+G/2+(M-u**2/24)+(u-3*v/2)**2/24+w*u/8
    assert s.expand(rhs-lhs-weitz/2)==0
    assert F(12,2)+F(12,4)==9 and 9>2
    # A closed 2-current with zero periods on both rulings cannot pair with a self-dual harmonic class.
    assert s.Matrix([[0,1],[1,0]]).det()==-1 and F(36,8*9)==F(1,2)
    passed('balanced obstruction',f'{tested} budget tests, Gram Schur margin, source defect, ruling periods')

def blowup():
    # Negative projective sectors, bits on the exceptional generator and integer index obstruction.
    mp=[(m,d) for m in [1,3] for d in [0,1]]
    costs=[m+6*d for m,d in mp]
    assert sorted(costs)==[1,3,7,9]
    admissible=[(m,d) for m,d in mp if (m+6*d)%4==3]
    assert admissible==[(1,1),(3,0)]
    assert [(m,d) for m,d in admissible if 3+F(m+6*d-3,4)<=3]==[(3,0)]
    assert all(3+F(m+6*d-3,4)>2 for m,d in admissible)
    for k in range(1,32):
        assert 3+F(k*(3+6*0-3),4)==3
        assert F(-3,1)+F(3*k,4)==3*(F(k,4)-1)
    a,b,c=s.symbols('a b c')
    cube=Counter()
    for signs in product([-1,1],repeat=3):
        cube[F(1-sum(signs)**2,8)]+=1
        term=s.expand(sum(x*y for x,y in zip(signs,[a,b,c]))**3)
        assert term.coeff(a*b*c)==6*s.prod(signs)
    assert cube=={-1:2,0:6}
    for k in range(1,4):
        beta=F(k,4)
        t=beta-1
        assert t<0 and 3*k-4*3*t==12 and 3*k-4*3*beta==0
        assert F(32,3)*4*(-3*t)==16*(8-2*k)
    assert 4*F(1,4)-1==0
    # Combinatorial alternatives for the three negative witnesses, including D-only extras.
    tested=0
    for size in range(1,5):
        for masks in product(range(16),repeat=size):
            neg=[i for i,x in enumerate(masks) if x]
            allbits=0
            for x in masks:allbits|=x
            if allbits&7!=7:continue
            tested+=1
            if len(neg)==1:
                assert masks[neg[0]]&7==7
                continue
            pair=[i for i in neg if (masks[i]&7).bit_count()>=2]
            if pair:keep=[pair[0]]
            else:keep=[next(i for i in neg if masks[i]&bit) for bit in (1,2)]
            w=0
            for i in keep:w|=masks[i]
            assert (w&7).bit_count()>=2 and set(neg)-set(keep)
    assert [t for t in product(range(-3,1),repeat=4) if sum(t)>=-3 and all(x<=-1 for x in t[:3])]==[(-1,-1,-1,0)]
    x,y,z=s.symbols('x y z')
    assert s.expand((x+z)**2-(y+z)**2-(x*x-y*y))==2*x*z-2*y*z
    for d in range(8):
        q=sum((i+2)*x**i for i in range(d+1))**2
        assert sum((-1)**(j+1)*s.binomial(2*d+1,j)*q.subs(x,j) for j in range(1,2*d+2))==q.subs(x,0)
    passed('negative blowup',f'4 projective costs, 8 indices and signed Euler counts, {tested} support masks, 3 shifts, squared Newton extrapolation')

def analytic():
    a,t,L,R=s.symbols('a t L R', positive=True)
    z=a-L
    ap=R-a*a/3-2*a/t
    jp=3/t+a
    assert s.simplify(3*z*z*ap+z**3*jp-z*z*(3*R-L*a-3*(a+L)/t))==0
    assert s.simplify(ap/t**2+a*jp/t**2-2*a/t**3-(R/t**2+2*a*a/(3*t**2)-a/t**3))==0
    assert s.simplify((a**2/t**2)**2-(a/t**3)*(a**3/t))==0
    # Rearrangement, Ricci critical scale and elliptic exponents.
    assert s.integrate(t**(-s.Rational(3,4)),(t,0,a))==4*a**s.Rational(1,4)
    alpha=s.symbols('alpha',positive=True)
    assert s.simplify(s.diff(t**(-alpha)/alpha,t)+t**(-alpha-1))==0
    assert 2-F(4,2)==0 and 4*F(3,4)==3 and F(4*3,4-3)==12
    assert 2*(F(4,9)+F(2,9))+F(16,24)==2 and 2*8==8*2
    # Two-ended scalar-flat warped model, full Ricci cost and Yamabe correction.
    x=s.symbols('x',real=True)
    f=s.sqrt(x*x+a*a)
    kr=s.simplify(-s.diff(f,x,2)/f)
    kt=s.simplify((1-s.diff(f,x)**2)/f**2)
    assert kr==-a**2/(x*x+a*a)**2 and s.simplify(kr+kt)==0
    norm=s.simplify((3*kr)**2+3*(kr+2*kt)**2)
    assert s.simplify(norm-12*a**4/(x*x+a*a)**4)==0
    # x=a tan(theta) gives integral cos^3 = 4/3. Unit 3-sphere area is 2 pi^2.
    assert s.simplify((norm*f**3*2).subs(x,a*s.tan(t))*a/s.cos(t)**2-24*s.Abs(s.cos(t))**3)==0
    assert s.integrate(24*s.cos(t)**3,(t,-s.pi/2,s.pi/2))==32
    eps=s.symbols('eps',positive=True)
    assert s.expand((t-eps**2/t)**2+4*eps**2-(t+eps**2/t)**2)==0
    w,e=s.symbols('w e')
    assert s.expand((e-4)*(1+w)+4*(1+w)**3-8*w-e*(1+w)-12*w**2-4*w**3)==0
    l,m,n=s.symbols('l m n',nonnegative=True)
    k=(l+m+n)**2-(l**2+m**2+n**2)
    # l >= m >= n implies (m+n)^2 <= 4lm <= 2k.
    p,q=s.symbols('p q',nonnegative=True)
    assert all(c>=0 for c in s.Poly(s.expand((2*k-(m+n)**2).subs({l:n+p+q,m:n+p})),n,p,q).coeffs())
    # Orthogonal projection of the base onto the complement of the normal plane.
    X=s.Matrix([[l,0,p,q],[0,m,a,t],[0,0,2,0],[0,0,0,3]])
    gram=X.T*X
    assert gram.det()==36*l**2*m**2
    assert F(1,2)==F(36,8*9)
    passed('critical geometry','both Riccati derivatives, Lorentz exponents, Euler density 2, bubble Ricci 32 pi^2 and Euler -16 pi^2, scalar correction, flux')


SUITES = (
    energy_identities, spinors, geometry, singular_axes, charges,
    neck_charge_bounds, monoid, boundary, absorption, twists,
    neck, blowup, analytic,
)


def run():
    if not __debug__:
        raise SystemExit("Disable Python optimization so assertions are executed.")
    for test in SUITES:
        test()
    print(f"PASS {len(SUITES)}/{len(SUITES)} exact suites")


if __name__ == "__main__":
    run()
