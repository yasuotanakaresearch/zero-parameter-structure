"""Structural Origin of Gravity, v1.1. Python 3.10+, mpmath. Run with assertions enabled."""
if not __debug__: raise RuntimeError("Assertions required")
import mpmath as m
from fractions import Fraction as Q
m.mp.dps=95
F=m.mpf
def mp(x): return F(x.numerator)/x.denominator
c=299792458
h=F("6.62607015e-34")
eV=F("1.602176634e-19")
H=Q(1155625,4297)
P=661+Q(12,2074)*(1-1/H)
n=1+1/P-Q(1,7439)
D=2/(P-661)
t=1466-1/D
assert P==Q(792138153593,1198383125) and t==Q(1756826207266,1198383125)
# Refs. [1] and [3], using Section 10 of Ref. [3].
q = 2
P1, P2, P4 = (2**j * (2**(j + 1) - 1) for j in (1, 2, 4))
R_q = q + Q(1, P1)
S_q2 = Q(P4, P1 * q**P1)
C0 = 100 * R_q
assert (R_q, S_q2) == (Q(13, 6), Q(31, 24))
assert 8 * R_q / S_q2 == Q(416, 31) and C0 == Q(650, 3)
B = mp(8 * R_q / S_q2 * (1 - 1/P))
k=mp(n)
U = mp(C0) / m.atan(2*m.pi/53)
def f(x):return (3*k-2)/4+3/(4*x)-2*B/x**2-x/(4*(1+k*x))
def g(x):return x/U+f(x)**2-1
lo,hi=U/2,U
assert g(lo)<0<g(hi)
for _ in range(297):
    mid=(hi+lo)/2
    if g(mid)<0:lo=mid
    else:hi=mid
mu=(hi+lo)/2
assert abs(g(mu))<F('1e-85') and f(mu)>0
a=B/mu
index = 3 * (345 + P2 + P1 + Q(3, 31))
assert index==Q(35256,31)== 1469 / S_q2
assert m.almosteq(a / mp(index), mp(8 * R_q * (1 - 1/P) / 1469) / mu)
def gravity(a):return (4*a/(m.pi*mp(index)))**2
Gsi=gravity(a)
Mpl=m.sqrt(h*c/(2*m.pi*Gsi))
K=Mpl*a**12*mu
def mass(t):return K*m.sqrt(t/(1+t))
me=mass(mp(t))
def ryd(x):return x*a*a*c/(2*h)
E=F('299792.458')**2/(175882*(1+1/F(14484)**2))
alt=E*eV/c**2
def inv(x):return x*x/(K*K-x*x)
assert abs(inv(me)-mp(t))<F("1e-84")
def show(label,v): print(label,m.nstr(v,28))
for label,v in [('P',mp(P)),('n',k),('B',B),('U',U),('D',mp(D)),('t',mp(t)),('Mpl',Mpl),('alphaGe',(me/Mpl)**2),('alphaGp',(me*mu/Mpl)**2),('alt',alt),('t_alt',inv(alt)),('relative_alt',alt/me-1),('deltaG',Gsi/gravity(1/F('137.035999177055'))-1)]:show(label,v)
assert abs((me/Mpl)**2-a**24*mu**2*mp(t/(1+t)))<F('1e-130')
# Fixed comparison inputs for Section 16.1.
cmpA=1/F('137.035999177055')
cmpMu=F('1836.152673425975')
cmpT=1466-1/(347-Q(2,67))
cmpE=m.sqrt(h*c/(2*m.pi*gravity(cmpA)))*cmpA**12*cmpMu*m.sqrt(mp(cmpT/(1+cmpT)))
for name,val in [('G',gravity(cmpA)),('t',mp(cmpT)),('me',cmpE),('mp',cmpE*cmpMu),('R',cmpE*cmpA**2*c/(2*h))]:show('comparison '+name,val)
# Reference data enter here only. Units as in the manuscript.
def compare(label,x,ref,u):
    print(label,m.nstr(x,26),'z',m.nstr((x-F(ref))/F(u),10))
compare('alpha_inv',1/a,'137.035999177','2.1e-8')
compare('mu',mu,'1836.152673426','3.2e-8')
compare('n',k,'1.00137841946','4e-10')
compare('G',Gsi,'6.67430e-11','1.5e-15')
compare('NIST journal',Gsi,'6.67387e-11','3.8e-15')
compare('me',me,'9.1093837139e-31','2.8e-40')
compare('mp',me*mu,'1.67262192595e-27','5.2e-37')
for name,x in [('main',me),('alt',alt),('347',mass(1466-1/F(347))),('348',mass(1466-1/F(348))),('no correction',K)]:
    compare(name+' H',ryd(x),'10973731.568152','0.000014')
    compare(name+' CODATA',ryd(x),'10973731.568157','0.000012')
    compare(name+' H11',ryd(x),'10973731.5681524','0.0000079')
# Finite checks for Sections 12 and 13. G below denotes a group, not the SI coefficient.
from itertools import combinations, permutations
from fractions import Fraction as Q
from collections import Counter

def rank(rows):
    piv={}
    for row in rows:
        x=list(map(Q,row))
        for j in sorted(piv):
            if x[j]: x=[v-x[j]*w for v,w in zip(x,piv[j])]
        if any(x):
            i=next(j for j,z in enumerate(x) if z)
            piv[i]=[z/x[i] for z in x]
    return len(piv)
V=range(1,8)
lines=sorted({tuple(sorted((x,y,x^y))) for x,y in combinations(V,2)})
flags=[(x,L) for L in lines for x in L]
def move(g,L):return tuple(sorted(g[x] for x in L))
def action(g):return [flags.index((g[x],move(g,L))) for x,L in flags]
G=[(0,)+g for g in permutations(V) if all(move((0,)+g,L) in lines for L in lines)]
inv=[g for g in G if all(g[g[i]]==i for i in V) and any(g[i]!=i for i in V)]
assert len(G)==168 and len(inv)==21
assert set(inv)=={tuple(x if x==0 or x in L else x^p for x in range(8)) for p,L in flags}
assert all(sum(i==j for i,j in enumerate(action(g)))==5 for g in inv)
def times(X,Y):return [[sum(a*b for a,b in zip(x,y)) for y in zip(*Y)] for x in X]
def tr(X):return sum(row[i] for i,row in enumerate(X))
def total(group):
    images=[action(g) for g in group]
    return [[sum(h[i]==j for h in images) for j in range(21)] for i in range(21)]
images=[action(g) for g in G]
for i in range(21):
    stab=[u for u in images if u[i]==i]
    parts={frozenset(u[j] for u in stab) for j in range(21)}
    assert sorted(map(len,parts))==[1,2,2,4,4,8]
A=total(inv); Z=[[x-1 for x in row] for row in A]
assert rank(A)==13 and rank(Z)==12
O=[[int(L==M)-int(p==q) for q,M in flags] for p,L in flags]
assert times(O,O)==Z and times(Z,Z)==[[7*x for x in row] for row in Z]
assert tr(A)==105 and tr(times(A,A))==1029
for p in V:
    T=total([g for g in inv if all(g[x] in (x,x^p) for x in V)])
    assert tr(T)==15 and tr(times(T,T))==93
    assert Q(2 * rank(A), rank(Z)) == R_q
    assert Q(3 * tr(times(T,T)), 9 * 2 * rank(Z)) == S_q2
print('Fano group 168, involutions 21, fixed edges 5. Ranks 13,12. All 441 entries PASS')
def example(blocks,g):
    V=set(range(7))
    assert len(set(blocks))==7 and all(len(B)==3 for B in blocks)
    assert all(sum(x in B for B in blocks)==3 for x in V)
    seen={0}
    for _ in V:seen.update(x for B in blocks if seen.intersection(B) for x in B)
    assert seen==V and all(g[g[x]]==x for x in V)
    assert all(move(g,B) in blocks for B in blocks)
    h=sum(g[x]==x and move(g,B)==B for B in blocks for x in B)
    squares=sum(len(set(A)&set(B))==2 for A,B in combinations(blocks,2))
    assert squares>0
    return h,squares
blocks=[(0,1,2),(0,3,4),(0,5,6),(1,2,3),(1,2,4),(3,5,6),(4,5,6)]
h,sq=example(blocks,[0,1,2,4,3,6,5])
assert h==5
print('Counterexample outside C4-free class: h=',h,'4-cycles=',sq)
for k in range(2,31):
    for t in range(k+1,100):
        a=2*(t-1); c=k*t-a-1; f=t*k
        assert (a-c)**2-2*c==(k-4)**2*t*t+4*(k-5)*t+7
        assert ((a-c)**2==2*c)==((t,k)==(7,3))
        if t>=1+k*(k-1):
            for h in range(f%2,min(f,2*t-1)+1,2):
                m=(f+h)//2
                if m*m==a*a+h*h:assert (k,t,h)==(3,7,5) or (k,t,h)==(3,7,9)
print('Finite regression checks PASS. See note for proof beyond the tested range.')
assert sq==6
# 70 oriented cycles times 21 flags. Row weights for the constraint subspace.
X=[s for s in combinations(V,3) for orientation in range(2)]
def coord(s,x):
    y=s[0]^s[1]^s[2]
    return (0 if x in s else 2) if y==0 else (1 if x in s else 3 if x==y else 4)
rows=[(4,-1,4,-1,-1),(16,-4,-12,3,3),(0,0,0,3,-1)]
for block in [V, [x for x,L in flags]]:
    vectors=[[r[coord(s,x)] for s in X for x in block] for r in rows]
    assert rank(vectors)==3
    assert all(sum(a*b for a,b in zip(u,v))==0 for u,v in combinations(vectors,2))
    assert all(sum(r[coord(s,x)] for x in block)==0 for r in rows[1:] for s in X)
assert sum((sum(g[x]==x for x in V)-1)**2 for g in G)==168
assert len(X)*len(flags)-3==1467
# Additional flag and response checks for Section 14.

from itertools import permutations,combinations
from fractions import Fraction as Q
V=range(1,8)
lines=sorted({tuple(sorted((a,b,a^b))) for a,b in combinations(V,2)})
flags=[(p,L) for L in lines for p in L]
def rot(t):return min(t,t[1:]+t[:1],t[2:]+t[:2])
C=sorted({rot(t) for t in permutations(V,3)})
assert len(C)==70 and len(flags)==21
def cell(t,p):
 s=t[0]^t[1]^t[2]
 if p in t:return int(s!=0)
 return 2 if not s else 3 if s==p else 4
# b=d1+d2, u=4d1-3d2, v=d3
basis=((4,-1,4,-1,-1),(16,-4,-12,3,3),(0,0,0,3,-1))
def f(i,t,p):return basis[i][cell(t,p)]
for t in C:
 for i in (1,2):
  assert sum(f(i,t,p) for p in V)==0
  assert all(sum(f(i,t,q) for L in lines if p in L for q in L)==2*f(i,t,p) for p in V)
def point(i):return tuple(f(i,t,p) for t in C for p,L in flags)
def lift(i):return tuple(sum(f(i,t,q) for q in L) for t in C for p,L in flags)
def dot(x,y):return sum(a*b for a,b in zip(x,y))
b,u,v=map(point,range(3));l,r=map(lift,(1,2))
# l,r represent sqrt(2) times normalized line transforms
D=[b,u,v]; W=D+[l,r]
G=[[dot(x,y) for y in W] for x in W]
print('Gram',G)
assert all(G[i][j]==0 for i,j in combinations(range(5),2) if (i,j) not in [(1,3),(2,4)])
for i in (1,2):
 a=G[i][i]
 assert a>0 and G[i+2][i+2]==2*a and 3*G[i][i+2]==2*a
 assert a*G[i+2][i+2]-G[i][i+2]**2>0
assert G[0][0]>0
# Partial trace over 70 cycles for all nine dyads; entries scaled by norms.
for i,x in enumerate(D):
 for j,y in enumerate(D):
  for k,(p,L) in enumerate(flags):
   for h,(q,M) in enumerate(flags):
    z=dot(x[k::21],y[h::21])
    target=0 if i!=j else Q(1,21) if i==0 else Q(7*(p==q)-1,126)
    assert Q(z,G[i][i])==target
print("9 dyads x 441 entries PASS")
# Point and line projections: (7*delta-1)/21
def mat(which):return [[7*int(a[which]==b[which])-1 for b in flags] for a in flags]
P,L=mat(0),mat(1)
def mul(a,b):return [[dot(x,y) for y in zip(*b)] for x in a]
def scale(k,A):return [[k*x for x in r] for r in A]
def tr(A):return sum(A[i][i] for i in range(len(A)))
for X,Y in [(P,L),(L,P)]:
 assert tr(X)==126 and mul(X,X)==scale(21,X)
 assert mul(mul(X,Y),X)==scale(98,X)
assert Q(tr(mul(P,L)),21**2)==Q(4,3)
for p,M in flags:
 t=tuple(i if i==0 or i in M else i^p for i in range(8))
 idx=[flags.index((t[q],tuple(sorted(t[i] for i in N)))) for q,N in flags]
 assert all(X[i][j]==X[idx[i]][idx[j]] for X in [P,L] for i in range(21) for j in range(21))
# Compression of O=line minus point
O=[[l-p for l,p in zip(rowL,rowP)] for rowL,rowP in zip(L,P)]
assert tr(O)==0
# P,L,O in the integer convention: each equals 21 times its true matrix.
R=mul(O,O)
assert mul(R,R)==scale(343,R) and tr(R)==343*12
assert all(sum(row)==0 for row in R)
for A in (P,L):
 assert mul(R,A)==scale(343,A)
assert tr(O)==0 and mul(R,O)==scale(343,O)
assert Q(tr(R),441)==Q(28,3)
# The support projection is R/343. The partial trace gives compression.
def compress(X,n):
 a=Q(sum(map(sum,X)),21*n);z=Q(tr(mul(P,X)),6*21*n)
 return (a,z,z)
def centered(t):
 return tuple(x-sum(t)/3 for x in t)
assert compress(R,343)==(0,1,1)
assert compress(O,21)==(0,-Q(7,9),-Q(7,9))
assert centered(compress(O,21))==tuple(-Q(7,9)*x for x in centered(compress(R,343)))
# Appendix E: support dimensions and purity. All arithmetic exact.
d=tr(R)//(343*2); a=2*d; f=len(flags); c=f-1-a
assert (d,a,c,f)==(6,12,8,21) and (a-c)**2==2*c
A=4*d*((2*d+1)*(f-1)-Q(d,c))
den=A/3
assert A==6222 and den==2074
spectrum=[4]*268+[3]
pur=Q(sum(x*x for x in spectrum),sum(spectrum)**2)
anti=Q(sum(x*y for i,x in enumerate(spectrum) for y in spectrum[i+1:]),sum(spectrum)**2)
assert 2*anti==1-pur and pur==Q(4297,1155625)
# Counting each active direction once, normalization from Ref. [3].
resp=tuple(-3*d*x*(1-pur)/den for x in centered(compress(R,343)))
assert resp==(a*(1-pur)/den,-d*(1-pur)/den,-d*(1-pur)/den)
assert resp[0]==Q(3,2)*(1-pur)/((2*d+1)*(f-1)-Q(d,c))
p=661+resp[0]; g=1466+resp[1]
assert p==Q(792138153593,1198383125) and g==Q(1756826207266,1198383125)
print('rank, trace square, 2 anti',a,Q(tr(R),441),2*anti)
print('support rule',resp,p,g)
print('raw squared response instead',tuple(x*Q(7,9) for x in resp))
# single-copy affine obstruction
def impurity(w):return 1-sum(x*x for x in w)
x=[Q(1),Q(0)];y=x[::-1]
assert impurity(x)==impurity(y)==0 and impurity([Q(1,2)]*2)==Q(1,2)
print('PASS')
# Orbit marks identify the three moving points, keeping four fixed singletons.
for weighted,expected in [(False,[14,56,56,56,168]),(True,[126,504,168,168,504])]:
    counts=[0]*5
    for triple in combinations(range(1,8),3):
        for x in range(1,8):
            if not weighted and x in triple and x!=triple[0]:continue
            counts[coord(triple,x)]+=6 if weighted else 2
    assert counts==expected
    contrasts=[[4,-1,0,0,0],[0,0,4,-1,-1],[0,0,0,3,-1]]
    assert all(sum(a*b for a,b in zip(row,counts))==0 for row in contrasts)
    assert all(sum(a*b*c for a,b,c in zip(u,v,counts))==0 for u,v in combinations(contrasts,2))
print('Gravity checks passed')
