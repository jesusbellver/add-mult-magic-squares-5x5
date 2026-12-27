import sympy as sp

def lines(n):
    return ([[n*i+j for j in range(n)] for i in range(n)]
            + [[n*i+j for i in range(n)] for j in range(n)]
            + [[(n+1)*i for i in range(n)], [(n-1)*(i+1) for i in range(n)]])

# Check the order-four pair identities as integer combinations of lines.
L = lines(4)
incidence = sp.Matrix([[int(k in line) for k in range(16)] for line in L])
pairs = ["adno", "amhl", "apgj", "bcmp", "bngk",
         "cofj", "dmfk", "dpei", "ehjk", "fgil"]
# Each coefficient vector has zero total, and yields 2*(pair difference).
coeffs = [
    [1,0,0,-1,0,-1,-1,0,1,1],
    [-1,-2,-2,-1,2,1,1,0,1,1],
    [1,0,0,1,0,-1,-1,0,1,-1],
    [1,0,0,-1,0,1,1,0,-1,-1],
    [1,0,0,1,0,1,-1,0,-1,-1],
    [1,0,0,1,0,-1,1,0,-1,-1],
    [1,0,0,1,0,-1,-1,0,-1,1],
    [1,0,0,1,-2,-1,-1,0,1,1],
    [1,2,0,1,0,-1,-1,0,-1,-1],
    [-1,0,-2,-1,0,1,1,0,1,1],
]
for pair, q in zip(pairs, coeffs):
    v = [0]*16
    for ch, e in zip(pair, [2,2,-2,-2]):
        v[ord(ch)-97] += e
    assert sum(q) == 0 and sp.Matrix([q])*incidence == sp.Matrix([v])

H,J,K,L,M,N,O = variables = sp.symbols("h j k l m n o")
X = [
    L-M+H, K+L-M-N+1+H-J, -K-L+2*M+N-H+J, -L+M+N+O-H,
    K-H+J, -K-L+2*M+N+O-H, L-M+1+H-J, H,
    -K-L+M+N+O+1-J, J, K, L,
    M,N,O,1,
]
# Verify this is the full normalized linear solution, not a subfamily.
lin = incidence[1:,:] - sp.ones(9,1)*incidence[0,:]
assert lin.rank() == 8
assert lin*sp.Matrix(X) == sp.zeros(9,1) or all(sp.expand(t)==0 for t in lin*sp.Matrix(X))
assert X[-1] == 1 and sp.Matrix(X).jacobian(variables).rank() == 7
F = []
for pair in pairs:
    a,b,c,d = [X[ord(ch)-97] for ch in pair]
    F.append(sp.expand(a*b+c*d))
G = sp.groebner(F,*variables,domain=sp.QQ,order="grevlex")
assert G.reduce(L**2)[1] == 0
print("Order four: impossible.")

# Quadratic integer arithmetic, phi^2=phi+1.
def mul(x,y):
    a,b=x; c,d=y
    return (a*c+b*d,a*d+b*c+b*d)
A=[(1,2),(-1,1),(-1,1),(1,2),(0,-1)]
B=[(4,-2),(-1,3),(0,1),(2,-3),(-5,1)]
C=[(4,2),(3,-6),(2,1),(-4,3),(-5,0)]
X=[mul(mul(A[(i+j)%5],B[(i+2*j)%5]),C[(i+3*j)%5])
   for i in range(5) for j in range(5)]
assert len(set(X))==25 and all(b!=0 for a,b in X)
for line in lines(5):
    assert tuple(sum(X[k][j] for k in line) for j in range(2))==(30,-35)
    product=(1,0)
    for k in line: product=mul(product,X[k])
    assert product==(-115500,-165000)
assert X[0][0]*X[1][1]-X[0][1]*X[1][0]!=0
print("Order five: quadratic integer example verified.")

# Rational contraction certificate for the positive algebraic example.
c=sp.Matrix([sp.Rational(v,10**10) for v in [
    13772872042,10366470993,3374210784,7560000000,4147666453,
    5421280720,6125737089,11760000000,2993682292,12920520171,
    7412741809,2290919741,11250849212,11220000000,7046709509,
    2773395835,10988092449,9130093818,4647537980,11682100190,
    9840929866,9450000000,3706066457,12800000000,3424223949]])
rho=sp.Rational(1,10**8)
x=sp.symbols("x:25")
L=lines(5)
S=[sum(x[k] for k in line) for line in L]
P=[sp.prod(x[k] for k in line) for line in L]
indices=[1,2,3,4,5,6,7,8,10,11]
fixed=[3,7,13,21,23]
F=sp.Matrix([S[k]-S[0] for k in indices]+[P[k]-P[0] for k in indices]
            +[x[k]-c[k] for k in fixed])
sub=dict(zip(x,c))
C=F.jacobian(x).subs(sub).inv(method="DM")
eta=max(map(abs,C*F.subs(sub)))
cnorm=max(sum(map(abs,C.row(i))) for i in range(25))
lam=cnorm*40*rho*(max(map(abs,c))+rho)**3
assert eta<sp.Rational(5,10**11) and lam<sp.Rational(21,10**5)
assert eta+lam*rho<rho and min(c)>rho
assert min(abs(a-b) for i,a in enumerate(c) for b in c[:i])>2*rho
print("Order five: positive real algebraic solution certified.")
