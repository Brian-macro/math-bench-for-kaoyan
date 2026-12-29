"""Exact & numerical verification of all computational problems in Math III Bench v1."""
import math
from fractions import Fraction

def mat_mul(A, B):
    n, m, p = len(A), len(B), len(B[0])
    return [[sum(A[i][k] * B[k][j] for k in range(m)) for j in range(p)] for i in range(n)]

def mat_T(A):
    return [[A[j][i] for j in range(len(A))] for i in range(len(A[0]))]

def det3(M):
    return (M[0][0]*(M[1][1]*M[2][2] - M[1][2]*M[2][1])
          - M[0][1]*(M[1][0]*M[2][2] - M[1][2]*M[2][0])
          + M[0][2]*(M[1][0]*M[2][1] - M[1][1]*M[2][0]))

def det4(M):
    total = Fraction(0)
    for c in range(4):
        sub = [[M[r][j] for j in range(4) if j != c] for r in range(1, 4)]
        total += ((-1)**c) * M[0][c] * det3(sub)
    return total

def simpson(f, a, b, n=2000):
    h = (b - a) / n
    s = f(a) + f(b)
    for i in range(1, n):
        s += (4 if i % 2 == 1 else 2) * f(a + i * h)
    return s * h / 3

# Q1: lim_{x->0} (e^{2x} - sqrt(1+4x)) / (x sin x) = 4
x = 1e-5
assert abs((math.exp(2*x) - math.sqrt(1+4*x)) / (x * math.sin(x)) - 4.0) < 1e-4

# Q2: int_0^1 dx / (1+sqrt(x))^2 = int_0^1 2t/(1+t)^2 dt = 2 ln 2 - 1
assert abs(simpson(lambda t: 2*t/((1+t)**2), 0.0, 1.0) - (2*math.log(2) - 1)) < 1e-12

# Q3: z + 2 e^z = 2 + 3x^2 - 3y at (1,1) => z=0, dz = 2dx - dy
assert 0 + 2*math.exp(0) == 2 + 3 - 3

# Q5: a=3, b=-2 => lim (3sin x - 2x cos x - x)/x^3 = 1/2
x = 1e-3
assert abs((3*math.sin(x) - 2*x*math.cos(x) - x) / (x**3) - 0.5) < 1e-5

# Q6: Q=120-2P, C=200+12Q+0.5Q^2 => Q*=24, P*=48, |Ed|=4
L = lambda Q: (60 - 0.5*Q)*Q - (200 + 12*Q + 0.5*Q*Q)
assert L(24) > L(23.99) and L(24) > L(24.01)

# Q7: int_1^inf ln(x)/x^3 dx = 1/4
assert abs(simpson(lambda u: -math.log(u)*u if u > 0 else 0.0, 1e-12, 1.0, 4000) - 0.25) < 1e-7

# Q9: y(x) = (1 + x - 0.5 x^2) e^{-x}
y9 = lambda x: (1 + x - 0.5*x*x)*math.exp(-x)
for xv in [0.5, 1.5, 4.0]:
    assert abs(y9(xv) + simpson(y9, 0.0, xv, 1000) - (xv*math.exp(-xv) + 1.0)) < 1e-9

# Q11: 20*sqrt(2)/9
assert abs(simpson(lambda t: (8/3)*(math.sin(t)**3), math.pi/4, 3*math.pi/4) - 20*math.sqrt(2)/9) < 1e-10

# Q13: x_1=1, x_{n+1}=(3x_n+4)/(x_n+3) -> 2
xn = 1.0
for _ in range(50):
    xn_next = (3*xn + 4)/(xn + 3)
    assert xn_next >= xn and xn_next < 2.0 + 1e-12
    xn = xn_next
assert abs(xn - 2.0) < 1e-12

# Q15: sum_{n=0}^inf (n+1)/(n! 2^n) = 1.5 * sqrt(e)
assert abs(sum((n+1)/(math.factorial(n)*(2**n)) for n in range(30)) - 1.5*math.sqrt(math.e)) < 1e-12

# Q17: 4x4 arrow determinant = -80
M17 = [[Fraction(1),Fraction(2),Fraction(2),Fraction(2)],
       [Fraction(2),Fraction(2),Fraction(0),Fraction(0)],
       [Fraction(2),Fraction(0),Fraction(3),Fraction(0)],
       [Fraction(2),Fraction(0),Fraction(0),Fraction(4)]]
assert det4(M17) == -80

# Q22: a=-2 general solution (-1,-1,0) + k(1,1,1)
for k in [-3, 0, 5]:
    x1, x2, x3 = -1+k, -1+k, k
    assert -2*x1 + x2 + x3 == 1 and x1 - 2*x2 + x3 == 1 and x1 + x2 - 2*x3 == -2

# Q23: Q^T A Q = diag(4,1,1)
A23 = [[2,1,-1],[1,2,-1],[-1,-1,2]]
Q23 = [[1/math.sqrt(3), 1/math.sqrt(2), 1/math.sqrt(6)],
       [1/math.sqrt(3), -1/math.sqrt(2), 1/math.sqrt(6)],
       [-1/math.sqrt(3), 0.0, 2/math.sqrt(6)]]
QTQ = mat_mul(mat_T(Q23), Q23)
QTAQ = mat_mul(mat_mul(mat_T(Q23), A23), Q23)
for i in range(3):
    for j in range(3):
        assert abs(QTQ[i][j] - (1 if i==j else 0)) < 1e-12
        assert abs(QTAQ[i][j] - ([4,1,1][i] if i==j else 0)) < 1e-12

# Q25: P^{-1} A P = J
A25 = [[Fraction(4),Fraction(-2),Fraction(-1)],
       [Fraction(2),Fraction(0),Fraction(-1)],
       [Fraction(1),Fraction(-1),Fraction(1)]]
P25 = [[Fraction(1),Fraction(1),Fraction(1)],
       [Fraction(1),Fraction(0),Fraction(1)],
       [Fraction(0),Fraction(1),Fraction(1)]]
J25 = [[Fraction(2),Fraction(1),Fraction(0)],
       [Fraction(0),Fraction(2),Fraction(0)],
       [Fraction(0),Fraction(0),Fraction(1)]]
assert det3(P25) == -1
assert mat_mul(A25, P25) == mat_mul(P25, J25)

# Q27: D(X-2Y)=2, E[(X-2Y)^2]=3
assert Fraction(1) + 4*Fraction(1,4) == 2
assert 2 + (Fraction(2) - 2*Fraction(1,2))**2 == 3

# Q31: rho_XY = sqrt(3)/3
EX = simpson(lambda x: 6*x*x*(1-x), 0, 1)
EX2 = simpson(lambda x: 6*(x**3)*(1-x), 0, 1)
EY = simpson(lambda y: 3*(y**3), 0, 1)
EY2 = simpson(lambda y: 3*(y**4), 0, 1)
EXY = simpson(lambda x: 3*(x**2)*(1-x**2), 0, 1)
rho = (EXY - EX*EY) / math.sqrt((EX2 - EX**2)*(EY2 - EY**2))
assert abs(rho - math.sqrt(3)/3) < 1e-10

# Q34: E(Y) = (1 - e^{-lam})/lam - e^{-2lam}
lam = 1.7
EY_lotus = simpson(lambda x: x*lam*math.exp(-lam*x), 0, 1) + (math.exp(-lam) - math.exp(-2*lam))
EY_exact = (1 - math.exp(-lam))/lam - math.exp(-2*lam)
assert abs(EY_lotus - EY_exact) < 1e-10

print("All Math III Bench v1 verifications passed!")
