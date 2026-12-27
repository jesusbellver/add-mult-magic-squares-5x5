# Some complementary results on small additive-multiplicative magic squares

Throughout, entries are pairwise distinct and all rows, columns and the two long diagonals have common sum and product. For order at least 2, the common product cannot be zero.

## 1. Order four over fields of characteristic zero

The positive-integer obstruction is classical (Cilleruelo and Luca, [On multiplicative magic squares](https://matematicas.uam.es/~franciscojavier.cilleruelo/Papers/CillerueloLucaEJC.pdf#page=3), p. 3). Here is a short exact certificate covering the sign branches as well, without any positivity assumption.

Write the matrix as

```
a b c d
e f g h
i j k l
m n o p
```

The following pairs have equal sums and their products have equal squares:

```
ad : no    am : hl    ap : gj    bc : mp    bn : gk
co : fj    dm : fk    dp : ei    eh : jk    fg : il
```

For example, the first identity follows from R1+D1+D2−R4−C2−C3 for line sums; the same combination in multiplicative notation yields (ad/no)^2=1. The accompanying script checks all ten line identities. Pairwise distinctness excludes equal products, since equal sums and products give the same unordered pair. Thus each identity must have the negative sign, e.g. ad=−no.

Scale to p=1. A general additive magic square with this normalization is

```
l-m+h       k+l-m-n+1+h-j  -k-l+2m+n-h+j  -l+m+n+o-h
k-h+j      -k-l+2m+n+o-h   l-m+1+h-j      h
-k-l+m+n+o+1-j   j          k              l
m                n          o              1
```

Substitute it into the ten quadratic equations xy+zw=0 above. The exact Gröbner basis over Q contains l² (equivalently, its reduction is zero), contradicting l≠0. The certificate uses only rational arithmetic and applies over every field of characteristic zero. In order three, the center is nonzero and the opposite corner pairs have the same sum and product immediately, so distinctness is impossible; order two is trivial. Together with the integer examples in this repository, this establishes minimum nontrivial order five over every characteristic-zero field.

## 2. A cyclotomic construction over a real quadratic field

Let φ=(1+√5)/2, ζ=exp(2πi/5), cᵣ=ζ^r+ζ^(−r), and let u be a cyclotomic integer. Set v=(ζ−ζ⁻¹)u, and, with indices modulo 5,

```
A_r = φ(1 − c_(2r+2))
B_r = u ζ^r + conjugate(u ζ^r)
C_r = v ζ^(2r) + conjugate(v ζ^(2r))
X_ij = A_(i+j) B_(i+2j) C_(i+3j).
```

All entries lie in Z[φ]. Each row, column and main diagonal permutes all three factor sequences. The other diagonal fixes A at A₄, and ∏ Aᵣ=A₄⁵, so all products are equal. For sums, the Fourier supports of A,B,C are respectively {0,±2},{±1},{±2}. The row and column resonances are (2,1,2) and (−2,−1,−2). The main diagonal has two further resonances (0,1,−2),(0,−1,2), which cancel because u conjugate(v)+conjugate(u)v=0. The antidiagonal has the same sum since A₄=−φ. Thus the construction always obeys the line identities, subject to nonzero distinct entries.

At u=1−2ζ the three sequences are

```
A = (1+2φ, φ−1, φ−1, 1+2φ, −φ)
B = (4−2φ, 3φ−1, φ, 2−3φ, φ−5)
C = (4+2φ, 3−6φ, 2+φ, 3φ−4, −5).
```

The resulting 25 entries are distinct and irrational, with S=30−35φ and P=−16500(7+10φ). It is not a common scalar multiple of a rational matrix: two entries are 4+12φ and −4+3φ, whose coefficient vectors are independent over Q.

## 3. A positive real algebraic example

A positive real solution can be certified without asserting rationality. Starting from a numerical lead by Lee Morgenstern ([discussion](https://groups.io/g/UnsolvedProblems/topics?after=1726466759687023919&page=7)), take the following rational center, divided by 10^10:

```
13772872042 10366470993  3374210784  7560000000  4147666453
 5421280720  6125737089 11760000000  2993682292 12920520171
 7412741809  2290919741 11250849212 11220000000  7046709509
 2773395835 10988092449  9130093818  4647537980 11682100190
 9840929866  9450000000  3706066457 12800000000  3424223949
```

Use the ten independent sum differences and the ten corresponding product differences (omit the last column, relative to row 1), fixing the five positions with zero-based row-major indices 3,7,13,21,23 at their center values. Let the resulting 25 polynomial equations be F(x)=0. For center c, radius ρ=10⁻⁸, and C=F′(c)⁻¹, the script certifies

- η=||CF(c)||∞ < 5×10⁻¹¹;
- λ=||C||∞ · 40ρ(max |cᵢ|+ρ)³ < 0.00021;
- η+λρ<ρ.

The Jacobian bound follows by differentiating each difference of two five-fold products. Therefore x↦x−CF(x) is a contraction of the box into itself. Its unique fixed point gives an isolated real algebraic solution with all entries positive and distinct. The omitted last column follows by taking the total sum and product in two ways. The Jacobian at the point is nonsingular; without the five fixing equations the local solution space is a smooth five-dimensional manifold.

This proves positive real algebraic existence, not positive rational or integer existence.

## Verification

Run `python verify_complementary.py` with SymPy installed. All checks use exact arithmetic.
