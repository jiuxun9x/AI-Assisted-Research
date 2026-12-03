# Exact verification for 59a

This package contains the rational inputs for a finite Schur witness of
$K_2 < 0.3028252794909875948219$ and a fixed dyadic grid for the lower endpoint
$R > 0.3028252794909875948218$ of the manuscript's scalar root. The second
statement gives a lower bound for $K_2$ through Theorem 1.1 of the manuscript.

## Run the verifiers

Use Python 3.8 or later. Both checks use the standard library and read
[`certificate.json`](certificate.json). All arithmetic is integer or rational.

~~~sh
python3 -I -O verify.py
python3 -I -O verify.py --part all
~~~

The first command checks the upper bound. The second checks the upper bound and
the scalar lower endpoint. To check the latter separately, use `--part scalar`.

~~~text
PASS upper: K_2 < 0.3028252794909875948219
1431 coefficients; finite majorant >= 1 + 69363932872400/10^65
PASS scalar: R > 0.3028252794909875948218
207 intervals; 208 endpoints; max B_r(t) <= 9999999999999999999999635025893567/10^34
~~~

The upper check took about five seconds and the scalar check about two minutes
on an Apple silicon Mac. To check the files against the archive manifest, run
`shasum -a 256 -c SHA256SUMS` from this directory. On Linux,
`sha256sum -c SHA256SUMS` also works.

The scalar grid stores its ordered breakpoint numerators over $2^{38}$. The
verifier checks the endpoints and the order, recomputes every endpoint bound,
and applies the interpolation and tail allowances to each saved interval.

## Finite upper-bound witness

Use $t=35589544544644027/10^{17}$, $c=(1-t^2)/(1+t^2)$, $s=2t/(1+t^2)$, and $E=10^{30}$. Define

$$
N=1+is(z+w)-zw,\qquad D=1-c(z+w)+zw,\qquad
H_t=N/D,\qquad f=\frac{ED-N}{ED+N}.
$$

For $W=\operatorname{diag}(z,w)\begin{pmatrix}c&is\\is&c\end{pmatrix}$ and $v=(1,1)^{\mathsf T}/\sqrt{2}$, direct inversion gives $H_t=2v^*(I-W)^{-1}v-1$. The matrix multiplying $\operatorname{diag}(z,w)$ is unitary, so $\|W\|<1$ on the open bidisc. The real part of $(I+W)(I-W)^{-1}$ is
$(I-W^*)^{-1}(I-W^*W)(I-W)^{-1}>0$.
Thus $\operatorname{Re}H_t>0$ and $|f|<1$. Variable rotations identify this family with the bidegree $(1,1)$ family used in the Patel and Jacob entries. [Earlier witnesses](https://teorth.github.io/optimizationproblems/constants/59a.html#known-upper-bounds)

Write $t=u/v_0$ and set $M=v_0^2+u^2$, $C=v_0^2-u^2$, $S=2uv_0$. The denominator multiplied by $M$ is $A+B(z+w)+Jzw$, with $A=M(E+1)$, $B=-EC+iS$, and $J=M(E-1)$. The scaled numerator $U=M(ED-N)$ has coefficients $U_{00}=J$, $U_{10}=U_{01}=-EC-iS$, and $U_{11}=A$. For $a_{jk}=[z^jw^k]f$, define $P_{jk}=A^{j+k+1}a_{jk}$. Polynomial multiplication gives

$$
P_{jk}=A^{j+k}U_{jk}-B(P_{j-1,k}+P_{j,k-1})-AJ P_{j-1,k-1},
$$

with missing indices and coefficients set to zero. At $r_+=3028252794909875948219/10^{22}$ the program computes each of the $1431$ floors of $10^{65}|a_{jk}|r_+^{j+k}$ for $j+k\le52$. Dividing the sum by $10^{65}$ gives exactly $1+69363932872400/10^{65}$. The finite majorant exceeds one and is continuous in $r$, so the Schur function violates the Bohr inequality at a radius strictly below $r_+$.

A direct expansion gives a second way to check the coefficient computation. The coefficient of $z^jw^k$ in $(A+B(z+w)+Jzw)^{-1}$, multiplied by $A^{j+k+1}$, is

$$
 \sum_{\ell=0}^{\min(j,k)}
   \frac{(j+k-\ell)!}{(j-\ell)!(k-\ell)!\ell!}\,
   (-B)^{j+k-2\ell}(-AJ)^\ell .
$$

Multiplication by $U$ and the same integer rounding give the same finite sum.

## Scalar lower endpoint

Write $B_r(t)=\sum_{d\ge1}r^d\sum_{j+k=d}|[z^j w^k]H_t|$. For fixed $t$ its degree $d$ part comes from $2v^*W^dv$. On the boundary torus this homogeneous polynomial is bounded by $2$, so each degree $d$ coefficient is bounded by $2$. Truncating at degree $n$ leaves a tail of at most

$$
T_n=\frac{2r^{n+1}((n+2)-(n+1)r)}{(1-r)^2}.
$$

The unitary in $W$ is $A(t)=\exp(2i\arctan(t)X)$ for the matrix $X$ that exchanges the two coordinates. Its first two derivatives have operator norms at most $2$ and $4$. On the torus the product rule gives $\|\partial_t^2(2v^*W^dv)\|_\infty\le 8d^2$, a bound that also applies to each degree $d$ coefficient. The weighted coefficient vector through degree $n$ therefore has second derivative of $\ell^1$ norm at most $L=16r(1+2r)/(1-r)^4$. On an interval $[a,b]$, the linear interpolant of the vector has $\ell^1$ error at most $L(b-a)^2/8$ by the integral remainder formula.

At a rational endpoint $t=u/v_0$, the verifier uses the same $M,C,S$ to compute $I_{jk}=M^{j+k}[z^jw^k]D^{-1}$. The recurrence is $I_{00}=1$ and $I_{jk}=C(I_{j-1,k}+I_{j,k-1})-M^2I_{j-1,k-1}$ for $j+k>0$, with negative indices set to zero. The numerator of $[z^jw^k]H_t$ over $M^{j+k}$ is $(C+iS)(I_{j-1,k}+I_{j,k-1})-2M^2I_{j-1,k-1}$. Each modulus is rounded up after scaling. The verifier adds the interpolation allowance and tail to the larger of the two truncated endpoint bounds on each dyadic interval.

At $r_-=3028252794909875948218/10^{22}$, the $207$ accepted intervals cover $[0,1]$ with $208$ endpoint evaluations. With $n=52$ the resulting uniform bound is

$$
\max_{0\le t\le1}B_{r_-}(t)
\ \le\ \frac{9999999999999999999999635025893567}{10^{34}}\ <\ 1 .
$$

This proves $R>r_-$. The finite upper witness also implies $B_{r_+}(t)>1$ at its chosen $t$. Indeed, if $B_{r_+}(t)\le1$, the geometric expansion of $f=2E/(E+H_t)-1$ in $H_t-1$ bounds its majorant by $(E-1)/(E+1)+2E/((E+1)E)=1$, contradicting the finite check. The exact checks therefore give $r_-<R<r_+$, an interval of width $10^{-22}$ for the manuscript's scalar root.

## Parameter selection and grid generation

The witness uses the existing Patel and Jacob bidegree $(1,1)$ family. Taking
$x=1.2269592700391990$ from the reported numerical ratio $T/L$ suggested the
fixed rational $t$ obtained by rounding $\sqrt{1+x^2}-x$ down to 17 decimal
places. The exact check uses the listed rational value. The 59a submission
uses the finite certified radius and its exact majorant. [Prior construction and numerical ratio](https://teorth.github.io/optimizationproblems/constants/59a.html#known-upper-bounds)

To reproduce the dyadic partition by bisection, run the optional generator
and compare the file it emits.

~~~sh
python3 -B search/generate_scalar_grid.py > /tmp/bohr-59a-regenerated.json
cmp certificate.json /tmp/bohr-59a-regenerated.json
~~~

OpenAI Codex prepared this numerical refinement, its verifier, and its
documentation. The finite upper bound follows from the Schur witness and its
coefficient sum. Applying the scalar lower endpoint to $K_2$ requires the
manuscript's global reduction and its own endpoint certificate.
