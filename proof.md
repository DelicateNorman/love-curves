# How many samples identify two seismic layers?

**Five common frequencies on the fundamental Love branch**

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)  
Equal contributions / 26 December 2026 / Newly posed problem

## 1. The sixth frequency

Consider a horizontally stratified, isotropic, lossless elastic half-space with depth $z\ge0$, density one and shear modulus
$$
 m(z)=
 \begin{cases}
 a & 0<z<h,\\
 b & h<z<h+l,\\
 1 & z>h+l,
 \end{cases}
 \qquad P=(a,b,h,l),\qquad 0<a<b<1,\quad h,l>0.
$$
The entries $a,b$ are **squared** shear speeds. Fix common units, including the length unit. At angular frequency $\omega>0$, seek a positive real wavenumber $k$ and nonzero real displacement $w\in L^2(0,\infty)$ satisfying
$$
  -(m w')'+ k^2 m w=\omega^2 w,\qquad w'(0)=0,
  \qquad w,\ m w'\ \text{continuous across interfaces}.
$$
Use only the fundamental Love wave, characterized by $w>0$ after a choice of sign. Write $c_P(\omega)=\omega/k$ for its phase speed.

**Question.** Can two distinct profiles $P,Q$ in this class satisfy $c_P(\omega_i)=c_Q(\omega_i)$ at **six distinct positive frequencies**? The frequencies can be chosen with the profiles. Tangential contacts count once. No limit at zero or infinity counts.

**Results for review.** We give a five-frequency example and prove that ambiguous frequency quintuplets have nonempty interior. For one finite layer the sharp maximum is one. For two finite layers a uniform finite maximum exists, and almost every ordered nine-frequency design identifies every profile, with a Lipschitz inverse on compact parameter sets. These last two results do not prove a bound of eight, let alone five, for arbitrary pairs of profiles.

The distinction matters when only the fundamental branch can be picked. A fit with zero error at five separate frequencies can represent very different second layers, even with strictly increasing speeds and no unknown density.

\newpage

## 2. Forward branch and coordinates

The equation in Section 1 is the shear-horizontal surface-wave equation of [1, (1)–(4)] in our units. We give the details needed for the sample count. Start at fixed $k>0$ and set $u=c^2$. On $H^1(0,\infty)$ take
$$
 U_P(k)=\inf_{w\ne0}
 \frac{\int_0^\infty m(w^2+k^{-2}w'^2)\,dz}{\int_0^\infty w^2\,dz}.
$$
It is less than one: take a function equal to one on the finite layers and taper it to zero over a sufficiently long additional interval. In the numerator minus the denominator there is a fixed negative contribution and the derivative cost tends to zero.

The infimum is attained. A normalized minimizing sequence is bounded in $H^1$; take a weak limit, with strong $L^2$ convergence on the finite layers. Subtract $U_P(k)$ times the squared norm from the numerator. Only the negative terms on the finite layers require local strong convergence for lower semicontinuity. The limit cannot vanish: the derivative term plus $(1-U_P(k))\int w^2$ is bounded below on the sequence by $1-U_P(k)>0$, while $\int(1-m)w^2$ would tend to zero.

A minimizer can be taken nonnegative and solves the stated equation at $\omega=k\sqrt{U_P(k)}$. A zero, including at an interface or the free surface, would force zero displacement and flux and thus the identically zero solution. Initial data give simplicity; a different eigenvalue at this $k$ cannot have a positive eigenfunction by orthogonality. Also $U_P(k)>a$, since the minimizer has nonzero derivative energy.

As $k$ increases, $U_P(k)$ strictly decreases by testing with the preceding minimizer. It tends to $a$ at infinity by testing inside the top layer. It tends to one at zero: a normalized minimizer has $\|w'\|_2\le k/\sqrt a$ and $\|w\|_\infty^2\le2\|w\|_2\|w'\|_2$, so $\int(1-m)w^2\to0$. Continuity follows by comparison in the quotient as $k$ varies. Finally $k^2U_P(k)$ increases by at least $a(k_2^2-k_1^2)$ between $k_1<k_2$. Thus frequency ranges bijectively over $(0,\infty)$.

Write $k=K_P(u)$ for the inverse to $U_P$. It decreases from infinity to zero on $(a,1)$. Each common point of two such inverse graphs gives a distinct common frequency $k\sqrt u$, and conversely.

\newpage

## 3. Transfer and strict derivatives

Normalize the initial displacement to one and set $q=-mw'/k$. In a layer with modulus $s$ and thickness $H$, transfer the column $(w,q)^t$ downwards by
$$
 \begin{aligned}
 T(s,H)&=\exp\left(kH\begin{pmatrix}0&-1/s\\u-s&0\end{pmatrix}\right)
     =\begin{pmatrix}C&-D/s\\(u-s)D&C\end{pmatrix},\\
 z_*&=(kH)^2(u-s)/s,\qquad
 C=\sum_{j\ge0}\frac{(-z_*)^j}{(2j)!},\quad
 D=kH\sum_{j\ge0}\frac{(-z_*)^j}{(2j+1)!}.
 \end{aligned}
$$
Let $(W,Q)^t=T(b,l)T(a,h)(1,0)^t$, $d=\sqrt{1-u}$, and put
$$
                         F_P(u,k)=Q-dW.
$$
This equation uses the decaying basement solution $W\exp(-kd(z-h-l))$. The series include $u=b$ without any singularity. Zeros of $F_P$ require the positivity check in Section 1.

**Analyticity.** At a positive mode $F_u>0$. Indeed the quantity $wq_u-qw_u$ starts at zero and has derivative $kw^2$ in depth. At the basement this gives
$$
 W F_u=k\int_0^{h+l}w^2\,dz+W^2/(2d)>0.
$$
Thus $U_P(k)$ is real analytic, jointly in $k$ and parameters: on each continued root the mode stays positive by compactness on the two finite layers rescaled to fixed intervals and by the explicit tail.

Differentiating the stationary quotient with respect to $k$ now gives, with all integrals over the half-line,
$$
 U_P'(k)=-\frac{2\int m w'^2}{k^3\int w^2}<0,
 \qquad (k^2U_P(k))'=\frac{2k\int m w^2}{\int w^2}>0 .
$$
One can differentiate the eigenfunction at fixed layer geometry by the transfer formula and the exponentially decreasing tail. It follows that $K_P(u)$ and $c_P(\omega)$ are also jointly analytic. At a root $F_k=-F_u U'_P(k)>0$ and
$$
      F_u-\frac{k}{2u}F_k=F_u\left(1+\frac{kU_P'}{2u}\right)>0 .
$$
The latter is the derivative in $u$ when $\omega$ is kept fixed.

\newpage

## 4. A sign test that excludes overtones

Suppose $a<u<1$, $k>0$, the transferred displacement is positive at both interfaces, and each $z_*$ of Section 3 is less than 4. Then the solution launched at the surface is positive on both layers. With $z_*>0$ two successive zeros would need phase distance $\pi>2$, and a nontrivial solution cannot have a double zero. For $z_*\le0$, a linear or hyperbolic solution with positive ends stays positive.

Continue this trial function $w$ by the decaying exponential, without enforcing flux continuity at $H_0=h+l$. For any compactly supported smooth $\psi$ on the closed half-line, the ground-state transform gives
$$
 \int \left[m\psi'^2+k^2(m-u)\psi^2\right]
 =\int m w^2\left|(\psi/w)'\right|^2
 -\frac{kF_P(u,k)}{W}\psi(H_0)^2 .
$$
Indeed the boundary coefficient is the left flux minus the right flux, divided by $W$. First integrate on each piece and use the free surface condition. There is no term left at the first interface. For $F_P<0$ this proves nonnegativity of the left side, by density also on $H^1$. Equality for its positive minimizing mode at $U_P(k)=u$ would contradict the strict trace contribution. For $F_P>0$, using $w$ itself gives a strictly negative value (the boundary term at infinity vanishes). Thus
$$
             \operatorname{sign} F_P(u,k)=\operatorname{sign}(k-K_P(u)). \tag{1}
$$

**Necessity near a root.** These sufficient positivity checks always hold at a fundamental point and persist nearby. In the oscillatory top layer the initial cosine must have phase less than $\pi/2$ at the first interface. If the second layer is oscillatory it starts with positive displacement and strictly negative derivative. Its phase length must likewise be less than $\pi/2$. In the other cases $z_*\le0$ there.

**Comparing profiles.** At a common probe $(u,k)$, opposite signs in (1) strictly order the two inverse curves. Alternating this order at $r+1$ strictly decreasing values of $u$ proves at least $r$ distinct common frequencies. This test requires neither estimated mode numbers nor a tolerance for equality of two nearly coincident roots.

\newpage

## 5. Two different profiles with at least five shared frequencies

Take the following exact decimals, in order $(a,b,h,l)$:
$$
 \begin{aligned}
 P_A&=(0.1071,0.3251,0.8941,0.2744),\\
 P_B&=(0.1076,0.8568,0.9623,0.8747).
 \end{aligned}
$$
The entries in the last two columns enclose $10^6F$ with error less than $0.1$ each. The $u$ and $k$ entries are exact probes, **not** intersections.
$$
 \begin{array}{c|r|r|r}
 u& k&10^6F_A&10^6F_B\\\hline
 0.998&0.045336&-9.3&9.8\\
 0.925&0.25731&61.4&-73.8\\
 0.50&0.68063&-206.2&284.7\\
 0.23&1.3821&276.6&-870.8\\
 0.14&2.8330&-356.0&1995.0\\
 0.12&4.6662&957.6&-20286.6
 \end{array}
$$

The phase and endpoint checks in Section 4 pass throughout this table. Hence there is at least one intersection in each of the five gaps. Section 6 gives exact arithmetic for this argument. A separate proof by matrix exponentials in Sections 7–8 encloses five intersections and verifies persistence under changes in the sampled frequencies.

![](profiles.png)

The plot is illustrative. The numbers mark rounded angular frequencies; the vertical difference is $10^6(c_A/c_B-1)$. The first crossing can be hard to see without the inset. The profiles have nearly equal top speeds but different thicknesses and second-layer speeds. We do not infer a global upper bound from this plot.

\newpage

## 6. A rational test, including the case of contacts

The input to check.py consists of rational models and rational probes. Evaluate the two series in Section 3 by rational interval arithmetic. For either denominator $(2j+i)!$, $i=0,1$, truncate after $j=n$ and require
$$
 2|z_*|\le (2n+1+i)(2n+2+i).
$$
Every subsequent ratio of term magnitudes is at most one half. Thus the absolute value of the last included term bounds the entire tail. Use the integer floor of $10^n\sqrt{1-u}$ and the next integer to enclose $10^nd$. Interval addition and multiplication now suffice for the propagation. The data in Section 5 use $n=20$; audit.py also checks the displayed rounding. Increasing $n$ gives arbitrarily small error at any fixed rational input.

**Claim.** If any two profiles agree at six frequencies, there is a certificate with rational data and seven probes as above.

For the moment assume the inverse graphs are not identical (proved in Section 10). On their common open interval put
$$
                        G(u)=\log(K_A(u)/K_B(u)).
$$
Choose disjoint small closed intervals, each with one of the six zeros in its interior and nonzero values at both ends. This is possible by analyticity. Multiply **both thicknesses** of A by $e^\epsilon$. This divides its inverse wavenumber by $e^\epsilon$, making the new difference $G-\epsilon$. The transfer depends on length and $k$ through their product.

Take either sign of $\epsilon$, its magnitude smaller than every absolute endpoint value. A selected interval with opposite endpoint signs still has a strict alternation. If the two endpoint signs agree, one choice of perturbation gives two alternations, using the old zero in between; the other gives at least zero. Summed over both choices there are at least twelve alternations, so one choice has at least six. Concatenating these finite lists and deleting consecutive repetitions of a sign preserves at least that many changes.

For each retained $u$ choose a $k$ strictly between the two roots. For the **near-root** checks of Section 4, this choice can be made simultaneously for both profiles: first choose the six intervals sufficiently small around the original common points, then shrink the perturbation. The positivity and strict phase inequalities hold in open neighborhoods of the original points for both profiles. All the inequalities at the chosen probes are now strict and survive rational perturbation of both the models and the probes. A sufficiently large common truncation order will work. This argument proves existence of a finite witness, not a search bound.

\newpage

## 7. Root enclosures by an independent calculation

To prove robustness in frequency, use the same two exact profiles but solve $f=(F_A,F_B)^t=0$ in coordinates $(u,k)$. The following are approximate centers. **The exact decimal centers for reproduction are in centers.txt**, in this order. Use closed squares of radius $10^{-24}$ in the maximum norm about those exact centers.
$$
\begin{array}{c|r|r|r}
 u&k&\omega \text{ at root}&\det D f\text{ at root}\\\hline
 .979817622&.140754516& .139326895&-.002708\\
 .766235523&.425884919& .372797853& .003282\\
 .332061455&.974343125& .561463022&-.010851\\
 .151105286&2.424194945& .942339444& .167805\\
 .122131542&4.301011299&1.503088330&-5.823280
\end{array}
$$
Here the first three columns are within $10^{-9}$ and the last within $10^{-5}$ of the respective true values. In particular each intersection is transverse. These computations are not required for the sign proof in Section 5.

**Enclosure procedure.** In each layer form the exponent $A$ of the matrix in Section 3. Integrate on a unit length, simultaneously propagating the column $x=(w,q)^t$ and its six derivatives for $u,k,a,b,h,l$. The block equations are
$$
             \dot x=Ax,\qquad
             \dot x_j=Ax_j+(\partial_j A)x .
$$
Use one $14\times14$ matrix exponential per layer and zero initial derivatives at the surface. This treats variations in physical thickness by differentiating the exponent. For $F=Q-dW$, the $u$ derivative includes $W/(2d)$.

For each square $X$ with center $x_0$, set $L=(Df(x_0))^{-1}$. Using 256-bit ball arithmetic in regular.py, enclosing both the center operations and the variations on the whole square, gives
$$
 \|L f(x_0)\|_\infty<10^{-28},\qquad
 \sup_X\|I-LDf\|_\infty <10^{-10}
$$
with the maximum row-sum matrix norm. Thus $x\mapsto x-Lf(x)$ is a strict contraction of $X$ into itself. It has a unique fixed point there. The positivity and phase checks hold on each whole square. In particular these are five true fundamental intersections.

\newpage

## 8. Stability of ambiguity under changes of the sample points

Let $u_i(P)=c_P(\omega_i)^2$ at the five **exact** common frequencies of Section 7. Define the $5\times8$ derivative $D$ of
$$
             (P,Q)\longmapsto (u_i(P)-u_i(Q))_{i=1}^5
$$
at $(P_A,P_B)$, with columns in order $a,b,h,l$ for A followed by the same for B. In each row the block for A and the negative of the block for B are calculated from the corresponding profile by
$$
        \partial_{\theta}u_i=
             \frac{-F_{\theta}}{F_u-(k/(2u)) F_k}, \qquad \theta=a,b,h,l .
$$
Holding frequency fixed here is essential. The formula follows by inserting $k=\omega_i/\sqrt u$. The denominator is positive by Section 3.

**Rank certificate.** Use the derivative enclosures of Section 7 on each root square. All 56 five-column minors have magnitude greater than $2\cdot10^{-11}$. For example the minor with columns $1,3,4,5,6$ (numbered from one) is in
$$
                 [1.55078620,\ 1.55078621]\cdot 10^{-6}.
$$
Each of the two $5\times4$ blocks separately has all five four-row determinants less than $-5\cdot10^{-6}$, in increasing row order. The script tests all these strict magnitude or sign bounds, with no rounding to displayed frequencies in the tests.

**Consequences.** The implicit function theorem, using any invertible five-column submatrix, now gives distinct matching profiles for every ordered frequency quintuplet in an open neighborhood. We can even keep the other three model parameters fixed at their original values. Distinctness and all strict layer inequalities persist after shrinking the neighborhood. This does not say that a *fixed* pair still matches when the frequencies change.

For any four of the five samples, both individual model-to-data maps have invertible derivatives. Thus near those four frequencies and readings, **each nearby set of four readings**, with nearby sampling frequencies, has solutions near both profiles. This follows by applying the implicit function theorem to the models separately. For five readings we only claim ambiguity for some readings at each nearby design.

\newpage

## 9. One finite layer: the maximum is one

Drop the middle layer. For a layer of modulus $a$ and thickness $h$ over the unit half-space, positivity requires the first cosine branch. Matching to the tail gives
$$
 K_{a,h}(u)=\frac{1}{h}\sqrt{\frac{a}{t}}\,\arctan r,\qquad
 t=u-a,\qquad r=\sqrt{\frac{1-u}{at}} .
$$
This is the elementary dispersion relation, also implicit in [1, Section 4]. We show that two distinct such inverse curves intersect at most once, and that one intersection is attainable.

Define
$$
 B=\frac{r}{(1+r^2)\arctan r},\qquad
 H=B-\frac{1-r^2}{1+r^2},\qquad
 L=-2\partial_u\log K_{a,h}.
$$
For $r>0$, $0<B<1$ since $\arctan r>r/(1+r^2)$ by integration. Also $\arctan r<r$ gives $H>0$, and $B<1$ gives $H<2r^2/(1+r^2)$. Logarithmic differentiation gives $rB'(r)=-BH$ and
$$
 L=\frac{1+(1-a)B/(1-u)}{t},
 \qquad
 t^2\partial_a L=1+B-\frac{1-a}{1-u}\,BH\,\frac{a-t}{2a}.
$$
In the last derivative $u$ is fixed. If $a\le t$ the subtracted term is nonpositive. Otherwise it is strictly less than
$$
 B\,\frac{1-a}{1-u}\,\frac{r^2}{1+r^2}\,\frac{a-t}{a}
 = B\,\frac{1-t/a}{1-t}< B.
$$
Thus $\partial_a L>0$. For different moduli, the log ratio of the two curves is strictly monotone in $u$ throughout their common interval. For equal moduli and different thicknesses the ratio is a constant different from one. Finally choose two different moduli and adjust one thickness to make the two values of $K$ agree at any desired $u$ in the overlap.

The same inference from the number of parameters would predict three crossings for two layers. Section 5 rules out that prediction. Monotonicity of each dispersion curve in frequency by itself imposes no such bound.

\newpage

## 10. Recovering the whole profile from one branch

For two finite layers first recover $a$ from the limit at high frequency. Near this limit take $a<u<b$ and let
$$
 A=\sqrt{a(u-a)},\qquad B=\sqrt{b(b-u)},\qquad d=\sqrt{1-u}.
$$
Here $d>B$ since $d^2-B^2=(1-b)(1+b-u)>0$. Transfer the basement ratio $q/w=d$ upward through the second layer. Matching at the first interface gives
$$
 Y=B\frac{d+B\tanh(klB/b)}{B+d\tanh(klB/b)},\qquad
 k=\frac{a}{hA}\arctan(Y/A),\qquad k=K_P(u).
$$
As $u\downarrow a$, $k\to\infty$ and $Y=B+O(e^{-2klB/b})$. Thus
$$
              K_P(u)=\frac{\pi a}{2hA}
                        -\frac{a}{h\sqrt{b(b-a)}}+O(u-a). \tag{2}
$$
Indeed $Y$ stays bounded away from zero and the leading behavior of $k$ makes the exponential smaller than any power of $u-a$. Expand $\arctan(Y/A)=\pi/2-\arctan(A/Y)$. The leading coefficient determines $h$; the constant term then determines $b$, as $b(b-a)$ strictly increases for $b>a$. Finally $l$ is determined by any one point with $a<u<b$: at fixed $k,u$, $Y$ strictly decreases with $l$, by $d>B$.

This is an exact-data argument; the last step can be very poorly conditioned. Equality on any open frequency interval would imply equality on the full branch by analyticity, and hence identical profiles. Likewise equality of $K$ on a subinterval forces $a$ to agree first, since otherwise only one graph would diverge at the larger lower endpoint.

**Infinitesimal version.** The four parameter derivatives of the full branch are independent as functions. To see this let $x=u-a$, $C=\pi\sqrt a/(2h)$ and $D=-a/(h\sqrt{b(b-a)})$. At fixed $u$ the leading terms of $K_a,K_h,K_b$ are respectively
$$
         (C/2)x^{-3/2},\qquad -(C/h)x^{-1/2},\qquad \partial_b D>0 .
$$
The $l$ derivative tends to zero but is nonzero at every $a<u<b$. We justify differentiation on the next page.

\newpage

## 11. A uniform bound and nine generic samples

**Derivative details for (2).** Put $r=\sqrt{u-a}$, $k=y/r$ in the matching equation. For parameters near a fixed profile, near $y=C>0$ and $r\downarrow0$, write $\tanh(ylB/(rb))$ in terms of $\exp(-2ylB/(rb))$. Extend this exponential by zero for $r\le0$. This extension is smooth, also in parameters, since every derivative on the positive side is bounded by a polynomial in $1/r$ times an exponentially decreasing factor. Then
$$
 y=\frac{\sqrt a}{h}\left(\frac\pi2-\arctan(\sqrt a\,r/Y)\right)
$$
has a smooth solution by the implicit function theorem: the right side has zero $y$ derivative at $r=0$. Thus $y=C+Dr+O(r^2)$ with smooth remainder after division by $r^2$. Differentiating at fixed $u$ gives Section 10's leading terms. Moreover $Y$ decreases strictly with negative derivatives in $k$ and $l$, so $K_l<0$ by implicit differentiation. Successive comparison of orders proves independence. Changing from $K_P(u)$ to the squared phase speed at fixed $\omega$ multiplies the derivative row by a nonzero scalar since $(\sqrt u K_P(u))'<0$ by Section 3.

**Uniform finiteness.** We use cell decomposition in the o-minimal structure $\mathbb R_{\rm an,exp}$ [3,4]. It permits arithmetic, order, restricted analytic functions, real exponentiation and quantification. Definable subsets of a line are finite unions of points and intervals. In a definable family the number of components in a one-dimensional fiber is bounded uniformly.

The fundamental graph is definable: require $F=0$, the two positive endpoints and the phase restrictions in Section 4. For $0\le z_*\le4$ both series functions are restricted analytic; for $z_*<0$ they are given by hyperbolic functions via exponentials. No unrestricted oscillatory function is needed. The graph of $c_P$ and its derivatives are then definable by change of variables and the definition of derivative. The frequency set of intersections for each distinct pair has no interval by Section 10, so is finite, with a uniform bound independent of all eight parameters. This gives no small numerical bound.

\newpage

## 12. Sampling, stability and an independent sensitivity check

Consider all pairs of distinct profiles together with nine ordered positive frequencies at which the profiles agree. This definable set in $8+9$ variables has finite fibers over the first eight. It thus has dimension at most eight: decompose into cells with those coordinates first; each remaining coordinate can only be a graph. Its projection into the nine frequency coordinates has measure zero, by the dimension bound or by covering each smooth cell by countably many locally Lipschitz charts of dimension at most eight. For every design outside this exceptional set the sampling map $P\mapsto(c_P(\omega_i)^2)_{i=1}^9$ is injective on the entire parameter domain.

The same argument applied to profiles and unit parameter directions (dimension $4+3$) rules out failure of full derivative rank for almost every design: no directional derivative can vanish on an interval, by analyticity and Sections 10–11. Both statements hold simultaneously. On a compact subset the inverse is then Lipschitz. Otherwise take pairs with ratio of data distance to profile distance tending to zero. Compactness and injectivity force a common limit. Pass also to a limit of unit secant directions. Differentiability with continuous derivative gives a nontrivial null direction there, a contradiction. Using speed instead of squared speed makes no difference on such a compact set. There is no uniform conditioning claim as parameters approach the boundary.

**Independent computation for Section 8.** For variations at fixed $\omega$ put $M=\int m w^2$. The variational derivative of $u=\omega^2/k^2$ for a modulus change in layer $I$ is
$$
           \frac{u}{M}\int_I (w^2+q^2/m^2)\,dz .
$$
Moving one interface down, with moduli $s,t$ above and below, gives instead
$$
         \frac{u}{M}\left[(s-t)w^2+(1/t-1/s)q^2\right]_{\rm interface}.
$$
Indeed differentiate $\int[mw'^2+(k^2m-\omega^2)w^2]=0$. The bulk variation of the eigenfunction cancels by the equation. At the moving interface the difference of its two variations is $w'_{\rm below}-w'_{\rm above}$ by continuity. The resulting flux term reverses the sign of the jump in $mw'^2$. Solve for the variation of $k^2$ to obtain the formulas. A change of $h$ moves both interfaces. Integrating upward from the basement with $W=1$ reproduces the 40 entries numerically; the rank proof uses the ball computation instead.

\newpage

## 13. Scope and references

**Origin.** We pose the six-frequency question for the class in Section 1. Unknown densities, velocity reversals, higher modes, anisotropy, continuous depth profiles and noisy measurements are outside the question. The number of samples is for phase speed at fixed frequencies. Matching a group velocity or matching only approximate picks has a different meaning.

1. M. V. de Hoop, J. Garnier, A. Iantchenko and J. Ricaud, [Inverse problem for Love waves in a layered, elastic half-space](https://doi.org/10.1088/1361-6420/ad2781), Inverse Problems (2024), [arXiv:2302.08173v3](https://arxiv.org/abs/2302.08173v3). Equations (1)–(4) give the forward model. Theorem 1.1 and Corollary 1.2 give branch behavior and limiting speeds. Proposition 1.5 and the discussion after Conjecture 1.6 use high-frequency counts of branches. The branch-counting question differs from counting intersections of just the two fundamental curves of different models.
2. M. V. de Hoop, A. Iantchenko, R. D. van der Hilst and J. Zhai, [Semiclassical inverse spectral problem for seismic surface waves in isotropic media: part I. Love waves](https://doi.org/10.1088/1361-6420/ab8446), Inverse Problems (2020), [preprint](https://arxiv.org/abs/1908.10529v1). A different recovery setting, with smooth coefficients and semiclassical spectral information; see especially Sections 3 and 5.
3. L. van den Dries and C. Miller, [On the real exponential field with restricted analytic functions](https://doi.org/10.1007/BF02758635); L. van den Dries, A. Macintyre and D. Marker, [The elementary theory of restricted analytic fields with exponentiation](https://doi.org/10.2307/2118545). O-minimality of the structure used in Section 11.
4. M. J. Edmundo, [An introduction to o-minimal structures](https://arxiv.org/abs/math/0012051v2), especially p. 7 for cell decomposition and uniform finiteness and the discussion of the real exponential field with restricted analytic functions.

Reproduction instructions (README.md) and search and verification notes (log.md) are supplied with the scripts. The partial results are for review. We have not located a resolution of the six-frequency question; our search is not a proof of priority.

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) contributed equally, including supervision and computing resources. OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, analysis, software and writing. Original text and data CC BY 4.0; code Apache-2.0.
