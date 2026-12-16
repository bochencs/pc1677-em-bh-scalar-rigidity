# Scalar growth and axis rigidity in stationary electrovacuum

**Bo Chen · 2026 · PC-001677**

## Theorem (reduced axisymmetric system)

Use $r=\rho>0$, axial coordinate $z$, $\Delta_2=\partial_{rr}+\partial_{zz}$, $\Delta_3=\Delta_2+r^{-1}\partial_r$. Let $P=(u,v,\chi,\psi)$ be a smooth rotation-invariant harmonic map off the axis of Euclidean three-space into the complex hyperbolic plane with metric

$$du^2+e^{4u}(dv+\chi\,d\psi-\psi\,d\chi)^2+e^{2u}(d\chi^2+d\psi^2).$$

Put $U=u+\log r$. Split the axis by finitely many disjoint closed positive-length horizon intervals and isolated punctures, all mutually separated. The remaining open intervals are axes. Assume only these scalar conditions (bounds locally uniform, including all indicated angles):

1. $U=O(1)$ at axis interiors; $u=O(1)$ at horizon interiors.
2. At a puncture, with distance $s$ to it, $U=\log s+O(1)$. At a horizon endpoint let $x=\pm(z-z_*)$ point toward the axis side and $s=\sqrt{r^2+x^2}$. Require $U=\tfrac12\log(s+x)+O(1)$ for $r>0$.
3. $U\to0$ and $\alpha\to0$ uniformly at infinity, where $\alpha$ is the primitive specified below.

Count each interval and each puncture once, and suppose the total is $N\ge2$. Normalize the primitive of §1 by condition 3. It has constant finite traces $b_j$ (logarithmic angle defects) on the open axes, zero on the two exterior axes. Exactly one alternative holds:

- Every finite axis rod has $b_j<0$.
- All objects are punctures at $z_i$, and the data are collinear Majumdar–Papapetrou (MP). With $s_i^2=r^2+(z-z_i)^2$, after a constant target translation as in §2,

$$\alpha=0,\quad H=e^{-U}=1+\sum_i m_i/s_i,\quad m_i>0,\quad v=0,\qquad (\chi,\psi)=-n\sum_i m_i(z-z_i)/s_i,\quad n\in\mathbb R^2,\ |n|=1.$$

Thus balance on even one finite rod forces balance everywhere. The three local growth types are bounded regular parts on open rods, a full logarithm at punctures and a signed half-logarithm at poles. The condition at infinity is separate. No boundary values of the other three map coordinates are prescribed.

## Relation to the literature

Han–Khuri–Weinstein–Xiong, *Electrovacuum Black Hole Uniqueness*, arXiv:2609.11140v1 (10 September 2026), already obtain the sign and MP alternative. We retain their interior Weyl inequality and global maximum strategy (§§3–5). The difference is the boundary argument. In the notation of their Definition 2.1:

- Instead of (A1), (2.6), real-analytic axis factorizations, §2 uses bounded $U$ and axial translations. Section 4 uses a Lipschitz trace maximum rather than a Taylor expansion.
- In (A2) we replace horizon regularity by bounded $u$ on interiors. At poles the all-angle bound for $r>0$ replaces the angular Weyl profiles (2.8)–(2.9) and the adjacent-axis condition (2.10) together. Taking the trace on the axis side gives $\tfrac12\log(2x)+O(1)$; axis data alone do not specify the error throughout the half-neighborhood. This is a replacement of hypotheses, not a strict inclusion claim for Definition 2.1.
- Instead of (A3), (2.11)–(2.12), the $C^{3,\gamma}$ puncture tangent-map asymptotics and Weyl profile, §3 uses $U-\log s=O(1)$ and a maximum on rescaled half-annuli.
- Of the decay data in (A4), (2.13), only uniform convergence of the two scalars is used. Closedness gives a primitive; its normalization at infinity is an assumption.

The setting is a single stationary axisymmetric electrovacuum singular map on the given Weyl half-plane. Global spacetime reduction and the derivation of axial symmetry are separate geometric questions (compare arXiv:1205.6112, §3). For context, arXiv:2212.14826v3 studies real-hyperbolic puncture asymptotics; arXiv:2608.23325v2 uses a signed pole subtraction in vacuum. Family and variation estimates as in arXiv:2611.02663v1 are distinct from the single-map estimates here.

## 1. Interior identities and maximum principle

Write $T=e^{2u}(dv+\chi d\psi-\psi d\chi)$, $E=e^u(d\chi,d\psi)$, $A=(dU,T,E)$ in the orthonormal coframe; $J=P_z=A_z$. Define

$$\alpha_r=r(|A_r|^2-|J|^2),\qquad \alpha_z=2r\langle A_r,J\rangle.$$

Norms of forms use the flat domain metric; $D$ denotes the pullback Levi-Civita connection. Set $X=P_r$, $\Theta=dv+\chi d\psi-\psi d\chi$. For clarity, the curvature conventions follow from $dT=2du\wedge T+2E_1\wedge E_2$, $dE_i=du\wedge E_i$. In the dual frame numbered from zero the only nonzero brackets up to skew are $[e_0,e_1]=-2e_1$, $[e_0,e_j]=-e_j$ for $j=2,3$, and $[e_2,e_3]=-2e_1$. For constant frame components define $C(V,W)$ by

$$2\langle C(V,W),Z\rangle=\langle[V,W],Z\rangle-\langle[W,Z],V\rangle+\langle[Z,V],W\rangle.$$

Thus $C(V,e_0)=(0,2V_1,V_2,V_3)$, and expanding $C(V,C(W,W))-C(W,C(V,W))-C([V,W],W)$ against $V$ gives

$$\langle R(V,W)W,V\rangle=-|V\wedge W|^2-3[(du\wedge T+E_1\wedge E_2)(V,W)]^2.$$

The last form pairs an orthogonal complex rotation of $V$ with $W$, giving sectional curvature in $[-4,-1]$. The target is simply connected and complete: finite length controls $u$, then the horizontal coordinates, then $v$ by the coframe, so a finite-length path has a limit. We use Hadamard distance convexity below.

For $k=\alpha-2U+\log r$, expanding the proposed derivatives gives $k_r=r(|X|^2-|J|^2)$ and $k_z=2r\langle X,J\rangle$. Torsion freeness gives $D_rJ=D_zX$ and harmonicity gives $D_rX+D_zJ=-X/r$. Hence the curl $\partial_z k_r-\partial_r k_z=-2\langle r(D_rX+D_zJ)+X,J\rangle$ vanishes. Simple connectivity gives the primitive. Its divergence is

$$\Delta_2 k=|X|^2-|J|^2+2r\langle X,D_rX+D_zJ\rangle=-|dP|^2.$$

The Hessian of $u$ computed above yields $\Delta_3 U=2|T|^2+|E|^2$ since $\Delta_3\log r=0$. Substitute $|dP|^2=|A|^2-2U_r/r+1/r^2$ and $\Delta_2 U=\Delta_3 U-U_r/r$ to obtain

$$\Delta_2\alpha=-|dU|^2+3|T|^2+|E|^2,\qquad L\alpha:=\Delta_2\alpha+|d\alpha|/r\ge2|T|^2.$$

Indeed each row $(a,b)$ contributes $(a^2-b^2,2ab)$ of norm $a^2+b^2$ to $d\alpha/r$. Reverse triangle gives $|d\alpha|/r\ge |dU|^2-|T|^2-|E|^2$. The drift $\nabla\alpha/(r|d\alpha|)$, set to zero at critical points, is locally bounded in the interior. The linear strong maximum principle therefore applies there.

## 2. Uniform control on open rods

Work on successively smaller fixed coaxial cylinders. Constants depend on the normalized scalar bound, margins and target. For any constant $a$ the isometry

$$(u,v,\chi,\psi)\mapsto(u-a,e^{2a}v,e^a\chi,e^a\psi)$$

preserves each coframe row: $\Theta$ scales by $e^{2a}$ and the two horizontal differentials by $e^a$, cancelling the changed exponentials. Thus the harmonic-map equations are preserved identically. In particular for $r=s_n r'$, $z=z_*+s_n z'$ take $a=(\lambda-1)\log s_n$; then $U'=u'+\log r'=U-\lambda\log s_n$. The Euclidean domain homothety multiplies the tension by $s_n^2$ before target transport. Normalize before applying any exponential estimate.

**Energy.** On an ordinary axis, $|U|\le B$ and

$$\Delta_3 e^U=e^U(|dU|^2+2|T|^2+|E|^2).$$

A cutoff increasing linearly in $\log r$ from zero at $\epsilon^2$ to one at $\epsilon$ costs $O(1/|\log\epsilon|)$ in squared gradient on a bounded cylinder. Thus the axis is locally polar; we use the removable-set theorem for bounded-above subharmonic functions with upper regularization. The extended positive Laplacian measure can only add nonnegative mass there. For a nonnegative smooth compact cutoff $\eta$ we obtain

$$\int_{r>0}\eta |A|^2\,dy\le e^B\int e^U\Delta_3\eta\,dy\le e^{2B}\int |\Delta_3\eta|\,dy.$$

This bounds energy on a smaller cylinder. A cutoff on a ball of radius $r/2$ equal to one on the concentric ball of radius $r/4$ costs $O(r)$ on the right. Adding $|d\log r|^2$ costs the same there. The flat-domain Bochner identity gives $\Delta_3|dP|^2\ge2|D dP|^2$ by nonpositive curvature, so mean value gives $|dP|\le C/r$.

**Common gauge.** Put $t=-\log r$, $Z=(\chi,\psi)$. Then $u=t+U$, $|P_t|\le C$. Fubini and $r\,dr=-r^2dt$ give square integrability of $T_t,E_t$ on almost every ray in $dt$. On these good rays $|Z_t|\le Ce^{-t}|E_t|$; Cauchy–Schwarz bounds the tail by $Ce^{-t}$ times the tail energy norm, hence $Z\to(c,p)$ with error $o(e^{-t})$. For now these limits may depend on the ray. With $\tilde v=v+c\psi-p\chi$ we have exactly

$$d\tilde v=\Theta-[(\chi-c)\,d\psi-(\psi-p)\,d\chi].$$

Consequently $|\tilde v_t|\le Ce^{-2t}|T_t|+Ce^{-t}|Z-(c,p)||E_t|$. Again the tail is $o(e^{-2t})$; the original $v$ also converges.

On a fixed finite axial interval let $F(r)=\int |J|^2 dz$. Since $\int r^2 F(r)\,dr/r$ is finite near zero, choose a single sequence with $r^2F(r)\to0$. Along it $\operatorname{osc} Z\le Cr\sqrt F=o(1)$ by axial integration. One good ray bounds $\sup|Z|$ along the sequence. Then $\operatorname{osc}v\le C(r^2+r\sup|Z|)\sqrt F=o(1)$ by the twist formula. All good rays have the same limits. Translate $Z$ by $-(c,p)$ and replace $v$ by $\tilde v$ minus its common limit. This preserves the coframe. In this gauge integrating the uniform speed bounds first for $Z$ then for $v$ gives

$$|\chi|+|\psi|\le Cr,\qquad |v|\le Cr^2.$$

Density extends these estimates to every ray at each positive radius. They are coordinate estimates in this gauge only.

**Invariant translation estimates.** For small nonzero $h$ set $Q_h=d(P(r,z+h),P(r,z))/|h|$. The product of the two translates is harmonic, so convexity of distance gives subharmonicity (first use $\sqrt{d^2+\epsilon^2}$). At fixed $u$ the path scaling all three potentials linearly to zero has length $\sqrt{e^{4u}v^2+e^{2u}|Z|^2}$ since the skew term cancels. The two zero-potential points are separated by $|U(r,z+h)-U(r,z)|\le2B$. Thus $Q_h$ is bounded for each fixed $h$, enough to remove the axis. This bound may grow like $1/|h|$ and is used only for removability.

For nested fixed cylinders $C_0\Subset C_1\Subset C_2$ containing all relevant translates of $C_1$ in $C_2$, Jensen and translation give

$$\int_{C_1} Q_h^2\,dy\le\int_0^1\int_{C_1}|J(y+\tau h e_z)|^2\,dy\,d\tau\le\int_{C_2}|J|^2\,dy\le C.$$

Mean value for the nonnegative subharmonic square on fixed-radius balls centered in $C_0$ now gives a bound independent of $h$. Only then let $h\to0$ off-axis. This proves $|J|\le C$.

On scaled balls the harmonic map has bounded first derivatives and bounded image diameter; recenter by target isometries. Interior elliptic estimates give uniform higher derivative bounds (first $W^{2,p}$ from bounded quadratic right side, then Schauder). The linear Jacobi equation for $J$ on these balls thus gives $|DJ|\le C/r$. All these constants are uniform, even though the intermediate fixed-$h$ removability bound need not be.

Along each ray $Y=P_t$ now satisfies $D_tY=-r^2D_zJ=O(e^{-t})$. Its speed tends to $l$ with error $O(e^{-t})$. Put $p=u_t$. Then

$$p'=2T_t^2+|E_t|^2+O(e^{-t})\ge |Y|^2-p^2-Ce^{-t}.$$

Here the scaled balls have radius comparable to $r$ before scaling; the bound for $r|dP|$ puts the recentered image in a fixed compact ball. Taking the Sobolev exponent greater than three controls Hölder first derivatives. The linear equation is $\operatorname{tr}D^2J+\sum_i R(J,P_i)P_i=0$ by differentiating harmonicity under axial translations. Its scaled coefficients have bounded derivatives, giving estimates of every order on smaller balls. Both $|J|\le C$ and $|DJ|\le C/r$ are target-invariant.

**Trace.** In the preceding ray calculation $D_tY=rX+r^2D_rX$; the speed estimate follows by parallel transport and integration. Since $p-Ce^{-t}$ is nondecreasing for sufficiently large $C$, bounded $p$ has a limit, equal to 1 by averaging $u_t$ using $u=t+O(1)$. Thus $l\ge1$; if $l>1$ the inequality makes $p'$ eventually bounded below by a positive constant. Hence $l=1$ and $p\le1+Ce^{-t}$. Averaging over the preceding interval of length $L$ gives $p(t)\ge1-2B/L-Ce^{L-t}$. Fix $L>8B+1$ and then take $t$ large uniformly. Now $p\ge1/2$ and

$$(1-p)'\le-(1+p)(1-p)+Ce^{-t}\le-\tfrac32(1-p)+C'e^{-t},$$

using the excess bound when $p>1$. Multiplying by $e^{3t/2}$ and integrating yields $|1-p|\le Cr$. Thus $|A_t|^2=(p-1)^2+|Y|^2-p^2=O(r)$. Integration of $U_t=p-1$ gives $U=f(z)+O(r)$ with locally Lipschitz $f$ since $|U_z|\le |J|$. Now $|A_r|=O(r^{-1/2})$, so $\alpha_r=O(1)$ and $\alpha_z=O(\sqrt r)$. Uniform radial convergence and axial integration give a constant trace on each connected rod, $\alpha=b_j+O(r)$.

**Horizon interiors.** For bounded $u$ the exponential calculation with $u$ in place of $U$ controls full energy and gives $|dP|\le C/r$. Distance to any fixed target point is subharmonic off-axis, locally square integrable by logarithmic growth from radial integration, with gradient bounded by $|dP|$. Testing with logarithmic cutoffs gives a weak subharmonic extension: the gradient error is bounded by the product of the energy norm and the vanishing cutoff gradient norm; the same cutoff argument identifies the weak gradient using local square integrability.

For a ball of radius $R$ inside the cylinder,

$$\iint_{B_R^2}d(P(x),P(y))^2\,dx\,dy\le C R^2 |B_R|\int_{B_R}|dP|^2.$$

Indeed almost every segment misses the line since its transverse endpoints would otherwise be collinear with zero. Integrate speed along the segment, use Jensen and $|x-y|\le2R$, and on each half change the endpoint with coefficient at least $1/2$ to the running point (inverse Jacobian at most eight). Choose one endpoint with integral no greater than the average. Mean value for distance and Cauchy–Schwarz give a uniform image diameter bound on a smaller ball. Cartesian translation quotients now extend across both exceptional lines by boundedness for fixed translation. Almost every translated segment avoids the line, since its sweep has volume zero. The same Jensen and mean-value argument with full energy gives $|dP|\le C$ on smaller balls. Hence $\alpha_r=1/r+2u_r+r(|X|^2-|J|^2)=1/r+O(1)$ and $\alpha\to-∞$ locally uniformly.

## 3. Half-annulus endpoint control

About each endpoint or puncture scale $r=s_n r'$, $z=z_*+s_n z'$ with $s_n\downarrow0$, on $1/2<s'=s/s_n<2$. Use exactly

$$(u,v,\chi,\psi)\mapsto(u-a,e^{2a}v,e^a\chi,e^a\psi),\qquad a=(\lambda-1)\log s_n,\qquad U'=u'+\log r'=U-\lambda\log s_n.$$

By §2 this preserves harmonicity. Each primed derivative row acquires a factor $s_n$, so the quadratures remain valid for the pulled-back $\alpha$ without an additive reset. At punctures $\lambda=1$ and $U'=\log s'+O(1)$ at both caps. At poles $\lambda=1/2$ and $U'=\tfrac12\log(s'+x')+O(1)$ is bounded near the axis cap. At the horizon cap use $(s'+x')(s'-x')=r'^2$ to get $u'=-\tfrac12\log(s'-x')+O(1)$ bounded instead.

On every smaller closed radial subannulus the caps admit fixed cylinder covers with margins. Section 2 gives $\alpha=b_j+O(r')$ at axis caps and $\partial_{r'}\alpha=1/r'+O(1)$ at horizon caps, uniformly in $n$. On compact angular bands off the axis the normalized scalar bounds give interior derivative estimates by the exponential, Bochner and elliptic arguments of §2. Quadratures bound all positive derivatives of $\alpha$. Paths of bounded length from a fixed small axis-cap radius anchor values on each such band, and radial integration from the band gives $\alpha\le\log r'+C$ on the horizon cap.

Let $B=\limsup_{s\to0}\alpha$, finite by these bounds and at least the adjacent axis values. If greater than every adjacent axis value, a realizing sequence stays away from both caps. Rescale by its distances. A subsequential smooth interior limit on the connected open half-annulus attains its maximum $B$ inside and obeys $L\alpha\ge0$. It is constant, contradicting the uniform axis-cap estimate. Thus $B$ is exactly the largest adjacent axis value. No integral over a small endpoint sphere has been dropped.

To spell out the limiting step, approach either adjacent trace by choosing points tending to the endpoint with $r'\to0$ in its axis cap. Conversely a realizing sequence for a strictly larger value cannot have $r'\to0$ on any subsequence, by the two cap bounds. Its scaled points on $s'=1$ therefore converge along a subsequence to an interior point. Use a diagonal exhaustion by compact bands for smooth convergence. At each fixed primed point the original distance tends to zero, so the limit is at most $B$ everywhere and equals $B$ at the limiting point. A constant limit would satisfy $|B-b_j|\le Cr'$ throughout each axis cap for arbitrarily small positive $r'$, which is impossible.

## 4. Strict quadratic separation and the trace maximum

Suppose at least one finite trace is nonnegative. The exterior traces are zero by infinity, so some finite axis has largest trace $M\ge0$. By §3, infinity and the strong maximum principle, either $\alpha$ is constant or $w=M-\alpha>0$ everywhere inside. On the selected rod $f\to-∞$ at both ends by scalar growth. Let $z_0$ be a maximum of $f$.

Indeed any superlevel set $\{\alpha\ge M+\delta\}$ for $\delta>0$ is compact in the interior by the boundary limits and uniform decay. If nonempty it supplies an interior maximum, forcing constancy; the same principle excludes interior equality in the nonconstant case. At a rod end take the trace first for fixed positive axial distance $d$ to the end. The scalar bounds give $f=\log d+O(1)$ or $f=\tfrac12\log(2d)+O(1)$, proving existence of the trace maximum by continuity.

In a rectangle $0<r<R$, $|z-z_0|<\pi/(2a)$ compactly based on this rod put $b=r^2 e^{kr^2}\cos^2(a(z-z_0))$, $k>a^2/4$. Since $b_r>0$, $|db|\le b_r+b_z^2/(2b_r)$. With $g=r^2e^{kr^2}$, $c=\cos(a(z-z_0))$,

$$\Delta_2 b-|db|/r\ge g[(8k+4k^2r^2-2a^2)c^2+a^2(1-c^2)]>0.$$

Indeed $(g''-g'/r)/g=8k+4k^2r^2$, $(c^2)''=2a^2(1-2c^2)$ and $b_z^2/(2rb_rg)=a^2(1-c^2)/(1+kr^2)$. The latter is at most $a^2(1-c^2)$.

Indeed $g/(2rg')\le1/4$. Compare $w$ with $\epsilon b$ for small positive $\epsilon$ using the outer edge minimum and zero barrier on the other edges. A negative interior minimum contradicts $\Delta_2 w-|dw|/r\le0$. Hence $w(r,z_0)\ge c_0 r^2$ for some $c_0>0$.

We show this is impossible without differentiating the trace. Bochner for the Jacobi field gives $\Delta_3|J|^2\ge2(|DJ|^2+|X\wedge J|^2)$ since the sectional curvatures are at most $-1$. The bounded subharmonic extension has finite Newtonian potential of its Laplacian at $(0,z_0)$: integrate the spherical mean derivative $\mu(B_s)/(4\pi s^2)$ down to zero, using boundedness. Therefore

$$\int_{B_\delta(0,z_0)\setminus\mathrm{axis}} (|DJ|^2+|X\wedge J|^2)\,|y-(0,z_0)|^{-1}dy<∞.$$

More explicitly, with $o$ the selected axis point and $\mu=\Delta_3|J|^2$ for the extension, the Jacobi equation gives $\tfrac12\Delta_3|J|^2=|DJ|^2-\sum_i\langle R(J,P_i)P_i,J\rangle$ off-axis. Only the radial curvature term contributes. The divergence theorem for spherical means (by mollification for measures) and Tonelli give

$$\int_0^R\frac{\mu(B_s(o))}{4\pi s^2}\,ds=\frac1{4\pi}\int_{B_R(o)}(|y-o|^{-1}-R^{-1})\,d\mu(y).$$

The left side is bounded by the oscillation of the bounded extension, at this particular center. On $B_{R/2}$ the kernel dominates half the inverse distance; discard any positive axis measure.

Rescale by any $h\downarrow0$ at this point. Recenter $P$ by translations and dilations preserving $du$, and pull back $J$ **without** multiplying by $h$. The interior estimates give subsequential smooth convergence on compact subsets off the axis by diagonal extraction. The displayed integral is scale invariant with $X$ replaced by $hX$ and tends to zero on each such compact. Thus the limit field is parallel and collinear with the limit radial derivative. By §2, $hX\to-\partial_u/r'$ in the coframe, and $hJ\to0$. The limit field is therefore $q\partial_u$ for a constant real $q$ (constant norm and continuity).

For any fixed signed $K$, axial integration at radius $h$ gives

$$[U(h,z_0+hK)-U(h,z_0)]/h\longrightarrow qK.$$

The scaling factors in the weighted integral are $h^2$ from derivatives, $h^{-3}$ from volume and $h$ from inverse distance. Compactness uses one recentering per scale at $(r',z')=(1,0)$, with bounded image distances along fixed compact paths. The same diagonal subsequence works for all fixed $K$: the quotient is $\int_0^K du(J_h(1,\zeta))\,d\zeta$ for the transported field. For each such $K$ and sufficiently small $h$ the bound is $2C+[f(z_0+hK)-f(z_0)]/h\le2C$. Allowing arbitrarily large $K$ of both signs forces $q=0$. Every sequence admits such a subsequence, hence $|J(r,z_0)|\to0$. Since $w(0,z_0)=0$, integration of $w_r=r(|J|^2-|A_r|^2)$ gives $w(r,z_0)\le\int_0^r t|J(t,z_0)|^2dt=o(r^2)$, contradicting the barrier.

## 5. Equality and converse

Constant $\alpha$ is zero by infinity and excludes horizon intervals by §2. The drift inequality forces $T=0$, and the Laplacian identity gives $|dU|^2=|E|^2$. Thus $\Delta_3 H=H(|dU|^2-\Delta_3U)=0$. Bounded harmonic removability across ordinary axes follows by applying polar removability to both signs. At each puncture $H$ is positive and comparable to $1/s_i$, so Bôcher's theorem gives a positive monopole coefficient $m_i$ and a regular harmonic remainder. Subtract all monopoles: the remainder is entire and tends uniformly to 1, hence is 1 by Liouville.

The two quadratures make the Gram matrix $A^tA$ scalar with trace $2|dU|^2$. With $*dr=dz$, $*dz=-dr$, this gives $E^tE=(*dU)^{\otimes2}$. Since $e^{-u}=rH$ and $dU=-dH/H$, there is a unit vector field $n$ with $dZ=n\,r*dH$. It is globally smooth because $H_r=-\sum_i m_i r/s_i^3<0$; explicitly divide $Z_z$ by $rH_r$. Harmonicity gives $d(r*dH)=r\Delta_3 H\,dr\wedge dz=0$, so closure gives $dn\wedge *dH=0$. Varying the horizontal coordinates in the energy with density $r|dP|^2$ leaves only the horizontal term at zero twist. Thus $d(re^{2u}*dZ)=0$, or $d(nH^{-2}dH)=0$, yielding $dn\wedge dH=0$. Independence of $dH,*dH$ forces $dn=0$ componentwise.

Differentiating $-\sum_i m_i(z-z_i)/s_i$ gives $r*dH$. Translate away the additive vector in $Z$ by §2; now the skew term vanishes and $\Theta=0$ gives constant $v$, removable by translation. Conversely these formulas have zero twist, satisfy the horizontal equations and the twist equation $d(re^{4u}*\Theta)=0$, and $\Delta_3 U=|dU|^2=|E|^2$ gives the remaining equation. The Gram matrix is scalar, so both quadratures vanish. Positivity of the masses gives the required growth and normalization. This proves both directions.
