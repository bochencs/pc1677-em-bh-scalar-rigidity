# Scalar growth and axis rigidity in stationary electrovacuum

Bo Chen · Independent Researcher · 2026 · PC-001677

## Theorem

Let $P=(u,v,\chi,\psi)$ be a smooth rotation-invariant harmonic map from Euclidean three-space minus the axis to $\mathbb H^2_{\mathbb C}$ with metric $du^2+e^{4u}(dv+\chi\,d\psi-\psi\,d\chi)^2+e^{2u}(d\chi^2+d\psi^2)$. On the axis take $N\ge2$ mutually separated objects, each a closed finite horizon interval of positive length or a degenerate puncture. The complementary intervals are axis rods. Write $r$ for cylindrical radius, $z$ for axial position, $U=u+\log r$ and $\alpha$ for the Weyl primitive of [§1](THEOREM_AND_PROOF.md#1-interior-identities-and-maximum-principle). Assume locally uniform scalar bounds:

- $U=O(1)$ on approach to axis interiors and $u=O(1)$ at horizon interiors.
- $U=\log s+O(1)$ at punctures, with $s$ distance to the puncture.
- $U=\tfrac12\log(s+x)+O(1)$ throughout $r>0$ near each pole, with $x$ signed axial displacement positive toward the axis rod and $s^2=r^2+x^2$.

At infinity require $U,\alpha\to0$ uniformly. Then the logarithmic angle defects $b_j$ are constant finite axis traces of $\alpha$, zero on exterior rods. **Every finite rod has $b_j<0$ unless the data are exactly collinear Majumdar–Papapetrou.** Balance on one finite rod forces this second branch: only punctures, $\alpha=0$, zero twist and, up to target translations,

$$e^{-U}=1+\sum_i m_i/s_i,\qquad v=0,\qquad (\chi,\psi)=-n\sum_i m_i(z-z_i)/s_i,$$

where $m_i>0$, $s_i^2=r^2+(z-z_i)^2$ and $n$ is a constant unit two-vector. Conversely these data are balanced.

## Comparison

Han–Khuri–Weinstein–Xiong, [arXiv:2609.11140v1](https://arxiv.org/abs/2609.11140v1), 10 September 2026, establish the sign and rigidity alternative. Here the proof for the reduced axisymmetric system bypasses Definition 2.1's real-analytic axis factorizations (A1), puncture tangent-map asymptotics of class $C^{3,\gamma}$ (A3), and angular Weyl profiles (A2). The all-angle pole bound replaces (2.8)–(2.10) together; (2.10) concerns only the adjacent axis. The comparison is between boundary arguments, not a strict inclusion of hypothesis classes. The starting point is the reduced map, with axial symmetry and Weyl coordinates given.

## Offline reproduction

Use Python 3 (tested with 3.13) with the dependencies in `requirements.txt` installed. For an isolated setup use `python3 -m venv venv`, activate it with `source venv/bin/activate`, then install with `python3 -m pip install -r requirements.txt` or use `--no-index --find-links WHEELS` with a local wheel collection. From this directory the complete check requires no network:

```sh
python3 certify_em_bh.py
```

Verify the distributed files, including the regenerated certificate:

```sh
shasum -a 256 -c SHA256SUMS
```

The checker verifies the target curvature and Hessian, coframe and twist transformations, Weyl identities, row-norm and barrier algebra. It evaluates all Ricci and Maxwell components exactly with signature $-+++$, $F=dA$, $R_{ab}=2F_{ac}F_b{}^c-g_{ab}F^2/2$:

| Geometry | Parameters and evaluation point |
| --- | --- |
| Kerr–Newman | $(M,a,Q)=(3,1,2)$, $(R,\cos\theta)=(8,2/5)$ |
| Extreme Reissner–Nordström | mass 2 at zero, $(r,z)=(12,0)$ |
| Two-center MP | add mass 3 at $z=5$, same point |
| Bretón–Manko | $(M,Q,R,\sigma)=(2,1,8,1)$, $(r,z)=(4,0)$ |

For the rotating pair (arXiv:1302.7110, equations (4), (6)–(7)), the script checks both Ernst equations and reconstructs local second derivatives before tensor evaluation. With $f=\Re\mathcal E+|\Phi|^2$, $W=d\Im\mathcal E+2\Im(\bar\Phi\,d\Phi)$ and $*dr=dz$, it integrates $d\omega=rf^{-2}*W$ and $dA_\phi=-\omega\,d\Re\Phi-rf^{-1}*d\Im\Phi$ to second order, checking mixed derivatives. The integration constants vanish at the point. Exterior and middle axis values of $e^{2\gamma}$ at $z=9,0$ give 1 and $(1+4\mathcal F)^{-2}$ with $\mathcal F=3/52$.

These are exact point tests. Separately, 20,000 seeded trials (1677) test the rationalized barrier residual and both pole caps down to $r'=10^{-10}$. The analytic estimates and limits are proved in the text.

## Files

- [THEOREM_AND_PROOF.md](THEOREM_AND_PROOF.md) — statement, comparison and proof in five sections.
- [certify_em_bh.py](certify_em_bh.py), [requirements.txt](requirements.txt) — checker and pinned dependencies.
- [results/certificate.json](results/certificate.json), [SHA256SUMS](SHA256SUMS) — deterministic result and integrity manifest.
- [AI_TRAJECTORY.md](AI_TRAJECTORY.md) — dated research development log.
- [CITATION.cff](CITATION.cff), [LICENSE](LICENSE) — citation metadata and MIT terms.
- `README.md` — theorem summary and reproduction instructions.
