# Meagreness and Local Nullity of the Scalar Maass Cuspidal Locus in Marked Hyperbolic Teichmüller Space

Qian Peng and Peiwei Wu  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)  
First released December 27, 2026 · [Published preprint](https://doi.org/10.5281/zenodo.25704586) · [Repository](https://github.com/zxcipo753/phillips-sarnak-maass-cusp-locus-teichmuller)

**Unreleased revision 1.2.0** · [Current TeX manuscript](main.tex). The supplied [PDF](main.pdf) is the published baseline. It predates the new results below. The DOI identifies that baseline.

## Result

For marked, connected, orientable, complete finite-area hyperbolic surfaces of genus $g$ with $h$ cusps, the locus admitting a nonzero scalar Maass cusp form is meagre and locally Lebesgue null. The theorem assumes curvature $-1$, the trivial character, no cone points, and

$$
h \ge 1, \qquad 2g-2+h>0, \qquad 3g-3+h>0, \qquad (g,h) \ne (1,1).
$$

The exceptional locus is covered by countably many real analytic hypersurface patches. Its Hausdorff dimension is one on the four-punctured sphere and $6g-5$ for one cusp and $g\ge 2$.

### New results in the revision

- In the positive-genus types above, the locus with a simple embedded eigenvalue in any nonempty open interval above $1/4$ has dimension at least $6g-6+h$. With energy prescribed above $1/4$ the lower bound is $6g-7+h$ outside a locally finite set. When $g\ge 2$ these estimates hold even on surfaces with trivial isometry group. For $h=1$ the interval bound is exact, and the fixed-energy bound is exact outside a countable set. Theorem F uses the Borsuk–Ulam theorem and does not require a regular zero of the coupling equations.
- For $g\ge 2$ and $1\le h\le 3g-3$, a simple cuspidal eigenvalue can be prescribed at every sufficiently small positive energy on a surface with trivial isometry group. The $h$ cusp means vanish transversely and the energy varies along this family. The locus has dimension at least $6g-6+h$ with energy free and at least $6g-7+h$ at each such prescribed energy.
- For the types of the main theorem the part forced by a missing irreducible representation in the action on the cusps has dimension $\max\{3g-3+h,4g-2\}$. Outside a countable set of energies every nonempty fixed-energy locus satisfies $\dim_{\mathrm H}\mathcal C(\Lambda)\le\dim_{\mathrm H}\mathcal C-1$.
- In each of these types the first denominator of the scattering determinant is strictly greater than $2^{2\lceil h/2\rceil}$. This is its infimum even on surfaces without cusp forms.
- For the once-punctured torus both the union and the intersection of the four exceptional sets for even cusp forms have dimension one.

Theorem D treats fixed characters obtained by intersection with an integral class and gives simultaneous generic absence on all finite abelian covers unramified after filling the punctures. On the once-punctured torus, Theorem E treats the trivial character and the three other sign characters. Generically all cusp forms there are odd, and the discrete counting function up to energy $T^2$ is asymptotic to $T^2/4$.

## Reading the proof

- Sections 1–3 formulate the boundary equations for a spectral cluster and characterize the outgoing Robin kernel.
- Sections 4–8 reduce the problem to two punctured spheres by cutting a handle or separating three old cusps. The last part of Section 4 uses a weighted graph to prescribe small eigenvalues and cusp means.
- Sections 9–11 follow a persistent eigenvalue through crossings and explain how reflection can conceal the twist dependence.
- Sections 12–15 extract one direction of transmission, detect it on a doubled triangle and treat four and five punctures in turn.
- Section 16 gives bounds on the radial factors and describes two independent interval computations.
- Section 17 examines a proposed scattering criterion for infinite discrete spectrum, proves the character and torus results, determines the dimension forced by symmetry and constructs large families with simple embedded eigenvalues.

## Reproducing the finite checks

Run the following commands in this directory. The verifier uses Python 3 and SymPy. The checks were run with Python 3.9.7 and SymPy 1.14.0.

```sh
shasum -a 256 -c SHA256SUMS.txt
python3 verify.py
```

The manifest covers the other seven files. A successful verifier run prints fourteen lines beginning with `PASS`, followed by a statement of scope, and exits with status zero. The examples include 100 rational spectral clusters, 100 polynomial common-root systems, ten angular harmonics, four corner projections and a check of the finite cover. For modes 1 and 2 the interval computations compare direct propagation with complex continuation in equation (37) and test the printed rational endpoints. Additional checks cover 30 rational weighted graphs and their Jacobians, two parabolic trace identities and permutation costs through eight cusps.

The script checks finite identities and enclosures at the parameters stated in the paper. It does not establish analytic continuation, spectral existence, the nonvanishing of surface traces, or the global theorem.

## Rebuilding the manuscript

The bibliography is contained in `main.tex`. To preserve the supplied PDF and its checksum, build in a separate directory with Tectonic. The revised source has not been typeset in this copy.

```sh
mkdir -p build
tectonic --outdir build main.tex
```

[CITATION.cff](CITATION.cff) gives the preferred preprint citation. The [Zenodo metadata](.zenodo.json) describe the same work.

## Lean 4 companion

The [Stage 1 archive](phillips-sarnak-lean4.tar.gz) contains 17 proved statements, their hypotheses in `logs/statements.log`, a correspondence with the text in `SCOPE.md`, and records of a build, module replay, Lean kernel replay and independent Nanoda check of the export. The formal statements concern finite algebra, combinatorial reductions and polynomial models. They do not establish the main theorem, the complete statements of Theorems A–F or the analytic passage to the cone.

The Lean proof sources, pinned dependencies, compressed export and checker transcripts match the published companion. The scope and manuscript digest have been updated. The portable replay script locates the checker by name and verifies its binary digest. The new analytic and geometric results are paper proofs. No new kernel replay is claimed.
