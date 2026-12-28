# Meagreness and Local Nullity of the Scalar Maass Cuspidal Locus in Marked Hyperbolic Teichmüller Space

Qian Peng and Peiwei Wu  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)  
Preprint · December 27, 2026 · [Manuscript](main.pdf) · [TeX source](main.tex)  
[Published baseline](https://doi.org/10.5281/zenodo.25696287) · [Repository](https://github.com/zxcipo753/phillips-sarnak-maass-cusp-locus-teichmuller)

## Result

For marked, connected, orientable, complete finite-area hyperbolic surfaces of genus $g$ with $h$ cusps, the locus admitting a nonzero scalar Maass cusp form is meagre and locally Lebesgue null. The theorem assumes curvature $-1$, the trivial character, no cone points, and

$$
h \ge 1, \qquad 2g-2+h>0, \qquad 3g-3+h>0, \qquad (g,h) \ne (1,1).
$$

The exceptional locus is contained in countably many real analytic hypersurface patches. Its Hausdorff dimension lies between $3g-3+h$ and $6g-7+2h$ and equals one for the four-punctured sphere.

Theorem D treats fixed characters obtained by intersection with an integral class and gives simultaneous generic absence on all finite abelian covers unramified after filling the punctures. On the once-punctured torus, Theorem E treats the trivial character and the three other sign characters. Generically all cusp forms there are odd, and the discrete counting function up to energy $T^2$ is asymptotic to $T^2/4$.

## Reading the proof

- Sections 1–3 formulate the boundary equations for a spectral cluster and characterize the outgoing Robin kernel.
- Sections 4–8 reduce the problem to two punctured spheres by cutting a handle or separating three old cusps.
- Sections 9–11 follow a persistent eigenvalue through crossings and explain how reflection can conceal the twist dependence.
- Sections 12–15 extract one direction of transmission, detect it on a doubled triangle and treat four and five punctures in turn.
- Section 16 gives bounds on the radial factors and describes two independent interval computations.
- Section 17 examines a proposed scattering criterion for infinite discrete spectrum, then proves the character and torus results.

## Reproducing the finite checks

Run the following commands in this directory. The verifier uses Python 3 and SymPy. The checks were run with Python 3.8.10 and SymPy 1.13.3.

```sh
shasum -a 256 -c SHA256SUMS.txt
python3 verify.py
```

The manifest covers the other seven files. A successful verifier run prints twelve lines beginning with `PASS`, followed by a statement of scope, and exits with status zero. The examples include 100 rational spectral clusters, 100 polynomial common-root systems, ten angular harmonics, four corner projections and a check of the finite cover. For modes 1 and 2 the interval computations compare direct propagation with complex continuation in equation (37).

The script checks finite identities and enclosures at the parameters stated in the paper. It does not establish analytic continuation, spectral existence, the nonvanishing of surface traces, or the global theorem.

## Rebuilding the manuscript

The bibliography is contained in `main.tex`. To preserve the supplied PDF and its checksum, build in a separate directory with Tectonic. The supplied PDF was built with Tectonic 0.17.0. The same single source also compiles with pdfLaTeX (TeX Live 2026).

```sh
mkdir -p build
tectonic --outdir build main.tex
```

[CITATION.cff](CITATION.cff) gives the preferred preprint citation. The [Zenodo metadata](.zenodo.json) describe the same work.

## Lean 4 companion

The [Stage 1 archive](phillips-sarnak-lean4.tar.gz) contains 17 proved statements, their hypotheses in `logs/statements.log`, a correspondence with the text in `SCOPE.md`, and records of a build, module replay, Lean kernel replay and independent Nanoda check of the export. The formal statements concern finite algebra, combinatorial reductions and polynomial models. They do not establish the main theorem, the complete statements of Theorems A–E or the analytic passage to the cone.

The proof sources, pinned dependencies, compressed export and verification logs are unchanged from the published companion. The manuscript digest and scope notes identify the text supplied here. No new kernel replay is claimed.
