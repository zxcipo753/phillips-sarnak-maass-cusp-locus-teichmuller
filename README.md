# Meagreness and Local Nullity of the Scalar Maass Cuspidal Locus in Marked Hyperbolic Teichmüller Space

[Qian Peng](https://orcid.org/0009-0009-2486-2485) and [Peiwei Wu](https://orcid.org/0009-0008-3096-1669)  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)  
Preprint · December 28, 2026 · [Manuscript](main.pdf) · [TeX source](main.tex) · [Repository](https://github.com/zxcipo753/phillips-sarnak-maass-cusp-locus-teichmuller)

## Result

For marked, connected, orientable, complete finite-area hyperbolic surfaces of genus $g$ with $h$ cusps, the locus admitting a nonzero scalar Maass cusp form is meagre and locally Lebesgue null. The theorem assumes curvature $-1$, the trivial character, no cone points, and

$$
h \ge 1, \qquad 2g-2+h>0, \qquad 3g-3+h>0, \qquad (g,h) \ne (1,1).
$$

This gives generic absence in the indicated Phillips–Sarnak setting. The once-punctured torus, variable characters and arbitrary cone metrics lie outside the theorem.

## Reading the proof

- Sections 1–3 formulate the boundary equations for a spectral cluster and characterize the outgoing Robin kernel.
- Sections 4–8 reduce the problem to two punctured spheres by cutting a handle or separating three old cusps.
- Sections 9–11 follow a persistent eigenvalue through crossings and explain how reflection can conceal the twist dependence.
- Sections 12–15 extract one direction of transmission, detect it on a doubled triangle and treat four and five punctures in turn.
- Section 16 gives bounds on the radial factors and describes two independent interval computations.

## Reproducing the finite checks

Run the following commands in this directory. The verifier uses Python 3 and SymPy. The checks were run with Python 3.8.10 and SymPy 1.13.3.

```sh
shasum -a 256 -c SHA256SUMS.txt
python3 verify.py
```

The manifest covers the other six files. A successful verifier run prints eleven lines beginning with `PASS`, followed by a statement of scope, and exits with status zero. The examples include 100 rational spectral clusters, 100 polynomial common-root systems, ten angular harmonics and four corner projections. For modes 1 and 2 the interval computations compare direct propagation with complex continuation in equation (37).

The script checks finite identities and enclosures at the parameters stated in the paper. It does not establish analytic continuation, spectral existence, the nonvanishing of surface traces, or the global theorem.

## Rebuilding the manuscript

The bibliography is contained in `main.tex`. To preserve the supplied PDF and its checksum, build in a separate directory with Tectonic. The staged build used Tectonic 0.17.0.

```sh
mkdir -p build
tectonic --outdir build main.tex
```

[CITATION.cff](CITATION.cff) gives the preferred preprint citation. The [Zenodo metadata](.zenodo.json) describe the same work.

## Lean 4 companion archive (partial formalization)

Version `1.0.1` adds the Stage-1 Lean 4 companion archive `phillips-sarnak-lean4-v101.tar.gz`, verified across four independent kernel gates without custom axioms (17 audited root declarations covering the core algebraic/structural reductions; see `SCOPE.md` inside the archive). The full analytic spectral and Teichmüller-space proof remains outside the Lean kernel.
