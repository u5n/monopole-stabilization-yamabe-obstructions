# Projected Monopole Identities, Vanishing Stabilization Counts, and Critical Yamabe Obstructions on Exotic Four-Manifolds

**[Haozun Huang](https://orcid.org/0009-0001-3656-0400)** · 22 December 2026 · Version 1.0.0

[Read the 39-page PDF](../Monopole-Stabilization-Yamabe-Obstructions-1.0.0.pdf) · [DOI 10.5281/zenodo.25514096](https://doi.org/10.5281/zenodo.25514096) · [LaTeX source](../paper/main.tex) · [Source ZIP](../Monopole-Stabilization-Yamabe-Obstructions-1.0.0-source.zip) · [Checksums](../SHA256SUMS)

What happens to the monopole obstruction after adding one copy of $S^2\times S^2$? For the crossed homotopy sphere $E$ and the connected sum $H=E\mathbin{\sharp}(-E)$, a single metric on each stabilized manifold excludes ordinary solutions in every compatible projective sector at any index-zero charge or any coordinatewise smaller charge.

At the threshold for larger connected sums, a single lifted charge can survive. Testing both ruling periods on a product summand shows that its **signed count vanishes**. The ordinary equations at that charge may still have solutions.

## Main results

Write $Q=S^2\times S^2$. The symbol $\sharp$ denotes connected sum.

| Theorem | Conclusion | Proof |
| --- | --- | --- |
| A | Projecting away the spin action gives quantitative gaps for triplet and integral charges, and a factor of $23/20$ for continuous stabilizers. | [§2](../paper/projection.tex) |
| B | On $mE\mathbin{\sharp}h(-E)\mathbin{\sharp}rQ$ the exclusion holds when $3m+2h<3(1+r)$. For $m=1+r$, $h=0$ and $r\ge1$, the balanced count vanishes along a sequence of long-neck metrics. | [§3](../paper/necks.tex) · [§4](../paper/balanced.tex) |
| C | A common Kähler–Einstein core gives reverse vanishing and a relative formula modulo three for knot-bar spheres. Goel’s comparison theorem gives a signed formula for negative blowups. | [§5](../paper/knots.tex) · [§6](../paper/blowups.tex) |
| D | A spectral estimate and critical Ricci or Sobolev hypotheses give strict Yamabe gaps on $H$. Three examples illustrate where the compactness arguments fail. | [§7](../paper/axes.tex) · [§8](../paper/critical.tex) · [§9](../paper/examples.tex) |

The forward degree of the prime-selected exotic knot bars and the unrestricted strict Yamabe inequality for $H$ remain open.

## Reproduce the checks

With the [Python dependencies](../requirements.txt) installed, run this command from the repository root.

~~~sh
python -B -X utf8 verify.py
~~~

The [offline verifier](../verify.py) runs [13 exact suites](../scripts/checks.py), checks the PDF, embedded fonts, references and [build log](../evidence/main.log), and compares every archive entry with the release files. The suites cover symbolic identities and finite enumerations. The paper gives the geometric and analytic proofs.

## Related paper and citation

This article follows [*Chirality, Normalized Monopole Degrees, and Cancellation in Smooth Four-Manifolds*](https://doi.org/10.5281/zenodo.25509687). Its [repository](https://github.com/u5n/exotic-four-sphere-monoid) contains the earlier paper and its Lean formalization.

See [CITATION.cff](../CITATION.cff) for citation metadata and [LICENSE](../LICENSE) for reuse terms. The article and LaTeX sources are licensed under CC BY 4.0 and the Python code under MIT.
