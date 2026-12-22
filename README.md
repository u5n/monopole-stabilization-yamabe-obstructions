# Projected Monopole Identities, Vanishing Stabilization Counts, and Critical Yamabe Obstructions on Exotic Four-Manifolds

**[Haozun Huang](https://orcid.org/0009-0001-3656-0400) · Version 1.0.0 · 22 December 2026**

[Read the 39-page paper](Monopole-Stabilization-Yamabe-Obstructions-1.0.0.pdf) · [LaTeX source](paper/main.tex) · [Source ZIP](Monopole-Stabilization-Yamabe-Obstructions-1.0.0-source.zip) · [Checksums](SHA256SUMS)

What happens to the monopole obstruction on adding a single copy of $S^2\times S^2$? A bound for the curvature of each summand excludes every compatible projective sector below a precise threshold. At the balanced charge, testing the two ruling periods gives a zero **signed count**. The ordinary equations at that charge may still have solutions.

This is a separate sequel to [*Chirality, Normalized Monopole Degrees, and Cancellation in Smooth Four-Manifolds*](https://doi.org/10.5281/zenodo.25509687). The [predecessor repository](https://github.com/u5n/exotic-four-sphere-monoid) remains the home of that paper and its formalization.

## Results

Write $E$ for the crossed homotopy sphere, $Q=S^2\times S^2$ and $H=E\#(-E)$.

| Theorem | Main conclusion | Paper |
| --- | --- | --- |
| A | A projected spinor test gives the triplet and integral-charge gaps and the factor $23/20$ for continuous stabilizers. | §2 |
| B | When $3m+2h<3(1+r)$, one metric on $mE\#h(-E)\#rQ$ excludes all solutions at or below every index-zero charge. For $m=1+r$, $h=0$, $r\ge1$ only the lifted balanced charge can remain. Its count vanishes along the specified sequence. | §§3–4 |
| C | A common Einstein core gives reverse vanishing and a relative formula modulo three for all knot bars. Goel’s comparison theorem yields the signed law for negative blowups. | §§5–6 |
| D | A spectral estimate and critical Ricci or Sobolev hypotheses give strict Yamabe gaps on $H$. Three examples identify the limits of the compactness arguments. | §§7–9 |

The general forward degree of the exotic knot bars and the unrestricted strict Yamabe inequality on $H$ remain open. The projective-sector result concerns the stated monopole representation. The skein conclusion concerns ordinary images.

## Reproduce offline

Use Python 3.11 or newer with the four packages listed in [requirements.txt](requirements.txt) installed. The recorded run used Python 3.13.18. From this directory run

```sh
python -B -X utf8 verify.py
```

The command reads local files only and requires no TeX installation. It checks the article and build evidence, every embedded font, internal destinations, citation schema, license texts, byte manifest, and every ZIP entry in order. An extracted source ZIP checks its own payload without requiring a nested archive. The workspace copy additionally compares all 410 protected files with the pre-build inventory and the original 385-file record. Use `--workspace` to require that comparison. A detached release reports its standalone scope explicitly.

The [13 exact suites](scripts/checks.py) test the two weighted square completions, real spinor matrices, numerical constants, log intersections and return matrices, charge lattices, neck budgets, twisted sectors, relative classes, absorption estimates, blowup signs, Lorentz exponents and Euler masses. The tests combine symbolic identities with bounded enumerations. Compactness, transversality and the geometric constructions are proved in the article.

## Sources and build

The complete TeX tree is in [paper/](paper/). The six OpenAI sources are linked in the bibliography at [commit 25d68c071b48](https://github.com/openai/math/commit/25d68c071b4859f800ddbe07a3d51f37830104d2). The headings in the PDF outline link to the proofs.

The recorded build used Tectonic 0.17.0+20260731 and a populated bundle cache. To typeset a separate copy, run the following in `paper/` with cached dependencies.

```sh
tectonic -C --reruns 2 --keep-logs main.tex
```

The release includes the [final TeX log](evidence/main.log) and [driver transcript](evidence/tectonic.txt). A new PDF may have different timestamp metadata. The checks compare against the distributed build. Run `python -B scripts/package.py` at the repository root to assemble the deposit files again from unchanged public inputs. The script fixes the archive order, timestamps and modes. It uses a whitelist and never includes build caches or the earlier project.

## Citation and reuse

[CITATION.cff](CITATION.cff) gives the preferred article citation and the software record. The article, its source and original documentation use **CC BY 4.0**. Python code uses **MIT**. [LICENSE](LICENSE) gives the attribution and the terms for the bundled Citation File Format schema. AI assistance is disclosed at the end of the article.
