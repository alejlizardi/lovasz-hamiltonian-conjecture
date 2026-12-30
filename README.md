# Progress on the Lovász conjecture

This repository is a collection of partial results on the **Lovász conjecture**; the conjecture itself is open. It goes back to a question of Lovász (1969): does every connected **vertex-transitive graph** have a Hamiltonian path? For **Cayley graphs**, which are vertex-transitive, it has been conjectured that there is even a **Hamiltonian cycle** (hamiltonian cycle). This release proves: every connected Cayley graph of a finite **nilpotent group** with abelian commutator subgroup and at least 3 elements has a Hamiltonian cycle. In particular this holds for every finite nilpotent group of nilpotency class at most 3. It also holds for nilpotent groups of any class whose order has at most two prime divisors.

> **Status.** The theorems and proofs were found and written by an AI system and checked only by other runs of AI systems. **No mathematician has reviewed them. They are not formalized in Lean or any other proof assistant.** Please read them with that in mind. If you find an error, please [open an issue](../../issues).

## Results

| result | folder | proof | status |
|---|---|---|---|
| Hamiltonian cycles in Cayley graphs of nilpotent groups: abelian commutator subgroup (so class at most 3), or at most two primes dividing the order | [`nilpotent-groups/`](nilpotent-groups/) | [`main.pdf`](nilpotent-groups/proof/main.pdf), [`odd-primes.pdf`](nilpotent-groups/proof/odd-primes.pdf) | complete proof, not reviewed by a mathematician |

If the preview of a PDF does not load on GitHub, download it directly: [main.pdf](https://github.com/alejlizardi/lovasz-hamiltonian-conjecture/releases/latest/download/main.pdf), [odd-primes.pdf](https://github.com/alejlizardi/lovasz-hamiltonian-conjecture/releases/latest/download/odd-primes.pdf).

The folder has the exact statements (Theorems 1 to 5), a [plain-text outline](nilpotent-groups/OUTLINE.md), a [table of the checks that were made](nilpotent-groups/RESULTS.md) and test programs.

A formalization in Lean, on the platform Prove2Me, is planned. Nothing is formalized yet.

## What is open

- The Lovász conjecture, and the question whether every connected Cayley graph with at least 3 vertices has a Hamiltonian cycle.
- Nilpotent groups whose order is divisible by at least three primes and whose commutator subgroup is not abelian. Apart from the special cases in Theorems 2 and 5, nothing is proved about them here. The first cases are products of p-groups of class at least 4. The proof of Theorem 1 uses that the subgroups [N(g),G] are abelian at every step.
- Vertex-transitive graphs that are not Cayley graphs, and Cayley graphs of groups that are not nilpotent, are not treated here at all.

## Related work

Known before:

- **D. Witte** (1986, [doi:10.1016/0095-8956(86)90068-7](https://doi.org/10.1016/0095-8956(86)90068-7)): if |G| is a prime power, every connected Cayley digraph of G has a directed Hamiltonian circuit. Our proofs of Theorems 3, 4 and 5 use his method of passing to a normal subgroup.
- **D. Marušič** (1983, [doi:10.1016/0012-365X(83)90269-8](https://doi.org/10.1016/0012-365X(83)90269-8)), **E. Durnberger** (1983, [doi:10.1016/0012-365X(83)90270-4](https://doi.org/10.1016/0012-365X(83)90270-4); 1985, [doi:10.1016/S0304-0208(08)72997-9](https://doi.org/10.1016/S0304-0208(08)72997-9)), **K. Keating and D. Witte** (1985, [doi:10.1016/S0304-0208(08)72999-2](https://doi.org/10.1016/S0304-0208(08)72999-2)): the case that [G,G] is cyclic of prime-power order (G any finite group). Ghaderpour and Morris credit this theorem to these four authors; Keating and Witte have it in this form.
- **E. Ghaderpour and D. W. Morris** (2014, [arXiv:1111.6216](https://arxiv.org/abs/1111.6216)): G nilpotent and [G,G] cyclic. We use this theorem only for two generators; they write that this case was already done by Keating and Witte (1985, Section 6). They also write that they do not know how to extend the theorem for p-groups to direct products of p-groups; Theorem 1 does this for abelian [G,G].
- **D. W. Morris** (2012, [arXiv:1103.5293](https://arxiv.org/abs/1103.5293)): directed Hamiltonian *paths*, for a p-group times an abelian group and for two generators; Hamiltonian paths in valence at most 4 for all nilpotent groups.
- **M. J. Lipman** (1985, [doi:10.1016/0012-365X(85)90058-5](https://doi.org/10.1016/0012-365X(85)90058-5)) states Hamiltonian *paths* for vertex-transitive graphs with a transitive nilpotent group of automorphisms. Theorem 1 is about cycles; we do not use this paper.
- **C. C. Chen and N. F. Quimpo** (1981, [doi:10.1007/BFb0091805](https://doi.org/10.1007/BFb0091805), not read by us): abelian groups.
- For the group theory in Theorem 2: I. D. Macdonald (On certain varieties of groups II, 1962, [doi:10.1007/BF01195166](https://doi.org/10.1007/BF01195166)), quoted from C. Bussman and D. A. Jackson (2012, [doi:10.1017/S0017089512000201](https://doi.org/10.1017/S0017089512000201)); B. H. Neumann (1956, [doi:10.1017/S2040618500033384](https://doi.org/10.1017/S2040618500033384)); J. L. Alperin (1963, [doi:10.1090/S0002-9947-1963-0142640-5](https://doi.org/10.1090/S0002-9947-1963-0142640-5)). We have not read the papers of Macdonald, Neumann and Alperin themselves; no proof here depends on them.

Recent work that overlaps and, as far as we know, has not been refereed:

- **Wu and Peng** ([Zenodo 25065401](https://zenodo.org/records/25065401), December 2026): a p-group times a cyclic q-group for large q, for odd p; for p = 2 only under further conditions.
- The project [pikulsomesh/big3-pancake](https://github.com/pikulsomesh/big3-pancake): among other things, Cayley graphs of all finite groups with at least 3 elements whose connection set is closed under conjugation, with a Lean proof according to its authors.
- **M. Nakanishi** ([arXiv:2407.00646](https://arxiv.org/abs/2407.00646), 2024) claims Hamiltonian cycles for all vertex-transitive graphs of odd order. That would contain Theorem 4 and the odd-order part of Theorem 1. We could not confirm the proof and do not use it.

We searched arXiv, zbMATH, Zenodo, GitHub, Hexagon and the web in December 2026 and did not find Theorems 1 to 5, in this or a stronger form with an accepted proof. A search can miss things. If you know an earlier source, please open an issue; we will add it.

## Licence

The texts (all README files, `RESULTS.md`, `OUTLINE.md` and everything in `proof/`) are under the Creative Commons Attribution 4.0 International licence (CC BY 4.0, [`LICENSE`](LICENSE)). The programs in `checks/` are under the MIT licence ([`LICENSE-CODE`](LICENSE-CODE)).

## Errors, questions, citation

Please report errors as a [GitHub issue](../../issues), if possible with the number of the lemma. To cite this work use [`CITATION.cff`](CITATION.cff).
