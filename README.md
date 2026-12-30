# Hamiltonian cycles in Cayley graphs of nilpotent groups

This repository contains a proof of a case of the **Lovász conjecture**: every connected **Cayley graph** of a finite **nilpotent group** with **abelian commutator subgroup** (a nilpotent metabelian group) and at least 3 elements has a **Hamiltonian cycle** (hamiltonian cycle). In particular this holds for every finite nilpotent group of nilpotency class at most 3. For p-groups the statement was known (Witte 1986). Cayley graphs are vertex-transitive graphs; Lovász asked in 1969 whether every connected vertex-transitive graph has a Hamiltonian path.

> **Status.** The theorems and proofs were found and written by an AI system and checked only by other runs of AI systems. **No mathematician has reviewed them. They are not formalized in Lean or any other proof assistant.** Please read them with that in mind. If you find an error, please [open an issue](../../issues).

## Results

Conventions: groups are finite, S = S^-1 is a generating set of G without 1, and Cay(G,S) has the edges g - gs for s in S. A cycle has at least 3 vertices. [x,y] = x y x^-1 y^-1.

**Theorem 1.** Let G be a finite nilpotent group with |G| >= 3 whose commutator subgroup [G,G] is abelian. Then every connected Cayley graph of G has a Hamiltonian cycle.

There is no condition on S, on the nilpotency class, on the primes dividing |G|, or on the number of non-abelian Sylow subgroups.

**Corollary.** Every connected Cayley graph of a finite nilpotent group of nilpotency class at most 3 and order at least 3 has a Hamiltonian cycle. (Then [[G,G],[G,G]] lies in the fourth term of the lower central series, which is trivial.)

**Theorem 2.** Theorem 1 holds with the weaker hypothesis that for every g in G the subgroup [N(g),G] is abelian, where N(g) is the normal closure of g. (These are the nilpotent 3-metabelian groups. The condition differs from "[G,G] is abelian" only at the prime 2.)

**Theorem 3.** Let p be an odd prime and G a nilpotent group of order 2^a p^b >= 3, of any nilpotency class. Then every connected Cayley graph of G has a Hamiltonian cycle.

**Theorem 4.** Let p and q be odd primes and G a nilpotent group of order p^a q^b >= 3, of any nilpotency class. Then every connected Cayley graph of G has a Hamiltonian cycle.

**Theorem 5.** Let G be a non-trivial nilpotent group such that every prime divisor of |G| is larger than the number of these prime divisors. Let T be a generating set of G that lies in one coset of a proper normal subgroup, for example a generating set with the least possible number of elements. Then the Cayley digraph with the arcs g -> gs, s in T, has a directed Hamiltonian circuit.

| file | content |
|---|---|
| [`proof/main.pdf`](proof/main.pdf) | complete proof of Theorems 1, 2, 3 |
| [`proof/odd-primes.pdf`](proof/odd-primes.pdf) | complete proof of Theorems 4, 5 |
| [`OUTLINE.md`](OUTLINE.md) | statements and proof outline as plain text |
| [`RESULTS.md`](RESULTS.md) | table of the results, with the checks that were made |
| [`checks/`](checks/) | test programs, and one small finite check used by Theorem 4 |

## What was known before

- **D. Witte** (1986, [doi:10.1016/0095-8956(86)90068-7](https://doi.org/10.1016/0095-8956(86)90068-7)): if |G| is a prime power, every connected Cayley digraph of G has a directed Hamiltonian circuit. Our proofs of Theorems 3, 4 and 5 use his method of passing to a normal subgroup.
- **K. Keating and D. Witte** (1985, [doi:10.1016/S0304-0208(08)72999-2](https://doi.org/10.1016/S0304-0208(08)72999-2)): the case that [G,G] is cyclic of prime-power order (G any finite group).
- **E. Ghaderpour and D. W. Morris** (2014, [arXiv:1111.6216](https://arxiv.org/abs/1111.6216)): G nilpotent and [G,G] cyclic. We use this theorem when two generators suffice. They write that they do not know how to extend the case of prime-power order to direct products; Theorem 1 does this for abelian [G,G].
- **D. W. Morris** (2012, [arXiv:1103.5293](https://arxiv.org/abs/1103.5293)): directed Hamiltonian *paths*, for a p-group times an abelian group and for two generators; Hamiltonian paths in valence at most 4 for all nilpotent groups.
- **M. J. Lipman** (1985, [doi:10.1016/0012-365X(85)90058-5](https://doi.org/10.1016/0012-365X(85)90058-5)) states Hamiltonian *paths* for vertex-transitive graphs with a transitive nilpotent group of automorphisms. Theorem 1 is about cycles; we do not use this paper.
- **C. C. Chen and N. F. Quimpo** (1981, [doi:10.1007/BFb0091805](https://doi.org/10.1007/BFb0091805)): abelian groups.
- For the group theory in Theorem 2: I. D. Macdonald (1964, [doi:10.1017/S1446788700025283](https://doi.org/10.1017/S1446788700025283)), B. H. Neumann (1956, [doi:10.1017/S2040618500033384](https://doi.org/10.1017/S2040618500033384)), J. L. Alperin (1963, [doi:10.1090/S0002-9947-1963-0142640-5](https://doi.org/10.1090/S0002-9947-1963-0142640-5)).

Recent work that overlaps and, as far as we know, has not been refereed:

- **Wu and Peng** ([Zenodo 25065401](https://zenodo.org/records/25065401), December 2026): a p-group times a cyclic q-group for large q.
- The project [pikulsomesh/big3-pancake](https://github.com/pikulsomesh/big3-pancake): among other things, Cayley graphs of nilpotent groups whose connection set is closed under conjugation, with Lean proofs according to its authors.
- **M. Nakanishi** ([arXiv:2407.00646](https://arxiv.org/abs/2407.00646), 2024) claims Hamiltonian cycles for all vertex-transitive graphs of odd order. That would contain Theorem 4 and the odd-order part of Theorem 1. We could not confirm the proof and do not use it.
- Two claims of December 2026 for vertex-transitive graphs of sufficiently large degree (Bucić; Ma and Zhao). The degree bound is not explicit there. Nothing of this is used here.

## What is new, as far as our search found

We searched arXiv, zbMATH, Zenodo, GitHub, Hexagon and the web in December 2026 and did not find Theorems 1 to 5, in this or a stronger form with an accepted proof. A search can miss things. If you know an earlier source, please open an issue; we will add it.

## What is open

- Nilpotent groups of order divisible by at least three primes whose commutator subgroup is not abelian. The first cases are products of p-groups of class at least 4. The proof of Theorem 1 uses that the subgroups [N(g),G] are abelian at every step.
- Vertex-transitive graphs that are not Cayley graphs, and Cayley graphs of groups that are not nilpotent, are not treated here at all.

## How it was checked

Independent runs of AI systems, which first tried to prove each statement without seeing the proof, checked the earlier notes from which these texts were made. They found several errors, which were repaired. The texts here were then rewritten. The part of `main.pdf` on groups in which at most two primes matter (Sections 4 to 6) contains a new, shorter argument that has not yet had such an independent check. `RESULTS.md` says for each result what was done.

The programs in `checks/` build the cycles of Sections 4 to 6 on random data and walk through them. They are tests; the proof of Theorems 1 to 3 does not rest on any computation. Theorem 4 uses three explicit small cycles that `checks/torus.py` verifies.

## Planned

A formalization in Lean, on the platform Prove2Me, is planned. It is meant to begin with a smaller result, nilpotent groups (of any class) whose order has exactly three prime divisors, all at least 5. The proof of that result is not in this repository yet.

## Keywords and related questions

Lovász conjecture; Hamiltonian cycle, hamiltonian cycle, Hamilton cycle; Hamiltonian path; Cayley graph; Cayley digraph; vertex-transitive graph; nilpotent group; metabelian group; abelian commutator subgroup (derived subgroup); p-group; direct product of p-groups; nilpotency class 3; Factor Group Lemma; voltage graph.

MSC 2020: 05C45 (Eulerian and Hamiltonian graphs), 05C25 (graphs and abstract algebra), 20D15 (finite nilpotent groups, p-groups).

- *Is every connected Cayley graph Hamiltonian?* Open in general. Known for p-groups; here for the nilpotent groups above.
- *Does every Cayley graph of a nilpotent group have a Hamiltonian cycle?* Open in general; here: yes if the commutator subgroup is abelian, or if at most two primes divide the order.
- *Does a Cayley graph of a direct product of p-groups have a Hamiltonian cycle?* The same answer, since a finite nilpotent group is a direct product of p-groups.

## Errors, questions, citation

Please report errors as a [GitHub issue](../../issues), if possible with the number of the lemma. To cite this work use [`CITATION.cff`](CITATION.cff).
