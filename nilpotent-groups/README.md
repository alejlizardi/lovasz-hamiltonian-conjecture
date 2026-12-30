# Hamiltonian cycles in Cayley graphs of nilpotent groups

Every connected Cayley graph of a finite nilpotent group with abelian commutator subgroup (a nilpotent metabelian group) and at least 3 elements has a Hamiltonian cycle. In particular this holds for nilpotency class at most 3. It also holds for nilpotent groups of any class whose order has at most two prime divisors.

> **Status.** The theorems and proofs were found and written by an AI system and checked only by other runs of AI systems. **No mathematician has reviewed them. They are not formalized in Lean or any other proof assistant.** If you find an error, please [open an issue](../../../issues).

## Theorems

Conventions: groups are finite, S = S^-1 is a generating set of G without 1, and Cay(G,S) has the edges g - gs for s in S. A cycle has at least 3 vertices. [x,y] = x y x^-1 y^-1.

**Theorem 1.** Let G be a finite nilpotent group with |G| >= 3 whose commutator subgroup [G,G] is abelian. Then every connected Cayley graph of G has a Hamiltonian cycle.

There is no condition on S, on the nilpotency class, on the primes dividing |G|, or on the number of non-abelian Sylow subgroups.

**Corollary.** Every connected Cayley graph of a finite nilpotent group of nilpotency class at most 3 and order at least 3 has a Hamiltonian cycle. (Then [[G,G],[G,G]] lies in the fourth term of the lower central series, which is trivial.)

**Theorem 2.** Theorem 1 holds with the weaker hypothesis that for every g in G the subgroup [N(g),G] is abelian, where N(g) is the normal closure of g. (These are the nilpotent 3-metabelian groups. The condition differs from "[G,G] is abelian" only at the prime 2.)

**Theorem 3.** Let p be an odd prime and G a nilpotent group of order 2^a p^b >= 3, of any nilpotency class. Then every connected Cayley graph of G has a Hamiltonian cycle.

**Theorem 4.** Let p and q be different odd primes and G a nilpotent group of order p^a q^b >= 3, of any nilpotency class. Then every connected Cayley graph of G has a Hamiltonian cycle.

**Theorem 5.** Let G be a non-trivial nilpotent group such that every prime divisor of |G| is larger than the number of these prime divisors. Let T be a generating set of G that lies in one coset of a proper normal subgroup, for example a generating set with the least possible number of elements. Then the Cayley digraph with the arcs g -> gs, s in T, has a directed Hamiltonian circuit.

For groups of prime-power order these statements were known (Witte 1986). What was known before, and what is open, is in the [main README](../README.md).

## Files

| file | content |
|---|---|
| [`proof/main.pdf`](proof/main.pdf) | complete proof of Theorems 1, 2, 3 |
| [`proof/odd-primes.pdf`](proof/odd-primes.pdf) | complete proof of Theorems 4, 5 |
| [`OUTLINE.md`](OUTLINE.md) | statements and proof outline as plain text |
| [`RESULTS.md`](RESULTS.md) | table of the results, with the checks that were made |
| [`checks/`](checks/) | test programs, and one small finite check used by Theorem 4 |

If the preview of a PDF does not load on GitHub, download it directly: [main.pdf](https://github.com/alejlizardi/lovasz-hamiltonian-conjecture/releases/latest/download/main.pdf), [odd-primes.pdf](https://github.com/alejlizardi/lovasz-hamiltonian-conjecture/releases/latest/download/odd-primes.pdf).

## How it was checked

Independent runs of AI systems, which first tried to prove each statement without seeing the proof, checked the earlier notes from which these texts were made. They found several errors, which were repaired. The texts were then rewritten; in `main.pdf` the part on at most two primes (Propositions 4.1 and 4.2, Sections 5 and 6) is new or rewritten. Three further independent runs then read the present texts. They found no false theorem, but four incomplete places in `main.pdf`, which were repaired. The repairs themselves have not been read by an independent run yet. [`RESULTS.md`](RESULTS.md) says for each result what was done.

The programs in `checks/` build the cycles of parts of Sections 4 to 6 on random data and walk through them. They are tests; the proof of Theorems 1 to 3 does not rest on any computation. Theorem 4 uses three explicit small cycles that `checks/torus.py` verifies.

To build the PDFs: `latexmk -pdf main.tex` and `latexmk -pdf odd-primes.tex` in the folder `proof`.

## Keywords and related questions

Lovász conjecture; Hamiltonian cycle, hamiltonian cycle, Hamilton cycle; Hamiltonian path; Cayley graph; Cayley digraph; vertex-transitive graph; nilpotent group; metabelian group; abelian commutator subgroup (derived subgroup); p-group; direct product of p-groups; nilpotency class 3; Factor Group Lemma; voltage graph.

MSC 2020: 05C45 (Eulerian and Hamiltonian graphs), 05C25 (graphs and abstract algebra), 20D15 (finite nilpotent groups, p-groups).

- *Is every connected Cayley graph Hamiltonian?* Open in general. Known for p-groups; here for the nilpotent groups above.
- *Does every Cayley graph of a nilpotent group have a Hamiltonian cycle?* Open in general; here: yes if the commutator subgroup is abelian, or if at most two primes divide the order.
- *Does a Cayley graph of a direct product of p-groups have a Hamiltonian cycle?* The same answer, since a finite nilpotent group is a direct product of p-groups.
