# Results

Statements are given in full in [`README.md`](README.md) and in the PDFs. "Independent check" means: a separate run of an AI system that first worked on the statement without seeing the proof and then compared line by line. No human mathematician has reviewed anything here, and nothing is formalized yet.

| no. | made public | statement (short) | proof | checks |
|---|---|---|---|---|
| 1 | first release | G finite nilpotent, \|G\| >= 3, [G,G] abelian: every connected Cayley graph of G has a Hamiltonian cycle | `proof/main.pdf`, Theorem 1.1 | two independent checks of the statement and of the case of three or more primes, in an earlier version of the proof; the present text of Sections 4 to 6 is partly new and was tested by programs, not yet checked independently |
| 1a | first release | the same for all finite nilpotent groups of nilpotency class at most 3 | Corollary 1.2 | follows from 1; an earlier separate proof exists in unpublished notes |
| 2 | first release | the same if [N(g),G] is abelian for every g (3-metabelian) | Theorem 1.3 | as for 1 |
| 3 | first release | nilpotent of order 2^a p^b, any class: every connected Cayley graph has a Hamiltonian cycle | Theorem 1.4, Section 8 | independent checks of each part of the earlier version; one omitted argument was found and is now in the text (Lemma 8.18) |
| 4 | first release | nilpotent of order p^a q^b, p and q odd, any class: the same | `proof/odd-primes.pdf`, Theorem 3.1 | one independent check of the earlier version; finite check `checks/torus.py` |
| 5 | first release | directed Hamiltonian circuits if all primes are larger than their number and T lies in one coset | `proof/odd-primes.pdf`, Theorem 2.2 | one independent check of the earlier version |

External theorems used: Ghaderpour-Morris (arXiv:1111.6216) for 1, 2, 3; alternatively Keating-Witte (1985) for 3. Witte (1986) is used and also proved. None for 4 and 5.

## Later additions

| no. | date | statement | proof | checks |
|---|---|---|---|---|
| | | | | |

## Corrections

| date | what | where |
|---|---|---|
| | | |
