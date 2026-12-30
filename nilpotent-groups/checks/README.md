# Checks

Run the commands in this folder (`nilpotent-groups/checks`). Python 3 with numpy (needed for `model.py`, `small_primes.py`, `two_rows.py`). "`proof/main.pdf`" means `nilpotent-groups/proof/main.pdf`. Each program runs in one thread, needs little memory, and prints `COMPLETE` at the end.

| program | what it does | role |
|---|---|---|
| `torus.py` | `python torus.py` (under a second). Verifies the three base cycles on C_3 x C_5 and C_5 x C_3 with properties (1)-(4) and the cuts at which rows and columns can be inserted. The insertion itself is proved in the text, not run. | **used in the proof** of `proof/odd-primes.pdf`, Lemma 3.2 |
| `counts.py` | `python counts.py 700` (a few seconds). Evaluates the column counts (N1)-(N5) of Section 7.4 of `proof/main.pdf` for all a up to the given bound, with the extra condition for the pair F in (N1) at the levels where A is not empty. | control only; the inequalities are proved in the text |
| `model.py`, `small_primes.py` | `python small_primes.py 0 400 60000` (about half a minute); `python small_primes.py 0 700 60000 parity` (about two minutes). Two more modes, `combined` and `twochange`, aim at rare cases. Builds the cycles of Sections 4.2, 4.3, 5 and 6 (without 6.6) of `proof/main.pdf` on random voltage data, makes every switch and lift, and walks through the final cycle. | test only |
| `two_rows.py` | `python two_rows.py` (seconds). The same for Section 6.6 (|G/N| = 2). | test only |

What these programs do not test: Propositions 4.3 and 4.4, the rerouted path for n odd in Proposition 4.1, the quotation of the theorem of Ghaderpour and Morris, Sections 7 and 8. The data are abstract voltage graphs, not groups; so Section 2 (which translates groups into such data) is not tested either. If `small_primes.py` finds none of the operations that the text allows, or if a cycle is not Hamiltonian, it prints `FAIL`.
