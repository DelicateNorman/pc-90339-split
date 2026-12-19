# Two messages and projective first measurements on maximally entangled ququart triples

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions. [Physics Commons PC-90339](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90339).

[Eight-page note](proof.pdf) · [Proof source](submission/proof.md) · [Output](check_output.txt) · [Research log](log.md) · [Selected technical events](trace/actions.jsonl)

Partial solution. Two classical messages suffice for every triple with a common invariant two-plane after normalization. For a nonempty open family of triples, **no projective first measurement** allows two messages, even with arbitrary feedback measurements, private local workspaces and either initiator. This concerns the induced effects on the original input. The question with unrestricted first POVMs remains open.

Read §§2–3 for the two-block protocol, §§3–4 for the exact branch and complementary-plane tests, §§5–7 for the obstruction and §8 for the quaternionic example. This is a written proof with no official checking program. Auxiliary checks (Python 3.12.3, SymPy 1.14.0 and NumPy 2.5.5):

```sh
python3 -I -B submission/exact.py
python3 -I -B submission/protocol.py
```

The first script verifies the Jacobian over the rationals, elimination and no-rank-one examples, the complementary block criterion and an inconsistent linear system from the example of Abdul-Hadi. The second checks the actual conditional overlaps for the three phase cases. It solves the common-phase balance by a real nullspace computation rather than the proof's singular-value construction. Finite diagnostics are not the dimension argument.

To rebuild the PDF with Pandoc and TeX Live (New TX):

```sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V colorlinks=true -V fontfamily:newtxtext
```

OpenAI Codex (gpt-6.3-astra xhigh) for research, derivation, checks, programming and writing. Both listed contributors supplied supervision and computing resources. Original text and data CC BY 4.0, code Apache-2.0. External references retain their own terms.
