# A charge test for forward lepton scattering

[17-page note](proof.pdf) · [Source](proof.md) · [Research record](log.md) · [Selected timed tool excerpts](trace.jsonl)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions to supervision and computational resources. OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, derivation, checking, computation and writing. 18 December 2026. Text and data CC BY 4.0; code Apache-2.0.

**Open question:** at the veto scale of §§2–3, is there a nondecaying coefficient of $\alpha^8 a^3 b^9 c^4 N$ in the full weighted QED rate? The broader factorization conjecture and the candidate light-by-light mechanism are due to [Hager and Schwienbacher](https://arxiv.org/pdf/2611.26026v1). The sign filter, tagged tests and mass path are the specific question here.

- §§4–8: exact interference and flavor projection, rational filter, and the precise restricted coherence hypothesis predicting zero at leading power.
- §§9–12: power suppression at the first allowed order, azimuthal improvement and a separate real-soft angular estimate.
- §§13–15: a charged-pair example saturating the tree bound and a two-photon control.
- §16: the contribution of a single topology is not an answer.

## Finite checks

Run in this folder using Python 3.12.3. Only the rational charge filter is standard-library only. The other scripts use python-flint (tested 0.9.0) and explicit spinor checks also use mpmath. Leave assertions enabled.

```sh
python3 -B charges.py
python3 -B tree.py
python3 -B spin.py
python3 -B pairs.py
python3 -B pairspin.py
```

**Use of the filter.** Each row of [weights.csv](weights.csv) is a charge triple, number of copies and rational multiplier. Multiply the multiplier by the corresponding complete order-eight coefficient (with the event weight fixed), then sum all rows. It also works for coefficients of an asymptotic expansion if a common expansion is justified independently. Never input an individual diagram as though it were a rate. [charges.py](charges.py) computes the weights by two different rational interpolation methods, checks the entire allowed monomial space and rejects single missing or sign-flipped coefficients. Run output: [charges.out](charges.out). To check another rational stencil call `charges.verify(charges.read(path))` in Python with the same CSV schema.

**Exact traces.** [tree.py](tree.py) · [output](tree.out) implements the rational kinematics, truncated Taylor arithmetic and the two-photon calculation. The three entries for a Taylor jet are coefficients, not successive derivatives. Physical gamma matrices are $i$ times the real generators used; there are 16 gamma matrices in total per product of traces, so the common factor is one. Both photon Ward substitutions are tested, including omission of an ordering. [pairs.py](pairs.py) · [output](pairs.out) implements §14 using the same rational framework. The finite-angle fractions are large because no numerical denominators were rounded.

**Separate calculation.** [spin.py](spin.py) · [output](spin.out) and [pairspin.py](pairspin.py) · [output](pairspin.out) use complex Dirac spinors at 72 decimal digits. The two-photon calculation uses physical transverse polarizations. The pair calculation explicitly sums all six assignments and checks current conservation. At parameters 1/10 and 1/100 the direct spin sums are compared with exact traces to relative tolerance $10^{-58}$. Smaller parameters test the limits including their signs. These are pointwise tree checks with $Q=2$ and masses set to zero only to compute the leading coefficient at this order.

None of the programs computes the order-eight dynamics or certifies the small-mass limit. A positive or negative answer still requires expert checking. Build the PDF with Pandoc and pdfLaTeX (newtx and Source Sans Pro):

```sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=0.91in -V papersize:a4 -V fontsize=11pt -V colorlinks=true -V fontfamily=newtxtext
```
