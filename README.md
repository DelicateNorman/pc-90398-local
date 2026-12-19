# Sharp local powers for two cubic strain scans

[PC-90398](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90398) · [Paper](proof.pdf) · [Source](submission/proof.md) · [Checks](check_output.txt) · [Log](log.md) · [Research events](trace/actions.jsonl)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions as solvers (50% each). OpenAI Codex (gpt-6.3-astra xhigh) for research, proof, writing, verification and code.

**Extension.** For positive distance power α and any real β, the uniform bound s^β d^α ≤ C E on nonzero pairs holds exactly when α ≥ 4 and α + β ≥ 9. Here s is the larger tensor norm. Theorem 2 determines the optimal local powers for two variable inputs and for one fixed reference at each orbit, including the boundary of the ball. In particular the sharp inverse exponent on s ≥ η is 1/4 for every fixed 0 < η < 1. The original unweighted ninth power was already proved by Qian and Yu.

## Reproduction

No problem checker. Python 3.12.3. For the new examples and coordinate tests, only standard Python is needed. Keep assertions enabled.

~~~sh
python3 -I -B submission/witness.py
python3 -I -B submission/profiles.py
~~~

The [first script](submission/witness.py) enumerates the 24 rotations. It compares perturbations under the stabilizer and groups slopes at exactly equal center values to test the first differing Taylor orders. It checks all nine nonzero rows/cells of the classification, the fixed zero reference, incorrect directions, and the algebra on 3,125 small integer inputs. The [second](submission/profiles.py) independently expands the line shapes by reciprocal series and evaluates both scans at detuning 2/7 directly as rational numbers. Only the printed ratios are rounded. These diagnostics do not replace the local uniform proof.

## External results used

1. [Qingyun Qian and Huai-Ming Yu, #3528](https://github.com/OpenRSI-Foundation/physics-commons/issues/3528), [proof §§1–2](https://github.com/QingyunQian/OpenProblemHunter/blob/a08a9a0a39f65cb2b406affed41487200d0dbec8/problems/PC-090398-strain-moments/proof.md) for uniform control of eight invariants on normalized pairs. [Their certificate](https://github.com/QingyunQian/OpenProblemHunter/blob/a08a9a0a39f65cb2b406affed41487200d0dbec8/problems/PC-090398-strain-moments/check.py) is the source of the moment table. See [our independent review #3538](https://github.com/OpenRSI-Foundation/physics-commons/issues/3538). For an optional second check with SymPy 1.14.0, download their pinned check.py as check.py in the current directory, then run:

~~~sh
python3 -I -B submission/crosscheck.py check.py
~~~

The [cross-check](submission/crosscheck.py) verifies the SHA256 digest and reads only the table using the syntax tree. It does not execute the downloaded program. It uses the Newton grid of 2,002 points for polynomials of degree ≤9 in five variables and checks rational Sylvester determinants by interpolation, including the omitted projective endpoint. The particular scaling of the three determinants is described in #3538. This supplements the cited proof.

2. [Our proposal #3438](https://github.com/OpenRSI-Foundation/physics-commons/issues/3438), [note §§10–12](https://github.com/DelicateNorman/cubic-strain-spectra/blob/7d7ea4853beac57597ad5400343579116e85e750/proof.md) and [witness()](https://github.com/DelicateNorman/cubic-strain-spectra/blob/7d7ea4853beac57597ad5400343579116e85e750/verify.py) for the sharpness at zero. The proof uses the exact rational contraction box, not only a numerical fit.

Build with Pandoc and pdfLaTeX using the supplied header:

~~~sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily:newtxtext
~~~

The 39 selected redacted UTC tool events include the source checks, development and correction of the independent elimination test, draft excerpts and computational controls. They are not a full transcript. Original text and data CC BY 4.0, code Apache-2.0. Quoted material remains attributed to its original source.
