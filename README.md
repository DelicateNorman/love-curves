# The sixth frequency · fundamental Love waves

[13-page note](proof.pdf) · [Text](proof.md) · [Methods and limitations](log.md) · [Selected technical events](trace.jsonl)

With two strictly increasing finite layers over faster bedrock (density fixed), can **two different profiles give exactly the same fundamental phase speeds at six distinct positive frequencies**? We prove at least five are possible. Section 8 gives a robustness result, Sections 9–12 a one-layer bound, recovery from a full curve, uniform finiteness and a generic sampling result. Six remains open in this note.

![Five common Love-wave phase speeds](profiles.png)

## Counterexample checker

On Python 3.12.3, no third-party packages required:

```sh
python check.py five.json
```

The example certifies **at least five** common frequencies. It deliberately reports BELOW SIX and exits 1. This is not a claim that there cannot be any more roots. Only CERTIFIED SIX with exit 0 would prove the existential answer. Unresolved signs or invalid inputs cannot certify success.

Input like [five.json](five.json):

- `models`: two rows of four rational strings, **squared** shear speeds a, b then actual thicknesses h, l in order from the free surface. Require 0 < a < b < 1, h,l > 0. The basement has squared speed 1.
- `probes`: ordered pairs of rational strings u, k, where u is **squared phase speed** and k is wavenumber. Use at least seven probes with strictly decreasing u for the target. Integer, finite decimal and fraction strings are accepted. Repeated probes do not count.
- Optional `order`: integer at least 2, default 20. Increase for large negative phase squares or inconclusive enclosures.

At each probe pick k strictly between the inverse fundamental curves. Keep both propagated displacements positive and each signed phase square below 4. Alternate which curve is higher. Probes are not intersections. Sections 3–6 explain why this test works and why an existential yes answer implies some such certificate even if the first example has tangencies.

## Independent verification and figure

Use an environment with assertions enabled:

```sh
python -m pip install python-flint==0.9.0 mpmath==1.3.0 numpy==2.5.5 matplotlib==3.11.2
python regular.py
python audit.py
python integrals.py
python figure.py
```

- regular.py uses python-flint alone beyond the standard library. It proves contraction about the five decimal centers in centers.txt by enclosing derivatives of matrix exponentials, then checks all 56 five-column minors and ten individual four-row determinants. The code numbers columns from zero; the note starts at one.
- audit.py checks rational and ball results on 512 probes and rejects 23 inadequate inputs.
- integrals.py uses 55-digit upward propagation and quadrature for an independent numerical sensitivity comparison. It does not certify rank.
- figure.py uses curves.py, matching impedances by bisection at fixed frequency. Its output is illustrative.

PDF build with Pandoc and TeX Live:

```sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=0.91in -V papersize:a4 -V fontsize=11pt -V colorlinks=true -V fontfamily=newtxtext
```

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions including supervision and computing resources. Original text and data [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); code [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
