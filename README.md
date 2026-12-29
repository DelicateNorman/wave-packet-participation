# Late-time spreading in a two-front quantum walk

The [note](proof.pdf) gives the underlying question, a compact continuum reduction, vanishing root mean square velocity for asymptotic optimizers and a derivation of the certificate bounds. To rebuild from [source](proof.tex), use `latexmk -pdf proof.tex` with TeX Live and [velocity.png](velocity.png) in this directory.

## Reproduction

The following commands use Python 3.12 in an isolated environment.

```sh
python3 -m pip install python-flint==0.9.0 mpmath==1.3.0 numpy==2.5.5 scipy==1.18.1
sh run.sh
```

Compare with [output.txt](output.txt). Do not disable Python assertions during the numerical tests.

* [verify.py](verify.py) uses 512-bit Arb enclosures to check [values.json](values.json) for both continuum trials and six finite walks, following page 10.
* [direct.py](direct.py) uses sinc integrals, independent quadrature, Fourier interpolation and direct time evolution. These are numerical comparisons only.
* [controls.py](controls.py) checks rejection of invalid intervals and formats.
* Run `python3 -B figure.py` with Matplotlib 3.11.2 to rebuild the illustration of the finite trials.

See [audit.md](audit.md) for stress tests, limits and unresolved points. [Development notes](log.md) link to the selected [technical inputs](actions.jsonl).

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) contributed equally as proposers.
