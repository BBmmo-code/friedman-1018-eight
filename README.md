# Nonexistence of a labeling of the eight-cell sum-product polyomino

**BBmmo-code (human) and GPT (AI, via OpenAI Codex)**  
Version 1.0.0 · 26 December 2026 · [Download the complete release](https://github.com/BBmmo-code/friedman-1018-eight/releases/tag/v1.0.0) · [Questions and corrections](https://github.com/BBmmo-code/friedman-1018-eight/issues)

[Read the paper](Eight-cell-proof.pdf) · [Editable manuscript](Eight-cell-proof.md) · [Exact checks and data](verification/) · [File checksums](SHA256SUMS.txt)

## The eight-cell problem

    a b .
    c d .
    e . f
    . g h

There are no eight pairwise distinct positive integers with equal row sums and equal column products in this diagram. The required equations are `a+b = c+d = e+f = g+h` and `ace = bdg = fh`. The integer 1 is allowed. The common sum and product may differ. The source is [Erich Friedman's October 2018 Math Magic problem](https://erich-friedman.github.io/mathmagic/1018.html). The seven-cell case concerns a different diagram.

The coefficient files and programs are part of the proof. The manuscript explains the four orderings, the reductions on the infinite regions and the finite bounds. Section 8 tabulates 363 dictionaries and 1,476 strict sign tests for the final partition. Preliminary calculations are counted separately.

## Reproducing the checks

Use CPython 3.12, a JDK 21 installation with `java` on the path, and Python assertions enabled. Leave `PYTHONOPTIMIZE` unset. From this directory, install the dependency and run the verifier.

```sh
python -m pip install python-flint==0.9.0
python -B verification/verify_all.py
```

The checks run offline after installation. For a single group append one of `pairs`, `bounds`, `lower`, `middle` or `upper` to the second command. Compare the output with the corresponding `verification/log_*.txt`. The Python build string may differ. Each successful group ends with `Completed` and its name. Individual checker commands in the paper assume the working directory is `verification/`.

The release contains 40 Python files, one Java file, 18 JSON files and five reference logs. The five groups call 30 verification entry points. Several source comments mention earlier working notes, including `rows.md`, `factors.md`, `high_L.md` and `u2_大余量.md`. Their mathematical content is explained in the consolidated manuscript. They are not runtime dependencies. To verify file integrity on systems with GNU coreutils run `sha256sum -c SHA256SUMS.txt` from the root of an extracted archive.

## Contributions and review

BBmmo-code directed the research project, requested a complete proof and reproducibility checks, and approved public release. GPT, operating through OpenAI Codex with parallel AI assistants, developed the argument, searched for certificates, wrote the programs and manuscript, and performed internal checks. No claim of priority, independent human verification or external peer review is made. All five groups were rerun from the packaged verification files using CPython 3.12.14, python-flint 0.9.0 and JDK 21. All 30 entries completed and the logs matched the two prior internal runs line by line. These tests verify the programmed assertions. The mathematical reductions still require reading the paper.

## Citation and reuse

BBmmo-code and GPT (AI via OpenAI Codex). *Nonexistence of a labeling of the eight-cell sum-product polyomino*. Version 1.0.0, 2026. [Archived source and proof materials](https://github.com/BBmmo-code/friedman-1018-eight/releases/tag/v1.0.0).

The [manuscript and original data](LICENSE-data.md) are released under CC BY 4.0. [MIT](LICENSE-code.txt) applies to the Python and Java verification programs. External dependencies retain their own licenses.
