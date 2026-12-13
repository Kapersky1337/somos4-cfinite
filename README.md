# Somos-4 is not a C-finite sequence sampled at polynomial or exponential-polynomial places

Zeel Patel, December 2026

**Paper:** [Patel-Somos4-Rowland-question.pdf](Patel-Somos4-Rowland-question.pdf) (10 pages, LaTeX source in [`paper/`](paper/))

In *How to generate as many Somos-like miracles as you wish* (J. Difference Equ. Appl. 20 (2014), 852-858; [arXiv:1303.5306](https://arxiv.org/abs/1303.5306)), Shalosh B. Ekhad and Doron Zeilberger show that a C-finite sequence sampled at polynomial or exponential-polynomial places satisfies non-linear recurrences. The acknowledgement of their revised version ([12 June 2013, on Zeilberger's page for the paper](https://sites.math.rutgers.edu/~zeilberg/mamarim/mamarimhtml/somos.html); it is not in the arXiv version) records Eric Rowland's question whether the original Somos-4 sequence ([A006720](https://oeis.org/A006720)) is a subsequence of a C-finite sequence, and offers $100 to the OEIS Foundation for an answer.

## Results

- **The literal question.** Read literally, the answer is a trivial yes: Somos-4, which is 1, 1, 1, 1, 2, 3, 7, 23, ..., sits inside the C-finite sequence 1, 1, 1, 1, 2, 3, 4, 5, ... (Proposition 2.1).
- **Theorem A (polynomial places).** There is no C-finite sequence f over the complex numbers and no integer-valued polynomial p with Somos-4 equal to f(p(n)) for all large n. This also holds along every arithmetic progression of indices. The proof is elementary. By Hone's sigma-function formula, Somos-4 is exp(quadratic in n) times a theta factor with infinitely many Fourier modes at an irrational frequency, and a C-finite sequence sampled at polynomial places cannot produce that.
- **Theorem B (exponential-polynomial places).** The same holds for places POL(n, 2^n, ..., m^n), the places of the Main Theorem of Ekhad and Zeilberger. This part uses the growth theorem of van der Poorten, Schlickewei and Evertse.
- **Closed form.** Along the way the paper rewrites Hone's sigma-function formula for Somos-4 as $s(n) = K e^{D(n-3/2)^2} \vartheta_4(\pi\theta(n-3/2), q)$ with explicit real constants.

Section 9 of the paper says exactly what is and is not claimed, and compares the result with the closest earlier work, by Luca and Ward (New York J. Math. 22 (2016)).

## Reproducing the numbers

```
cd code
python3 exact_checks.py   # exact rational checks, standard library only
python3 numerics.py       # 60-digit checks of the analytic formulas, needs mpmath
gp -q -f pari_check.gp    # independent checks in PARI/GP
```

Each script runs in a few seconds. Its expected output is in the `.log` file next to it. The logs were made with Python 3.14.7, mpmath 1.3.0 and PARI/GP 2.19.1; with other versions the last digits of the printed error sizes may differ.

## Status

This is a preprint and has not been refereed. Comments and corrections are welcome as GitHub issues. The work was done in collaboration with an AI system (Claude, Anthropic).

## Citation

Zeel Patel, *Somos-4 is not a C-finite sequence sampled at polynomial or exponential-polynomial places*, preprint (2026), https://github.com/Kapersky1337/somos4-cfinite

## License

The paper is licensed under CC BY 4.0 and the code under the MIT License (see [LICENSE](LICENSE)).
