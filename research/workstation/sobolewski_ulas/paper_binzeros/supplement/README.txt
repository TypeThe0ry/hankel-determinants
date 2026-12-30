Supplement to "Zeros of the binary-digit Hankel determinants of Sobolewski and Ulas" (Y. Fu, draft 25 Dec 2026).
One folder per section of the paper; each keeps the README of the note it came from.
  sec2_roots/        Section 2: run-formula survey, direct factorizations, certificates (cert.py, cert3.py, cert3_one.py) and logs.
  sec3_zcount/       Section 3: exact counts of zero compositions (cnt.c, cntz.c), bounds and data files.
  sec4_automatic/    Section 4: check_q61.py (+log) and the two referee check programs.
  sec5_twice_root/   Section 5: check_c57.py (+log); check_base_symbolic.py and check_run_formula_modp.py (+logs, with closed.py) for Proposition 5.5.
Software: Python 3.12.16, python-flint 0.9.0, SymPy, mpmath, NumPy; a C compiler for sec3.
Only Theorem 2.11, Proposition 2.8 (survey n<=2^16) and the computed exponents of Theorem 3.2 depend on these programs.
