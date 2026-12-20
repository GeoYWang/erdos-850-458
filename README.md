# Erdős problems #850 and #458: a lemma and computations

No counterexamples were found. This repository contains the code and logs behind the following statements.

## #850 (Erdős–Woods)
**Lemma.** If x < y and x+i, y+i have the same prime factors for i = 0, 1, 2, then every prime dividing
y(y+1)(y+2) divides y − x. So R = rad(y(y+1)(y+2)) ≤ y − x < y, and (y(y+2), 1, (y+1)^2) is an abc triple of quality > 2.

- `code/p850y.c`: complete search over all y ≤ 10^18 (any x < y). One of y, y+1, y+2 has rad(t)^3 < 2t; all such t are
  enumerated and the two neighbours are factored. Result: no solution. Logs: `logs/p850y_T1e18_*.log`.
  Validation: `code/p850y_brute.c` (direct radical sieve) gives identical output for the relaxed inequality < 2Fy,
  F = 10, 100, 1000, y ≤ 10^7.
- `code/p850big.c`: S-unit search, x ≤ 10^7 and y ≤ 10^100 (exact check with GMP). No solution.
  The two-term run (x ≤ 10^6, y ≤ 10^100) returns only x = 2^r − 2 and (75, 1215).
- `code/p850.c`: first-round search, x ≤ 10^8, y ≤ 10^19.

## #458
A counterexample needs at least two prime powers (exponent ≥ 2) in one prime gap. Above 10^18, two powers with
the same exponent are more than 2√p apart, so a gap shorter than 10^5 would need two powers with different exponents.

- `code/p458.c`: all prime powers ≤ 10^18 and every prime gap containing two of them (only 5 such gaps).
- `code/p458_far.c` + `p458_far_check.py`: all pairs r^a, q^b with q^b in (10^17, 10^30] and |r^a − q^b| ≤ 10^5.
  Only one pair exists, and a prime lies between them.
- Conclusion: the inequality holds for p_{k+1} ≤ 2^64, and up to 10^30 if all prime gaps below 10^30 are shorter than 10^5.

## Building
`gcc -O2 [-fopenmp] -o prog file.c -lm` (p850big also needs `-lgmp`; `mini_gmp.h` only declares the few GMP functions used
because the original machine had libgmp without headers). Usage is in the comment at the top of each file.

These are uncertified computations. Code and analysis were produced with Claude (Anthropic).
