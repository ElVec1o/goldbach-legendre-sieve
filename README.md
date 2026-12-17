# The Legendre sieve for Goldbach pairs

Paper and programs: *The Legendre sieve for Goldbach pairs: the truncation constant e^gamma/2, a hyperbola expectation, and where the unproved error sits* (V. Bonfioli, version 1.1, 18 December 2026).

This is a bookkeeping paper about one classical route to Goldbach's conjecture, with exact computations. **It does not prove Goldbach's conjecture and claims no new bound on the exceptional set.** Every statement is labelled: proved (the exact Legendre identity), derived with the error terms not written out (the constant e^gamma/2 and its expansion in 1/ln n), computer evidence, or heuristic.

What it contains
- The exact identity A(n) = sum_d mu(d) N_d(n) for the number of primes q with n-q free of the odd primes <= sqrt n outside n (the Goldbach pairs with n-q > sqrt n, up to omega(n)+2).
- The truncated density W(n) = sum_{d | P(sqrt n), d <= n} mu(d)/phi(d) equals (e^gamma/2)(1 + (gamma - lambda)/ln n + ...) times the Mertens product; this is the origin of the factor 2e^{-gamma} in the untruncated Legendre main term (checked against exact sums to n = 10^10).
- A parameter-free hyperbola expectation for the progression counts, matching the exact sum to about 0.3% for 24 values of n up to 1.5e8, and the measured split of the remaining error at sqrt n and by k.
- An exhaustive margin: A(n) for every even n <= 10^6; min of A(n) ln^2(n)/n is 1.23, 1.43, 1.46 on 10^3-10^4, 10^4-10^5, 10^5-10^6.
- Measurements of the fluctuation of the Goldbach count (Gaussian and uncorrelated across n, variance fraction 0.16 to 0.31).

Layout
- `paper/goldbach_legendre.tex`, `paper/goldbach_legendre.pdf`
- `code/` Rust and PARI/GP programs behind each table (see "Reproducibility" in the paper). Rust: `rustc -O file.rs` (the programs read n from the command line; the larger runs take 10-60 s). PARI/GP: `gp -q file.gp < /dev/null`.

AI assistance: the work was carried out by the author with substantial assistance from Anthropic's Claude; see the acknowledgments in the paper.

Licence: paper CC BY 4.0, code MIT (see `LICENSE`).
