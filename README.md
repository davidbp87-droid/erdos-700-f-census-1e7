# Erdős Problem #700 — exact census of f(n) for composite n ≤ 10⁷

**Author:** David Balsa <davidbp87@gmail.com> · **Date:** 2026-12-25
**Outcome class:** PARTIAL (finite advance). This does not solve Erdős
Problem #700. No prize is attached to this problem, and nothing here would
be prize-eligible in any case: parts (a) and (c) remain open, and part (b)
was already answered affirmatively by others (see Novelty).

## Problem

For composite n let

  f(n) = min_{1<k≤n/2} gcd(n, C(n,k)),

P(n) the largest prime factor of n and Q(n) the largest prime-power divisor
of n. Erdős and Szekeres (1978) asked: (a) characterise composite n with
f(n) = n/P(n) (the 1978 paper's prose uses n/Q(n)); (b) are there infinitely
many composite n with f(n) > √n?; (c) is f(n) ≪_A n/(log n)^A for every A?

## Exact result

f(n) was computed **exactly for every composite n ≤ 10⁷** (9,335,420 values).
Headline counts:

| quantity | value |
|---|---|
| composite n ≤ 10⁷ | 9,335,420 |
| #{n : f(n) > √n} | **157,823** |
| #{n : f(n) = n/P(n)} | 4,589,754 (49.17%) |
| #{n : f(n) = n/Q(n)} | 4,612,695 (49.41%) |
| max f(n) | 92,825 at n = 9,375,325 (= 101 · 92,825) |

Per-decade counts of f(n) > √n: 3,190 (n ≤ 10⁵), 18,616 (10⁵ < n ≤ 10⁶),
136,017 (10⁶ < n ≤ 10⁷). The full list of the 157,823 pairs (n, f(n)) with
f(n) > √n is in `f_gt_sqrt_1e7.txt`. A running FNV-1a hash over all
(n, f(n)) pairs in increasing n is `1e4739b84eeea9b5` (see `census.log`), so
a re-run can be compared bit-for-bit without storing the whole table.

This extends the previously published exact census (composite n ≤ 10⁶,
SciNet investigation of 2026-07-28) by a factor of ten. As a control, the
same program at N = 10⁶ reproduces that census exactly: 921,501 composites,
21,806 with f(n) > √n, 475,416 with f(n) = n/P(n), max f = 14,053 at
n = 744,809.

## Method (exactness)

Naive minimisation over all k ≤ n/2 is infeasible at 10⁷. The program uses
the following exact reduction. If gcd(n, C(n,k)) = d then n/d divides k:
indeed n/gcd(n,k) divides C(n,k) (from k·C(n,k) = n·C(n−1,k−1)), hence
divides d, so n/d | gcd(n,k) | k. Therefore, testing the divisors d of n in
increasing order and, for each d, only the indices k = (n/d)·t with
1 ≤ t ≤ d/2, the first d attained as a gcd is exactly f(n). The search is
bounded by the classical f(n) ≤ n/Q(n) for n not a prime power (attained at
k = Q(n)); for prime powers f(p^a) = p. Each gcd(n, C(n,k)) is evaluated
prime-by-prime via Kummer's theorem (v_p of a binomial coefficient = number
of carries when adding k and n−k in base p), capped at v_p(n). No floating
point, no heuristics, no probable-prime tests: every value is exact.

## Verification (adversarial self-audit)

- **Independent second implementation** (`verify700.py`, Python, separately
  written): brute force with exact big-integer binomials for all composite
  n ≤ 2000 agrees with `sample.txt`; a second divisor/Kummer implementation
  agrees on sampled large n and recomputes the f(n) > √n count up to 20,000.
- **External control:** at N = 10⁶ the program reproduces the published
  SciNet census counts exactly (above), and f-values agree with OEIS A091963
  (b-file n = 2..10000; a(n) = f(n) for composite n).
- **Negative controls:** `verify700.py` asserts known values
  (f(30)=6, f(195)=13, f(225)=5, f(252)=9, f(340)=17, f(12)=3, f(36)=4 —
  note 195, 225, 252, 340 are cases where the minimum is *not* attained at a
  divisor k of n) and that perturbed values f+1 are rejected.
- **Clean-copy test:** the package was copied to a fresh directory and the
  documented commands below were run there (see `verification.log`).

## Reproduce

```
gcc -O2 -o census700 census700.c -lm
nice -n 10 ./census700 10000000 f_gt_sqrt_1e7.txt sample.txt
python3 verify700.py sample.txt
```

The census took ~10 CPU-minutes (single thread) on the author's machine.
`sha256sum -c SHA256SUMS` checks all files.

## Novelty check (2026-12-25)

Checked before computing, and again before packaging:

- OEIS A091963 (b-file to n = 10000) and A402267: no census beyond 10⁴.
- SciNet investigation 2026-07-28: exact census to 10⁶ (counts above);
  nothing larger found.
- Zenodo/DataCite by problem number: December 2026 deposits prove equality
  f(n) = n/P(n) or n/Q(n) for density-one primes with bounded cofactors and
  for fixed finite families in prime-power form — infinite-family theorems,
  not a census.
- Erdős Problem a Day: verified submission reviewed 2026-12-12 classifying
  f(6r); Palomar 2026-12-22 formalising f(dq) for prime q > d. Part (b) is
  settled affirmatively (Tresmontant's three-prime argument, verified
  2026-11-22; Lean proof registered 2026-12-04). Parts (a) and (c) remain
  open. No exact census beyond 10⁶ was found in any of these sources.

## Caveats

- Finite census only: it does not characterise equality cases (a), does not
  prove or disprove the bound in (c), and adds nothing to the proof of (b)
  beyond data. The record values of f(n) in range have n/f(n) prime or small
  (largest record 92,825 at n = 101·92,825), consistent with the extremal
  envelope tracking n/(log n)^≈1.5 reported at 10⁶, but that is an
  observation, not a theorem.
- Exactness rests on the reduction proved above and on the C program; the
  independent Python verifier and the 10⁶ external control are the checks
  against implementation error. There is no solver-trusted or conditional
  component.

## Disclosure

Produced with AI assistance by Muse (Meta) Spark 1.3 under the author's
authorisation. David Balsa authorised the work and did not personally check
the mathematics. Not peer reviewed. See `SUBMISSION.md`.

## Follow-up (2026-12-26)

See FOLLOWUP.md: an independently written parallel verifier
(`followup_verify700.cpp`) recomputes f(n) for every composite
n ≤ 10^7 in one command and reproduces all headline counts and the
full f(n) > √n list (log: `followup_verification.log`).
