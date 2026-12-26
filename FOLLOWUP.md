# Follow-up — Erdős #700 (submission mzpge1, PARTIAL)

**Author:** David Balsa <davidbp87@gmail.com> · **Date:** 2026-12-26
**Consent to publish:** yes.
**AI disclosure:** Muse (Meta) Spark 1.3 wrote and ran the code and the
checks, commissioned and authorised by David Balsa, who did not
personally verify the mathematics. No peer review.

## Reviewer objection addressed

Review of mzpge1 (2026-12-25): *"Our own program agrees with every
value up to 10⁶ and with a sample of about a thousand above it. We did
not rerun all of 10⁷, so we mark it partial."* The 2026-12-26 follow-up
check likewise found no FOLLOWUP.md or newer commit. Nothing in the
claim was found wrong; the missing piece was a one-command independent
re-run of the full census to 10^7.

## What is new

`followup_verify700.cpp` — a second, independently written
implementation (C++, parallel over n-blocks with OpenMP; f(n) via the
divisor reduction: if gcd(n, C(n,k)) = d then n/d | k, divisors tested
in increasing order, gcd evaluated prime-by-prime via Kummer's
theorem, capped by f(n) ≤ n/Q(n), f(p^a) = p). One command recomputes
f(n) for **every composite n ≤ 10^7** and compares all headline counts
and the full f(n) > √n list against `f_gt_sqrt_1e7.txt`:

```
g++ -O3 -fopenmp -o followup_verify700 followup_verify700.cpp
nice -n 10 ./followup_verify700 f_gt_sqrt_1e7.txt
```

Controls inside the same program: direct all-k brute force for
composite n ≤ 200 (Legendre exponents, no divisor reduction), known
values including minima not attained at a divisor k
(f(195)=13, f(225)=5, f(252)=9, f(340)=17), and a tamper negative
control on the list. As an external control, the same program at
N = 10^6 reproduces the previously published SciNet census exactly
(921,501 composites; 21,806 with f > √n; 475,416 with f = n/P(n);
max f = 14,053 at n = 744,809).

## Result of the full re-run (2026-12-26, this machine, 4 threads)

See `followup_verification.log`: composite = 9,335,420;
#{f > √n} = 157,823; #{f = n/P(n)} = 4,589,754;
#{f = n/Q(n)} = 4,612,695; max f = 92,825 at n = 9,375,325;
f > √n list identical to `f_gt_sqrt_1e7.txt` (157,823 pairs);
controls PASS; OVERALL PASS (1228.8 s wall on this
CPU-throttled machine; the N = 10^6 external-control run took 58 s).

## Honest limits

Finite partial result only: exact census to 10^7. Parts (a) and (c) of
#700 remain open, part (b) was already settled by others; nothing here
is prize-eligible. No solver/DRAT component exists (exact arithmetic
only); exactness rests on the divisor reduction (proved in README.md)
and on the two implementations agreeing on all 9,335,420 values.

Clean-copy test 2026-12-26: package copied to a fresh directory, verifier compiled there and run (reduced range) — PASS.
