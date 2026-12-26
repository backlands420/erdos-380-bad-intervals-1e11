# Erdős #380 — exact counts of bad-interval integers, extended from 10^8 to 10^11

Finite computational partial result for Erdős problem #380. An interval [u,v] is bad if the largest prime factor of u(u+1)…v occurs with exponent > 1. B(x) counts n ≤ x lying in a bad interval, B'(x) = #{n ≤ x : P(n)² | n}. B(x) ~ B'(x) is Tao's theorem (arXiv:2603.27990); this **does not** reprove or improve it and claims no prize. It extends David Balsa's census (x ≤ 10^8) by three decades.

## Results (exact)

| x | B(x) | B'(x) | B − B' | B/B' |
|---|---|---|---|---|
| 10 | 3 | 3 | 0 | 1.000000 |
| 100 | 20 | 18 | 2 | 1.111111 |
| 1,000 | 95 | 87 | 8 | 1.091954 |
| 10,000 | 442 | 402 | 40 | 1.099502 |
| 100,000 | 2,080 | 1,893 | 187 | 1.098785 |
| 1,000,000 | 9,912 | 9,107 | 805 | 1.088394 |
| 10,000,000 | 48,267 | 44,947 | 3,320 | 1.073865 |
| 100,000,000 | 241,790 | 228,101 | 13,689 | 1.060013 |
| 1,000,000,000 | 1,244,304 | 1,185,817 | 58,487 | 1.049322 |
| 10,000,000,000 | 6,553,191 | 6,298,636 | 254,555 | 1.040414 |
| 100,000,000,000 | 35,249,269 | 34,113,192 | 1,136,077 | 1.033303 |

The rows up to 10^8 equal Balsa's table. New, as far as searched (26/12/2026, OEIS search for the values): the rows for 10^9, 10^10 and 10^11.

## Method

`src/c380.c`: segmented sieve for P(n) and its exponent, then a monotone stack over P(n): a maximal stretch with all P ≤ p containing p is covered when the total exponent of p in it is at least 2. Blocks are processed independently with a margin of 200,000 on each side (the program stops if a covering stretch could reach a counted range from outside the margin). `./c380 100000000000`, about 45 min on 3 cores.

## Verification

`review/v380.c` is a second program with a different method (direct left/right scanning from each anchor, no stack). It reproduces B and B' exactly at 10^8, 10^9, 10^10 and on three windows of 5·10^7 integers near 5·10^10, 9.9·10^10 and 10^11 (`review/ver380.txt`). The full count at 10^11 was not recomputed independently. Both programs were written by Claude; this is not an external review.

## Second check before publishing

A second session checked part of it independently. A plain Python scan of every interval [u,v] in [1,4000] gives B = 3, 20, 95 at x = 10, 100, 1,000. A direct count of B' gives 402, 1,893 and 9,107 at 10^4, 10^5 and 10^6. All of these agree with the table. The data file has the same values as the table.

## Authorship

backlands420. Programs and text by Claude (Anthropic, via Claude Code); the submitter did not check the mathematics personally. No human referee, no Lean. Not a priority claim: David Balsa's table is the previous one.
