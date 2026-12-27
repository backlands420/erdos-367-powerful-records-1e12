# Erdős #367 (records of Q_k(n) = B_2(n)...B_2(n+k-1)/n^2, k = 2..8): complete record list for n <= 10^12

Extends our repositories for n <= 10^10 and n <= 10^11 (78 records in total) to every n <= 10^12.
B_2(m) = product of p^a over the prime powers p^a || m with a >= 2.

## Result (computational)
Records for n <= 10^12: 86 in total. The first 78 (n <= 10^11) are reproduced exactly. The 8 new ones, all in (10^11, 10^12]:

| k | n | Q_k(n) | log P / log n |
|---|---|---|---|
| 4 | 160,150,258,573 | 1,340,855.14 | 2.5469 |
| 6 | 176,917,507,324 | 694,202,735.08 | 2.7861 |
| 6 | 207,647,744,720 | 1,437,148,075.42 | 2.8092 |
| 8 | 777,121,945,598 | 860,777,644,657.6 | 3.0037 |
| 5 | 812,920,030,799 | 5,168,540,617.60 | 2.8156 |
| 6 | 812,920,030,798 | 5,168,540,617.61 | 2.8156 |
| 6 | 812,920,030,799 | 20,674,162,470.39 | 2.8661 |
| 8 | 812,920,030,796 | 92,806,315,330,286.4 | 3.1728 |

Exact products P are in `results/records_1e12.txt` (columns k, n, Q, exponent, P). For k = 2, 3, 7 there is no new record after 8, 2,239,277,040 (k=2), 63,101,375 (k=3), 14,693,457,645 (k=7).

## Method
`src/rec.c` (OpenMP): segmented sieve of 2^22 integers, B_2 accumulated by visiting only multiples of p^2 (p <= 10^6), log-sums for all k = 2..8, candidates kept when within 1e-9 of the running maximum. `src/post.py` resolves the candidate list exactly (sympy factorisation, Fractions) and prints the records. 87 candidates, 86 records. Run: `./rec 1000000000000 4 > cand.txt; python3 post.py < cand.txt`.

## Checks
* Validation: the same program/post-processing at N = 10^8 gives exactly the first 70 records of the earlier list.
* The 78 records for n <= 10^11 coincide with the list of our first program (`e367.c`, repository erdos-367-powerful-records-1e11), which was computed independently.
* The 8 new records were re-computed by a separate numpy sieve on windows [n-2·10^6, n+10^6) around each (`checks/window_scan_numpy.py`): window maximum at the same n for the same k, and exact P recomputed with sympy factorint.
* NOT independently checked: that no further n in (10^11, 10^12] beats the previous maximum (this rests on `rec.c` alone: the original e367.c would need ~70 CPU hours).
No human has refereed it.

## Second check before publishing
A second Claude session wrote review/check2_367.py (plain trial division, no sympy, no shared code; run as `python check2_367.py results/records_1e12.txt`). It recomputes B_2 and the exact product P for the 8 new records: all 8 agree with the P column. It also checks, in exact rational arithmetic, that every listed record strictly beats the previous record of the same k (86 rows, 0 problems). Like the checks above, it does not show that no other n in (10^11, 10^12] is a record.
