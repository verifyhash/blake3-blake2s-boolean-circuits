# BLAKE3 & BLAKE2s Boolean Circuits: 10,173 ANDs (57,571 Gates) and Sub-300 AND-Depth (`AD = 285`)

Verified straight-line Boolean circuits strictly over the 2-input gate basis `{AND, XOR, XNOR}` (**zero `NOT` gates, zero dead gates**) implementing both **BLAKE3** (7 rounds, 56 quarter-rounds) and **RFC 7693 BLAKE2s** (10 rounds, 80 quarter-rounds) compression functions, in both fixed single-block (`512`-in) and full variable-state compression forms.

## Headline Results

| Circuit *(this release)* | Inputs | Total Gates | AND | XOR | XNOR | NOT | Gate Depth | AND-Depth | Notes |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| **`blake3_input512_min_gate`** | 512 | **57,571** | **10,173** | 40,606 | 6,792 | **0** | **2,015** | **625** | Smallest BLAKE3 64B root block in this release (< half of SHA-256 ANDs) |
| **`blake3_input512_min_ad`** | 512 | **116,384** | **50,210** | 52,859 | 13,315 | **0** | **680** | **285** | Sub-300 AND-depth BLAKE3 via pipelined (a+m) Sklansky |
| **`blake3_compress_min_gate`** | 896 | **58,724** | **10,298** | 41,627 | 6,799 | **0** | **2,058** | **626** | Smallest full BLAKE3 compression (896-in) in this release |
| **`blake3_compress_min_ad`** | 896 | **117,204** | **50,577** | 53,449 | 13,178 | **0** | **683** | **286** | Sub-300 AND-depth full BLAKE3 compression |
| **`blake2s_input512_min_gate`** | 512 | **82,747** | **14,589** | 58,394 | 9,764 | **0** | **2,864** | **883** | Smallest BLAKE2s-256 64B hash in this release (hashlib.blake2s verified) |
| **`blake2s_input512_min_ad`** | 512 | **167,131** | **71,950** | 75,803 | 19,378 | **0** | **968** | **405** | Lowest-depth BLAKE2s-256 64B hash via pipelined (a+m) Sklansky |
| **`blake2s_compress_min_gate`** | 833 | **84,173** | **14,714** | 59,784 | 9,675 | **0** | **2,911** | **884** | Smallest full BLAKE2s compression (833-in) in this release |
| **`blake2s_compress_min_ad`** | 833 | **167,879** | **72,321** | 76,623 | 18,935 | **0** | **972** | **406** | Lowest-depth full BLAKE2s compression |

All eight circuits pass 128-vector bitsliced verification (including official BLAKE3 test vectors and Python `hashlib.blake2s`), with zero dead gates, zero `NOT` gates, and must-fail mutation controls. No claim of proven global lower-bound optimality is made; descriptions refer to trade-offs among the circuits in this release.

## Architectural & Mathematical Summary

1. **Exact 3-Operand Quarter-Round Bit-Heaps (`61 ANDs` vs `62`):** Every `a = a + b + m` addition inside quarter-round `G` is compressed as a single 3-operand mod-$2^{32}$ bit-heap (`61` ANDs vs `2 × 31 = 62` pairwise), saving 112 ANDs on BLAKE3 and 160 ANDs on BLAKE2s, with Round-0 constant folding for single-block inputs.
2. **Zero-Duplicate Polarity-Tracked Synthesis (`0 NOT`):** Exact symbolic polarity tracking with pigeonhole `FA` pairing eliminates all `NOT` gates and `(XOR, XNOR)` duplication.
3. **Quarter-Round `(a + m)` Parallel Precomputation (`AD = 285` on BLAKE3!):** Inside every half-round of BLAKE3 and BLAKE2s, word `a` finishes 6 AND-levels before `b` (while `c + d` and `ROTR(b ^ c, 7)` execute). Precomputing `a + m` in parallel with `c + d` collapses every 3-operand `a + b + m` addition on the critical path into a single 2-operand Sklansky addition (`6 AD`), cutting BLAKE3 to **`AD = 285` / `GD = 680`** and BLAKE2s to **`AD = 405` / `GD = 968`**.

## References

- **J. O'Connor, J.-P. Aumasson, S. Neves & Z. Wilcox-O'Hearn** (2020), *BLAKE3: One function, fast everywhere*.
- **M.-J. Saarinen & J.-P. Aumasson** (2015), *The BLAKE2 Cryptographic Hash and Message Authentication Code (MAC)*, RFC 7693.
- **I. Rosenbaum** (IACR ePrint 2026/3158); **J. Boyar & R. Peralta** (2005–2013); **J. Sklansky** (1960); **R. P. Brent & H. T. Kung** (1982).

## Reproducibility & Verification

```bash
sha256sum -c SHA256SUMS
python3 verify_blake_circuits.py
```

## License

MIT License. See `LICENSE`.
