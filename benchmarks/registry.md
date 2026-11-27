# Benchmark Registry — Hilbert's 16th Problem Explorations

Central registry of exact parameter configurations. All values are stored as
exact rational or decimal-string representations. Never initialize arbitrary-
precision or double-precision computations from binary floating-point
approximations of exact coefficients.

## Format

Each entry records:
- Full polynomial vector field
- Exact parameter values (rational or decimal string)
- Primary publication (author, year, journal, DOI, equation/page)
- Published cycle count
- Known analytical results
- Independently computed results
- Certification status

---

## BENCHMARK YZ-2020-EQ13 — Yu & Zeng 2020, equation (13)

**Vector field** (quadratic, system S from Shi 1980):
```
x' = λ·x − y − 10·x² + (5+δ)·x·y + y²
y' = x + x² + (−25 + 8·ε − 9·δ)·x·y
```

**Exact parameters:**
```
λ = −2 / 10^8   = −0.00000002   (decimal string: "-0.00000002")
ε = −1 / 1000   = −0.001        (decimal string: "-0.001")
δ = −1 / 10     = −0.1          (decimal string: "-0.1")
```

**Hierarchy:** 0 < −λ << −ε << −δ  →  2×10^−8 << 10^−3 << 10^−1 ✓

**Primary publication:**
- Pei Yu & Yanni Zeng, "Visualization of Four Limit Cycles in Near-Integrable
  Quadratic Polynomial Systems", IJBC 30(15), 2050236 (2020).
- DOI: 10.1142/S0218127420502363
- arXiv: 2002.09987
- Equation (13), printed page 2050236-4
- PDF: https://publish.uwo.ca/~pyu/pub/preprints/YZ_IJBC2020.pdf

**Transcription audit (M06.01):**
- Old (WRONG) code used: λ = −1/108, ε = −1/1000, δ = −1/10
- Error 1: numerator should be 2, not 1
- Error 2: denominator should be 10^8, not 108 (PDF text extraction lost the
  superscript: "10^8" was extracted as "108")
- Corrected: λ = −2 / 10^8

**Published cycle count:** 4 limit cycles (3 small around (0,0) + 1 big around (0,1))

**Published cycle data (independent numerical observation, NOT certified):**
| Candidate | Section y (x=0) | Period |
|-----------|-----------------|--------|
| LC1 | 0.0034536346 | 6.282282 |
| LC2 | 0.0058772004 | 6.280360 |
| LC3 | 0.0305712494 | 6.021859 |
| LC4 | 0.0444271421 | 4.678047 |

**Section for small cycles:** x = 0, 0 < y < 1, crossing direction dx/dt < 0

**Independently computed results:** PENDING (M06.02)

**Certification status:** NUMERICALLY REPRODUCED (target), not yet interval certified

---

## BENCHMARK SHI-1980 — Shi Songling 1980 (original existence proof)

**Vector field** (quadratic, same system S):
```
x' = λ·x − y − 10·x² + (5+δ)·x·y + y²
y' = x + x² + (−25 + 8·ε − 9·δ)·x·y
```

**Exact parameters:**
```
λ = −10^−250   (decimal string: "-1e-250")
ε = −10^−52    (decimal string: "-1e-52")
δ = −10^−13    (decimal string: "-1e-13")
```

**Hierarchy:** 0 < −λ << −ε << −δ ✓

**Primary publication:**
- Shi Songling, "A concrete example of the existence of four limit cycles for
  plane quadratic systems", Scientia Sinica 23(2), 153–158 (1980).
- DOI: 10.1360/ya1980-23-2-153

**Published cycle count:** 4 limit cycles (3 small around (0,0) + 1 big around (0,1))

**Known analytical results:** 3 small cycles perturb a third-order fine focus at
the origin; 1 big cycle around (0,1).

**Independently computed results:** NOT computed (radii ~10^−64 or smaller,
unreachable in double precision; requires arbitrary precision)

**Certification status:** BLOCKED for double precision; candidate for arbitrary-
precision backend (M06.05)

**Note:** Galias & Tucker (2022) use λ = −10^−200, NOT −10^−250. Do not
substitute one for the other.

---

## BENCHMARK GALIAS-TUCKER-2022 — Galias & Tucker interval proof

**Vector field:** Same Shi system S.

**Exact parameters:**
```
λ = −10^−200   (decimal string: "-1e-200")
ε = −10^−52    (decimal string: "-1e-52")   (needs verification from paper)
δ = −10^−13    (decimal string: "-1e-13")   (needs verification from paper)
```

**Primary publication:**
- Zbigniew Galias & Warwick Tucker, "The Songling system has exactly four limit
  cycles", Applied Mathematics and Computation 415, 126691 (2022).
- DOI: 10.1016/j.amc.2021.126691
- PDF: https://www.zet.agh.edu.pl/~galias/ps/amc2022.pdf

**Published cycle count:** EXACTLY 4 limit cycles (interval-arithmetic proof)

**Published approximate section coordinates (from paper):**
```
0.042689603882080
6.666660148 × 10^−8
2.247805948 × 10^−21
7.071067812 × 10^−75
```

**Certification status:** INTERVAL CERTIFIED (by Galias & Tucker); reproduction
in progress (M06.06/M06.07)

**Note:** λ = −10^−200, NOT −10^−250. These are different benchmarks.

---

## BENCHMARK CHEN-WANG-1979 — Chen Lan-Sun & Wang Ming-Shu 1979

**Vector field** (quadratic):
```
x' = −δ₂·x − y − 3·x² + (1−δ₁)·x·y + y²
y' = x + (2/9)·x² − 3·x·y
```

**Exact parameters:**
```
0 < δ₂ << δ₁ << 1   (not specified exactly in accessible sources)
```

**Primary publication:**
- Chen Lan-Sun & Wang Ming-Shu, "The relative position, and the number of limit
  cycles of a quadratic differential system", Acta Math. Sinica (1979).

**Published cycle count:** 4 limit cycles

**Independently computed results:** NOT computed (exact δ₁, δ₂ not specified)

**Certification status:** BLOCKED (parameters not exactly specified)

---

## BENCHMARK VDP-1 — Van der Pol (Milestone 1)

**Vector field:**
```
x' = y
y' = μ·(1 − x²)·y − x
```

**Exact parameters:** μ ∈ {0.05, 0.1, 0.5, 1.0, 2.0}

**Primary publication:** Birkhoff (1927); van der Pol (1926)

**Published cycle count:** 1 stable limit cycle

**Independently computed results:** μ=1 → r* = 2.008619860875, T = 6.663286859323,
|P'(r*)| ≈ 8.6×10^−4 (stable)

**Certification status:** NUMERICALLY REPRODUCED (4 tests pass)

---

## BENCHMARK LIÉNARD-HOPF — Liénard system (Milestone 2)

**Vector field:**
```
x' = y − x³/3 + μ·x
y' = −x
```

**Exact parameters:** μ ∈ {−0.5, −0.2, −0.1, −0.05, 0.0, 0.05, 0.1, 0.2, 0.5, 1.0}

**Primary publication:** Liénard (1928); Perko; Guckenheimer & Holmes

**Published cycle count:** 0 for μ ≤ 0, 1 stable for μ > 0 (supercritical Hopf)

**Independently computed results:** amplitude slope = 0.4876 (prediction 0.5)

**Certification status:** NUMERICALLY REPRODUCED (4 tests pass)

---

## Audit trail of transcription errors found

| Benchmark | Field | Old (wrong) value | Correct value | Error type |
|-----------|-------|-------------------|---------------|------------|
| YZ-2020-EQ13 | λ | −1/108 ≈ −9.26×10^−3 | −2/10^8 = −2×10^−8 | numerator + denominator (superscript lost in PDF text extraction) |

**Lesson:** Never trust extracted mathematical PDF text without checking the
rendered equations. Superscripts are silently dropped by pdftotext.
