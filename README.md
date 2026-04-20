# CMF Gaussian Primes — Computational Supplement

Computational supplement for:

1. **An Investigation of an Alternate Base for a Conservative Matrix Field and an Example of a Search for a Representation of ζ(5)**  
2. **On the Tangent of the Argument: Closed Forms for Constants Arising from Anticommutative Pauli CMF Matrix Products**  
3. **A Family of Mathematical Constants Indexed by Gaussian Primes**  

Author: Louis Blaine (louisblaine45@gmail.com)  
Preprints: March 2026

---

## Contents

| File | Description |
|---|---|
| `hurwitz_pslq_campaign.py` | Full Hurwitz-zeta-derivative PSLQ campaign (Paper 3 §6.5) |
| `zeta5_search.py` | ζ(5) recurrence search (Paper 1 §5) |
| `verify_constants.py` | Verify all five Paper 2 constants + S₁+S₃=π/4 |
| `verify_gaussian_primes.py` | Verify Paper 3 Table 1 constants + branch stability |
| `pslq_paper2.py` | Paper 2 PSLQ searches (§6.1–6.7) |

---

## Requirements

```
pip install mpmath
```

Python 3.8+ required. All scripts use `mpmath` for arbitrary-precision arithmetic. No other dependencies.

---

## Reproducing key results

### Paper 3 §6.5 — Hurwitz-zeta-derivative PSLQ (all 20 null)
```bash
python hurwitz_pslq_campaign.py
```
Runtime: ~5–15 minutes depending on hardware. All 20 configurations return null at `maxcoeff=1e6`, `mp.dps=120`.

### Paper 2 §4 — S₁ + S₃ = π/4
```bash
python verify_constants.py
```
Verifies all five closed forms and the π/4 identity to 100 digits.

### Paper 3 Table 1 — Gaussian prime constants
```bash
python verify_gaussian_primes.py
```
Computes all 12 constants to 18 significant figures and verifies Re(z) > 0 (branch stability) for all primes of norm ≤ 41.

### Paper 1 §5 — ζ(5) search
```bash
python zeta5_search.py
```
Searches Q ∈ [75, 119], P ∈ [−300, 300], R ∈ [1, 60]. Runtime: ~90 seconds.

---

## PSLQ methodology (Papers 2 & 3)

All PSLQ searches used:
- **Software**: mpmath Bailey–Broadhurst `pslq` implementation
- **Precision**: `mp.dps = 120` (120 decimal digits working precision + 20-digit guard)
- **Coefficient bound**: `maxcoeff = 1e6`
- **Basis sets**: see individual scripts for exact configurations

A null result at `maxcoeff=1e6` rules out integer relations with coefficient height below 10⁶. By the Ferguson–Forcade theory, the actual relation height (if one exists) exceeds 10⁶.

---

## Licence

MIT — see `LICENSE`.
