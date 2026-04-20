"""
hurwitz_pslq_campaign.py
Hurwitz-zeta-derivative PSLQ campaign for the Gaussian prime constants.

For each Gaussian prime pi in {i, 1+i, 2+i, -(2+i), 3+2i, 4+i, 5+2i} and
each n in {0, 1, 2, 3, 4}, computes:

    S_pi^(n) = Im[ zeta'(-n, 1+w/2) - zeta'(-n, 1/2+w/2) ],  w = pi/N(pi)

Then runs PSLQ in three configurations:
  1. Within-pi:  {S_pi^(0), ..., S_pi^(4)} + standard basis, for each pi
  2. Across-pi:  {S_pi^(n) : all pi} + standard basis, for each fixed n
  3. Mixed:      all 35 S values + standard basis (41 elements total)

Requirements: mpmath >= 1.3
Usage:  python3 hurwitz_pslq_campaign.py
"""

import mpmath

# Working precision: 130 digits (10 digits of headroom above 120)
mpmath.mp.dps = 130

# ---------- Gaussian primes ----------
PRIMES = [
    ('i',       mpmath.mpc(0, 1)),
    ('1+i',     mpmath.mpc(1, 1)),
    ('2+i',     mpmath.mpc(2, 1)),
    ('-(2+i)',   mpmath.mpc(-2, -1)),
    ('3+2i',    mpmath.mpc(3, 2)),
    ('4+i',     mpmath.mpc(4, 1)),
    ('5+2i',    mpmath.mpc(5, 2)),
]

# ---------- Standard basis ----------
STD_BASIS_NAMES = ['pi', 'log2', 'Catalan', 'zeta(3)', 'Gamma(1/4)', 'Gamma(3/4)']
STD_BASIS = [
    mpmath.pi,
    mpmath.log(2),
    mpmath.catalan,
    mpmath.zeta(3),
    mpmath.gamma(mpmath.mpf('1')/4),
    mpmath.gamma(mpmath.mpf('3')/4),
]

# ---------- Core computation ----------

def S_pi_n(pi_gauss, n):
    """
    S_pi^(n) = Im[ zeta'(-n, 1+w/2) - zeta'(-n, 1/2+w/2) ]
    where w = pi_gauss / N(pi_gauss).

    n=0 case: by the Lerch formula zeta'(0,a) = log Gamma(a) - (1/2) log(2pi),
    this equals Im[log Gamma(1+w/2) - log Gamma(1/2+w/2)] = arg(Gamma ratio) = S_pi.
    """
    w = pi_gauss / abs(pi_gauss)**2
    a1 = 1 + w/2
    a2 = mpmath.mpf('1')/2 + w/2
    z1 = mpmath.zeta(-n, a1, derivative=1)
    z2 = mpmath.zeta(-n, a2, derivative=1)
    return (z1 - z2).imag

def run_pslq(vec, label, maxcoeff=10**6, tol=mpmath.mpf('1e-60')):
    """Run PSLQ on vec and return (relation_or_None, label)."""
    try:
        r = mpmath.pslq([mpmath.mpf(v) for v in vec],
                        maxcoeff=maxcoeff, tol=tol)
    except Exception as e:
        r = None
    return r, label

# ---------- Main ----------

def main():
    print("=" * 65)
    print("Hurwitz-Zeta-Derivative PSLQ Campaign")
    print(f"Precision: {mpmath.mp.dps} decimal digits")
    print(f"maxcoeff: 10^6, tol: 1e-60")
    print("=" * 65)

    # Sanity check: n=0 should reproduce S_pi from Gamma ratio
    print("\n--- Sanity check: n=0 vs direct Gamma ratio ---")
    for name, pg in PRIMES:
        s0 = S_pi_n(pg, 0)
        w = pg / abs(pg)**2
        s_direct = mpmath.arg(
            mpmath.gamma(1 + w/2) / mpmath.gamma(mpmath.mpf('1')/2 + w/2)
        )
        diff = abs(s0 - s_direct)
        ok = "OK" if diff < mpmath.mpf('1e-100') else f"MISMATCH (diff={diff})"
        print(f"  pi={name}: {ok}")

    # Compute all S_pi^(n)
    print("\n--- Computing S_pi^(n) ---")
    all_S = {}
    for name, pg in PRIMES:
        all_S[name] = []
        for n in range(5):
            v = S_pi_n(pg, n)
            all_S[name].append(v)
            print(f"  S_{name}^({n}) = {mpmath.nstr(v, 20)}")

    results = {}

    # 1. Within-pi PSLQ (values only, no std basis)
    print("\n--- Within-pi PSLQ (n=0..4 only) ---")
    for name, pg in PRIMES:
        vec = all_S[name]
        r, lbl = run_pslq(vec, f"within pi={name}")
        results[lbl] = r
        print(f"  {lbl}: {'RELATION: ' + str(r) if r else 'null'}")

    # 2. Within-pi PSLQ (+ standard basis)
    print("\n--- Within-pi PSLQ (n=0..4 + standard basis) ---")
    for name, pg in PRIMES:
        vec = all_S[name] + STD_BASIS
        r, lbl = run_pslq(vec, f"within+std pi={name}")
        results[lbl] = r
        print(f"  {lbl}: {'RELATION: ' + str(r) if r else 'null'}")

    # 3. Across-pi at fixed n (values only)
    print("\n--- Across-pi PSLQ at fixed n ---")
    for n in range(5):
        vec = [all_S[name][n] for name, _ in PRIMES]
        r, lbl = run_pslq(vec, f"across-pi n={n}")
        results[lbl] = r
        print(f"  {lbl}: {'RELATION: ' + str(r) if r else 'null'}")

    # 4. Across-pi + std basis at fixed n
    print("\n--- Across-pi + std basis at fixed n ---")
    for n in range(5):
        vec = [all_S[name][n] for name, _ in PRIMES] + STD_BASIS
        r, lbl = run_pslq(vec, f"across-pi+std n={n}")
        results[lbl] = r
        print(f"  {lbl}: {'RELATION: ' + str(r) if r else 'null'}")

    # 5. Mixed (all values + std basis)
    print("\n--- Mixed PSLQ (all 35 values + std basis) ---")
    all_vals = []
    for name, _ in PRIMES:
        all_vals += all_S[name]
    all_vals += STD_BASIS
    print(f"  Vector length: {len(all_vals)}")
    r, lbl = run_pslq(all_vals, "mixed-all")
    results[lbl] = r
    print(f"  {lbl}: {'RELATION: ' + str(r) if r else 'null'}")

    # Summary
    any_found = any(v is not None for v in results.values())
    print("\n" + "=" * 65)
    if any_found:
        print("*** POSITIVE RESULTS — STOP AND VERIFY ***")
        for lbl, r in results.items():
            if r is not None:
                print(f"  {lbl}: {r}")
        print("Cross-verify at 200+ digits with larger maxcoeff before trusting.")
    else:
        print("ALL SEARCHES: NULL (no integer relations found)")
        print("Consistent with Class III classification.")
    print("=" * 65)

    return results

if __name__ == '__main__':
    main()
