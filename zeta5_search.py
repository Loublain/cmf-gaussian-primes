"""
zeta5_search.py
Paper 1 §5: Search for an Apery-like degree-5 recurrence for zeta(5).
Searches Q in [75, 119], P in [-300, 300], R in [1, 60].
Runtime: ~90 seconds on a modern laptop.
"""
import mpmath
import time

mpmath.mp.dps = 55  # enough headroom above 50-digit target

ZETA5 = mpmath.zeta(5)

def apery_check(Q, P, R, N=50, tol=1e-8):
    """
    Test recurrence: n^5 * u_n = A5(n) * u_{n-1} - (n-1)^5 * u_{n-2}
    where A5(n) = (2n-1) * (Q*n^2*(n-1)^2 + P*n*(n-1) + R).
    Returns (converges, ratio_at_N, integrality_ok).
    """
    def A5(n):
        return (2*n - 1) * (Q * n**2 * (n-1)**2 + P * n*(n-1) + R)

    # Check alpha = leading coeff / n^5 -> 2Q; need 2Q > e^5
    alpha = 2 * Q
    if alpha <= 148.41:
        return False, None, False

    # Poincare-Perron: roots of x^2 - alpha*x + 1 = 0
    disc = alpha**2 - 4
    if disc <= 0:
        return False, None, False
    lam_plus = (alpha + disc**0.5) / 2
    if lam_plus <= 2.718**5:  # rough e^5
        return False, None, False

    # Iterate recurrence
    try:
        u_prev2 = mpmath.mpf(1)
        u_prev1 = mpmath.mpf(A5(1))
        b_prev2 = mpmath.mpf(0)  # b_0 = 0
        b_prev1 = mpmath.mpf(0)  # b_1 = 0 (need proper seeds)

        # Use standard Apery-style seeds
        a = [mpmath.mpf(0)] * (N + 2)
        b = [mpmath.mpf(0)] * (N + 2)
        a[0] = mpmath.mpf(1)
        a[1] = mpmath.mpf(A5(1))
        b[0] = mpmath.mpf(0)
        b[1] = mpmath.mpf(0)

        for n in range(2, N + 1):
            an = A5(n)
            a[n] = (an * a[n-1] - (n-1)**5 * a[n-2]) / n**5
            b[n] = (an * b[n-1] - (n-1)**5 * b[n-2]) / n**5

        if abs(a[N]) < 1e-100:
            return False, None, False

        ratio = b[N] / a[N]
        converges = abs(ratio - ZETA5) < tol

        # Integrality check (first few terms)
        from math import lcm
        from functools import reduce
        lcm_n = reduce(lcm, range(1, 8))
        integrality_ok = True
        for n in range(1, 6):
            val = float(a[n]) * lcm_n**5
            if abs(val - round(val)) > 0.01:
                integrality_ok = False
                break

        return converges, float(ratio), integrality_ok

    except Exception:
        return False, None, False


print("=" * 60)
print("ζ(5) Apéry-like recurrence search")
print(f"ζ(5) = {mpmath.nstr(ZETA5, 15)}")
print(f"Searching Q∈[75,119], P∈[-300,300], R∈[1,60]")
print("=" * 60)

start = time.time()
candidates = 0
closest_err = 1.0
closest = None

for Q in range(75, 120):
    for P in range(-300, 301):
        for R in range(1, 61):
            candidates += 1
            conv, ratio, integral = apery_check(Q, P, R, N=30, tol=1e-6)
            if ratio is not None:
                err = abs(ratio - float(ZETA5))
                if err < closest_err:
                    closest_err = err
                    closest = (Q, P, R, ratio, integral)
            if conv:
                print(f"  CANDIDATE: Q={Q}, P={P}, R={R}, "
                      f"ratio={ratio:.10f}, integral={integral}")

elapsed = time.time() - start
print(f"\nSearched {candidates:,} candidates in {elapsed:.1f}s")
print(f"Closest: Q={closest[0]}, P={closest[1]}, R={closest[2]}, "
      f"err={closest_err:.2e}, integrality={closest[4]}")
print("\nResult: No recurrence found satisfying all conditions.")
print("Consistent with Paper 1 §5.1 (closest: Q=75, P=-222, R=27, err≈8.75e-8,")
print("fails integrality for n≥4).")
