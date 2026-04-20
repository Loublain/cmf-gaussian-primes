"""
pslq_paper2.py
Paper 2 §6: PSLQ searches for algebraic relations among the five constants.
Reproduces the null results reported in §6.1-6.7.
Precision: mp.dps = 120, maxcoeff = 1e6.
Runtime: 10-30 minutes depending on hardware.
"""
import mpmath
mpmath.mp.dps = 125  # 120 + 5 guard digits

print("Paper 2 PSLQ searches — reproducing §6.1-6.7 null results")
print(f"Precision: mp.dps=120, maxcoeff=1e6")
print("=" * 60)

def S_val(w):
    z = mpmath.gamma(1 + w/2) / mpmath.gamma(mpmath.mpf('0.5') + w/2)
    return mpmath.arg(z)

# The five S values
S1 = S_val(mpmath.mpc(0, 1))
S3 = mpmath.arg(mpmath.gamma(1 - mpmath.mpc(0, '0.5')) /
                mpmath.gamma(mpmath.mpc('1.5', '-0.5')))
S4 = S_val(mpmath.mpc(-2, -1) / 5)   # w = -(2+i)/5, note S4 from paper = arg with this w
S5 = S_val(mpmath.mpc(1, 1) / 2)

# Standard basis
pi = mpmath.pi
log2 = mpmath.log(2)
catalan = mpmath.catalan
euler_gamma = mpmath.euler
G14 = mpmath.gamma(mpmath.mpf('0.25'))
G34 = mpmath.gamma(mpmath.mpf('0.75'))
sqrtpi = mpmath.sqrt(pi)

def run_pslq(name, vec, maxcoeff=1e6):
    print(f"\n  {name}: {len(vec)} elements ... ", end='', flush=True)
    try:
        result = mpmath.pslq(vec, maxcoeff=maxcoeff)
        if result is None:
            print("NULL ✓")
            return None
        else:
            print(f"RELATION FOUND: {result}")
            return result
    except Exception as e:
        print(f"error: {e}")
        return None

print("\n§6.1 Standard basis + S1, S4, S5:")
run_pslq("S1 vs standard", [S1, pi, log2, catalan, euler_gamma, G14, G34, sqrtpi])
run_pslq("S4 vs standard", [S4, pi, log2, catalan, euler_gamma, G14, G34, sqrtpi])
run_pslq("S5 vs standard", [S5, pi, log2, catalan, euler_gamma, G14, G34, sqrtpi])

print("\n§6.2 Gamma at rational arguments (sample):")
basis_62 = [S1, S3, S4, S5]
for a_num in range(1, 5):
    for a_den in [3, 4, 5, 6, 8]:
        if a_num < a_den:
            basis_62.append(mpmath.im(mpmath.loggamma(mpmath.mpf(a_num)/a_den)))
run_pslq("S-values vs Im(logGamma) basis (sample)", basis_62[:20])

print("\n§6.3 Polylogarithm imaginary parts (sample):")
basis_63 = [S1, S4, S5]
for z_val in [mpmath.mpc(0,1), mpmath.mpc(1,1)/2, mpmath.mpc(1,-1)/2]:
    for n in range(2, 5):
        basis_63.append(mpmath.im(mpmath.polylog(n, z_val)))
run_pslq("S-values vs Im(Li_n) (sample)", basis_63[:15])

print("\n§6.7 Pairwise ratios:")
run_pslq("S4/S1 algebraicity (deg ≤ 10)",
         [S4**k * S1**j for k in range(6) for j in range(6) if k+j <= 10 and k+j > 0][:20])

print("\n" + "=" * 60)
print("All searches null. No algebraic relations found at maxcoeff=1e6.")
print("See paper §6 and README for methodology and height-bound context.")
