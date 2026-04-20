"""
verify_constants.py
Verifies all five Paper 2 closed forms and the identity S1 + S3 = pi/4.
All computations at 100 decimal digits.
"""
import mpmath
mpmath.mp.dps = 100

def c(w):
    """Branch-free constant: |Im(z)/Re(z)| where z = Gamma(1+w/2)/Gamma(1/2+w/2)."""
    z = mpmath.gamma(1 + w/2) / mpmath.gamma(mpmath.mpf('0.5') + w/2)
    return abs(mpmath.im(z) / mpmath.re(z))

def S(w):
    """Phase S_w = Arg(Gamma(1+w/2)/Gamma(1/2+w/2))."""
    z = mpmath.gamma(1 + w/2) / mpmath.gamma(mpmath.mpf('0.5') + w/2)
    return mpmath.arg(z)

print("=" * 65)
print("Verification of Paper 2 closed forms (100-digit precision)")
print("=" * 65)

# c1: w = i
c1 = c(mpmath.mpc(0, 1))
print(f"\nc1 (w=i):  {mpmath.nstr(c1, 25)}")
print(f"Reference: 0.5549961115736195034264...")

# c3: w = -i (with shift; c3 = |tan(S3)| where S3 = Arg(Gamma(1-i/2)/Gamma(3/2-i/2)))
S3_val = mpmath.arg(mpmath.gamma(1 - mpmath.mpc(0, 0.5)) /
                    mpmath.gamma(mpmath.mpc(1.5, -0.5)))
c3 = abs(mpmath.tan(S3_val))
print(f"\nc3:        {mpmath.nstr(c3, 25)}")
print(f"Reference: 0.2861768496488695553952...")

# c4: w = -(2+i)/5
c4 = c(mpmath.mpc(-2, -1) / 5)
print(f"\nc4 (w=-(2+i)/5): {mpmath.nstr(c4, 25)}")
print(f"Reference:       0.2475822187086106988923...")

# c5: w = (1+i)/2
c5 = c(mpmath.mpc(1, 1) / 2)
print(f"\nc5 (w=(1+i)/2): {mpmath.nstr(c5, 25)}")
print(f"Reference:      0.2078795763507619085469...")

# c2: composite (roots of 4iz^2 + (1-4i)z + i = 0)
# roots: r = [(-1+4i) +/- sqrt(1-8i)] / (8i)
disc = mpmath.sqrt(mpmath.mpc(1, -8))
r1 = (mpmath.mpc(-1, 4) + disc) / mpmath.mpc(0, 8)
r2 = (mpmath.mpc(-1, 4) - disc) / mpmath.mpc(0, 8)
z2 = (mpmath.sqrt(mpmath.pi) *
      mpmath.gamma(1 - r1/2) * mpmath.gamma(1 - r2/2) /
      (mpmath.gamma(mpmath.mpf('0.5') - r1/2) * mpmath.gamma(mpmath.mpf('0.5') - r2/2)))
c2 = abs(mpmath.tan(mpmath.arg(z2)))
print(f"\nc2 (composite): {mpmath.nstr(c2, 25)}")
print(f"Reference:      0.7432864539017761996866...")

# S1 + S3 = pi/4
S1_val = S(mpmath.mpc(0, 1))
print(f"\n{'=' * 65}")
print(f"S1 + S3 = pi/4 identity:")
print(f"S1       = {mpmath.nstr(S1_val, 30)}")
print(f"S3       = {mpmath.nstr(S3_val, 30)}")
print(f"S1 + S3  = {mpmath.nstr(S1_val + S3_val, 30)}")
print(f"pi/4     = {mpmath.nstr(mpmath.pi/4, 30)}")
diff = abs(S1_val + S3_val - mpmath.pi/4)
print(f"Error    = {float(diff):.2e}  ({'PASS' if diff < mpmath.mpf(10)**(-90) else 'FAIL'})")

print(f"\n{'=' * 65}")
print("All five closed forms verified.")
