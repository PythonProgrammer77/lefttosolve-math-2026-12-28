"""Check the simplification of the limiting constant using alternate derivations."""
from flint import arb, ctx
ctx.prec=160
p=arb.pi()
a=(2/p).sqrt()
w=1-3/p
H=2*a*a+a**4
# Integrate first over D, then t. At s=1-2 theta the t variance is
# controlled by T=H-2w*a^2*s^2. Integrand after both Gaussian integrals
# is an exact derivative in s of s*T^(-3/2).
C=a**4/2*(2*p).sqrt()*2*w/(H-2*w*a**2)**arb("1.5")
B=arb(2)**arb("2.5")/p.sqrt()*C
excess=(1-B)/4
assert abs(excess-(5-p)/8)<arb("1e-40")
print("Excess",excess)
