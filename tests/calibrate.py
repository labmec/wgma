# calibrate.py: run from build/tests after running ctest
import csv, glob, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from reference_values import rect_wg_neff, fiber_he11, slab_reflectance

def neffs(f):
    with open(f) as fh:
        r = list(csv.DictReader(fh))
    return sorted((complex(float(x["neff_re"]), float(x["neff_im"])) for x in r),
                  key=lambda z: -z.real)

def cplx(s):
    return complex(s.replace("j", "j").replace("+-", "-"))

ref = [n for n, _ in rect_wg_neff(2.0, 1.3, 1.0, 7)]
for f in sorted(glob.glob("res_test/rect_wg_nt*_neff.csv")):
    v = neffs(f)
    print(f, "max |err| =", max(abs(a - b) for a, b in zip(v, ref)))

he11 = fiber_he11(8, 1.4457, 1.4378, 1.55)
v = neffs("res_test/stepfiber_neff.csv")
print("stepfiber max |err| =", max(abs(z - he11) for z in v[:2]))

for f in sorted(glob.glob("res_test/slab_*_reflection.csv")):
    for row in csv.reader(open(f)):
        wl, s11, s21 = float(row[0]), cplx(row[1]), cplx(row[2])
        R, T = abs(s11)**2, abs(s21)**2
        print(f, wl, "|R-Rref| =", abs(R - slab_reflectance(1, 2, 1.5, 0.2, wl)),
              "|R+T-1| =", abs(R + T - 1))