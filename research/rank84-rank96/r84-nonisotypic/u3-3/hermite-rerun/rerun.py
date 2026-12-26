#!/usr/bin/env python3
"""Rerun the U3(3) lattice tests (../lattice-tests) with sharper Hermite constants (PLAN 8.51).

Copies ../../reference and ../lattice-tests into a temporary directory, patches gamma_power in reference/verify_odd.py
(and the inline Blichfeldt bound in cubic_theta.py) and reruns quaternion_theta, complete_theta, cubic_theta and
verify_screen, then reports which outputs change.
  mode "ce":  exact gamma_24 = 4 and Cohn-Elkies (arXiv math/0110009, Table 3, printed value + 1e-5) for 9 <= d <= 36.
              Rigorous.
  mode "lp":  additionally the NUMERICAL linear-programming values gamma_40 <= 5.87, gamma_44 <= 6.3348,
              gamma_48 <= 6.7912 (Afkhami-Jeddi-Cohn-Hartman-de Laat-Tajdini 2020 data, not certified by its authors;
              40 interpolated).  Sensitivity test only: an exclusion found here would NOT be a proof.
Usage: python3 rerun.py ce|lp      (about 90 s)
"""
import os, shutil, subprocess, sys, tempfile, filecmp
mode = sys.argv[1]
assert mode in ("ce", "lp")
H = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(H, "..", ".."))           # r84-nonisotypic
tmp = tempfile.mkdtemp()
earlier = os.path.join(tmp, "earlier"); shutil.copytree(ROOT, earlier, symlinks=False)
lt = os.path.join(tmp, "lt"); shutil.copytree(os.path.join(ROOT, "u3-3", "lattice-tests"), lt)
p = os.path.join(earlier, "reference", "verify_odd.py"); s = open(p).read()
old = "def gamma_power(d):\n    small={1:1,2:Fr(4,3),3:2,4:4,5:8,6:Fr(64,3),7:64,8:256}\n    if d in small:return small[d]\n"
assert old in s
new = old + '''    if d==24:return Fr(4)**24
    CE={9:5900,10:5804,11:5932,12:6279,13:6870,14:7750,15:8999,16:10738,17:13150,18:16503,19:21202,20:27855,21:37389,
        22:51231,23:71601,25:148001,26:218614,27:328537,28:502059,29:779782,30:1230390,31:1971397,32:3206222,33:5290924,
        34:8855925,35:15029783,36:25854994}
    if d in CE:
        dl=Fr(CE[d]+1,100000); pi=Fr(314159,100000)
        bl=(2/pi)**d*factorial(d//2+1)**2 if d%2==0 else (2/pi)**d*pi*Fr(prod(range(1,d+3,2)),2**((d+3)//2))**2
        return min(Fr(4)**d*dl*dl,bl)
'''
if mode == "lp":
    new += "    NUM={40:Fr(587,100),44:Fr(63348,10000),48:Fr(67912,10000)}\n    if d in NUM:return NUM[d]**d\n"
open(p, "w").write(s.replace(old, new))
c = open(os.path.join(lt, "cubic_theta.py")).read()
old2 = "    gamma_power=Fraction(200000,314159)**rank*factorial(rank//2+1)**2\n"
assert old2 in c
c = c.replace(old2, "    import verify_odd\n    gamma_power=min(Fraction(200000,314159)**rank*factorial(rank//2+1)**2, Fraction(verify_odd.gamma_power(rank)))\n")
open(os.path.join(lt, "cubic_theta.py"), "w").write(c)
ref = os.path.join(earlier, "reference")
for f in ("*.json",): pass
orig = {f: open(os.path.join(lt, f)).read() for f in ("quaternion-theta.json", "positive-theta.json", "cubic-theta.json", "remaining.json")}
for script, arg in (("quaternion_theta.py", ref), ("complete_theta.py", ref), ("cubic_theta.py", ref), ("verify_screen.py", earlier)):
    out = subprocess.run([sys.executable, "-B", os.path.join(lt, script), arg], capture_output=True, text=True, check=True).stdout
    if script == "verify_screen.py": print(out.strip().splitlines()[-1])
    if script == "cubic_theta.py": print("cubic theta lists:", " | ".join(out.strip().splitlines()))
for f, o in orig.items():
    print("%-22s %s" % (f, "unchanged" if open(os.path.join(lt, f)).read() == o else "CHANGED"))
shutil.rmtree(tmp)
