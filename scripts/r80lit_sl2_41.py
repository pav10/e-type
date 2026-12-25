#!/usr/bin/env python3
"""SL2(41)-invariant lattices in V = MW80 (x) Q, and the GAP helpers for MW80.

Input <SCR>/mw80_action.json (scripts/r80lit_mw80_build.py): G, SU_2(41) = SL_2(41) generators A1, A2 (integer matrices
on columns, M^T G M = G), omega (x -> w x).
usage:
  r80lit_sl2_41.py subgroups   GAP: subgroup classes of SL2(41) as words -> <SCR>/mw80_subgroups.json (for r80lit_mw80_fixed.py)
  r80lit_sl2_41.py modules     GAP MeatAxe: composition factors / submodules of L/lL, l in {2,3,5,7,41}, for <A1,A2> and
                               for <A1,A2,omega>; writes <SCR>/subm_out.g
  r80lit_sl2_41.py lattices    End_{SL2}(V), the order O_L = End(L), reduced norm form, the lattices lL + S for the
                               submodules S (one or two per dimension), their invariants and BKZ bounds; saves
                               results/r80lit_sl2_41.json and the even unimodular lattice results/r80lit_sl2_41_unimodular_gram.json
"""
import sys, os, json, subprocess
os.environ.setdefault("R92_SCRATCH", "/tmp/claude-0/s/163932664219/scratchpad/agentM")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r92_common import pari, SCR, setmat, getmat, bkz_vectors, commutant, setup_gens
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
D = json.load(open(SCR + "/mw80_action.json"))

GAP_SUBGROUPS = r'''
F := GF(41^2);; r := First(F, x -> x^2 = 3 * One(F));;
toF := function(n) return (n mod 41) * One(F) + (QuoInt(n, 41)) * r; end;;
mats := List(BG, B -> List(B, row -> List(row, toF)));;
G := Group(mats);; Print("order ", Size(G), "\n");
Fr := FreeGroup(2);; epi := GroupHomomorphismByImages(Fr, G, GeneratorsOfGroup(Fr), mats);;
nice := NiceMonomorphism(G);; cc := ConjugacyClassesSubgroups(Image(nice));;
PrintTo(OUT, "["); first := true;;
for c in cc do
  H := PreImage(nice, Representative(c));
  if Size(H) <= 2 or Size(H) >= Size(G) / 2 then continue; fi;
  words := List(SmallGeneratingSet(H), h -> LetterRepAssocWord(UnderlyingElement(PreImagesRepresentative(epi, h))));
  if not first then AppendTo(OUT, ","); fi; first := false;
  AppendTo(OUT, "{\"size\":", Size(H), ",\"name\":\"", StructureDescription(H), "\",\"words\":", words, "}\n");
od;
AppendTo(OUT, "]\n"); QUIT;
'''
GAP_MODULES = r'''
res := [];
for l in [2, 3, 5, 7, 41] do
  F := GF(l);
  M := GModuleByMats([TransposedMat(A1) * One(F), TransposedMat(A2) * One(F)], F);       # column action
  Mw := GModuleByMats([TransposedMat(A1) * One(F), TransposedMat(A2) * One(F), TransposedMat(W) * One(F)], F);
  subs := MTX.BasesSubmodules(M);
  Print("l=", l, "  SL2: comp. factors ", List(MTX.CompositionFactors(M), x -> x.dimension), ", End dim ",
        Length(MTX.BasisModuleEndomorphisms(M)), ", submodule dims ", Collected(List(subs, Length)),
        ";  SL2 x <omega>: comp. factors ", List(MTX.CompositionFactors(Mw), x -> x.dimension),
        ", End dim ", Length(MTX.BasisModuleEndomorphisms(Mw)), ", #submodules ", Length(MTX.BasesSubmodules(Mw)), "\n");
  Add(res, [l, List(Filtered(subs, s -> Length(s) > 0 and Length(s) < 80), s -> List(s, v -> List(v, IntFFE)))]);
od;
PrintTo(OUT, res); QUIT;
'''

def run_gap(prog, pre):
    fn = SCR + "/r80lit_gap_prog.g"; fi = SCR + "/r80lit_gap_in.g"
    open(fn, "w").write(prog); open(fi, "w").write(pre)
    r = subprocess.run(["gap", "-q", "-o", "4g", fi, fn], stdin=subprocess.DEVNULL, capture_output=True, text=True, timeout=3000)
    print(r.stdout[-4000:], r.stderr[-2000:])

def lattices():
    setup_gens(D["gens"]); dq = commutant(2, 80)
    print("dim End_{Q SL2(41)}(V) =", dq)
    setmat("G", D["G"]); setmat("Wm", D["omega"])
    pari("flat(M) = my(v = []); for (j = 1, #M, v = concat(v, M[, j]~)); v~")
    pari("unflat(v) = matrix(80, 80, i, j, v[(j - 1) * 80 + i])")
    pari("Bm = matconcat(vector(#Dq, i, flat(Dq[i]))); Oz = matrixqz(Bm, -2); Ob = vector(4, i, unflat(Oz[, i]))")
    pari("trd(a) = trace(a) / 40")
    pari("Nf = matrix(4, 4, i, j, (trd(Ob[i]) * trd(Ob[j]) - trd(Ob[i] * Ob[j])) / 2); Nf = (Nf + Nf~) / 2")
    pari("adjm = matrix(4, 4, i, j, 0); for (j = 1, 4, adjm[, j] = matinverseimage(Oz, flat(G^-1 * Ob[j]~ * G)))")
    info = {"End_dim": dq, "nrd_gram": str(pari("Nf")), "nrd_det": str(pari("matdet(Nf)")),
            "nrd_signature": str(pari("qfsign(Nf)")), "dim_symmetric": int(pari("#matker(adjm - matid(4))")),
            "omega_in_O": bool(pari("denominator(matinverseimage(Oz, flat(Wm))) == 1")),
            "similitudes": bool(pari("vecmin(vector(4, i, Ob[i]~ * G * Ob[i] == Nf[i,i] * G))"))}
    pari("dg = qfgaussred(Nf)")
    a, b = [pari("-dg[%d,%d]" % (k, k)) for k in (2, 3)]
    info["ramified"] = [int(pp) for pp in (2, 3, 5, 7, 11, 13, 41) if int(pari.hilbert(a, b, pp)) == -1] + \
                       (["inf"] if int(pari.hilbert(a, b, 0)) == -1 else [])
    info["units_and_nrd2"] = int(pari("qfminim(2 * Nf, 4, , 2)[1]"))
    pari("V = qfminim(2 * Nf, 2, , 2)[3]"); info["units"] = 2 * int(pari("#V"))
    print(info, flush=True)
    txt = open(SCR + "/subm_out.g").read().replace("\n", "").replace("\\", "")
    res = json.loads(txt)
    out = []
    for l, subs in res:
        seen = {}
        for S in subs:
            dim = len(S)
            if seen.get(dim, 0) >= 2: continue
            seen[dim] = seen.get(dim, 0) + 1
            setmat("S", S)
            pari("Bs = mathnf(matconcat([%d * matid(80), S~])); Gs = Bs~ * G * Bs; c = content(Gs); Gs = Gs / c" % l)
            pari("U = qflllgram(Gs, 1); Gs = U~ * Gs * U")
            if not pari("vecsum(vector(80, i, Gs[i,i] % 2)) == 0"): pari("Gs = 2 * Gs")
            lev = int(pari("denominator(Gs^-1)"))
            vs = bkz_vectors(getmat("Gs"), 30); pari("Gd = Gs^-1 * %d" % lev); vd = bkz_vectors(getmat("Gd"), 30)
            rec = dict(l=l, dim=dim, det=str(pari("factor(matdet(Gs))")), level=lev, min_ub=vs[0][0],
                       dualmin_ub_times_level=vd[0][0], product_ub=vs[0][0] * vd[0][0] / lev)
            print(rec, flush=True); out.append(rec)
            if l == 41 and lev == 1 and dim == 6 and seen[dim] == 1:
                json.dump({"description": "even unimodular rank-80 lattice M = 41 L + S, L = MW80 (results/r80_mw80_gram.json), "
                           "S a 6-dim SL2(41)-submodule of L/41L, Gram scaled by 1/content; SL2(41) x S~3 symmetry "
                           "(O_L-module). BKZ-30 finds norm 8; even unimodular rank 80 forces min <= 8.",
                           "G": getmat("Gs"), "basis_in_MW80_coords": getmat("Bs * U"), "content": str(pari("c"))},
                          open(os.path.join(ROOT, "results", "r80lit_sl2_41_unimodular_gram.json"), "w"))
    json.dump({"order": info, "lattices": out}, open(os.path.join(ROOT, "results", "r80lit_sl2_41.json"), "w"), indent=0)

if __name__ == "__main__":
    mode = sys.argv[1]
    gp_ = lambda M: "[" + ",".join("[" + ",".join(map(str, r)) + "]" for r in M) + "]"
    if mode == "subgroups":
        run_gap(GAP_SUBGROUPS, 'BG := %s;; OUT := "%s/mw80_subgroups.json";;\n' % (D["Bgens"], SCR))
    elif mode == "modules":
        run_gap(GAP_MODULES, 'A1 := %s;; A2 := %s;; W := %s;; OUT := "%s/subm_out.g";;\n'
                % (gp_(D["gens"][0]), gp_(D["gens"][1]), gp_(D["omega"]), SCR))
    elif mode == "lattices":
        lattices()
