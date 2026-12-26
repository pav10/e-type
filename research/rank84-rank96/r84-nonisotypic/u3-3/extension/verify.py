"""Replay ordinary and mod-3 restriction on the saved U3(3).2 screen."""
import argparse
import json
from collections import Counter
from pathlib import Path

parser=argparse.ArgumentParser()
parser.add_argument("earlier",type=Path)
parser.add_argument("lattice_tests",type=Path)
args=parser.parse_args()
root=Path(__file__).resolve().parent

def load(path):
    return json.loads(path.read_text())

tables=(root/"tables.log").read_text().splitlines()
assert [line.split()[0] for line in tables]==["FUSIONS","CHAR","BRAUER"]
fusion,ordinary,brauer=(json.loads(line.split(" ",1)[1]) for line in tables)
assert len(fusion)==1 and len(ordinary)==16 and len(brauer)==9

import sys
sys.path.insert(0,str((args.earlier/"baseline").resolve()))
from screen import parse_groups

base,extension=[g for g in parse_groups(args.earlier/"baseline/core-tables.log")
                if g[0] in ("U3(3)","U3(3).2")]
source=load(args.earlier/"u3-3/final-candidates.json")
survivors=load(args.lattice_tests/"remaining.json")
negative=load(args.lattice_tests/"quaternion-theta.json")
positive=load(args.lattice_tests/"positive-theta.json")
assert len(source[base[0]])==48 and len(survivors)==22 and len(source[extension[0]])==231

def multiplicities(row,dimension):
    out=[0]*dimension
    for labels,mult in row["components"]:
        for i in labels:
            out[i-1]=mult
    return tuple(out)

def restrict(v,matrix):
    return tuple(sum(a*b for a,b in zip(v,col)) for col in zip(*matrix))

by_key={multiplicities(row,14):row for row in source[base[0]]}
retained={multiplicities(row,14) for row in survivors}
iso=tuple(6 if i==5 else 0 for i in range(14))
base_indices={multiplicities(row,14):i for i,row in enumerate(source[base[0]])}
out={"excluded_by_restriction":[],"mixed":[],"isotypic":[]}
simple_negative=[r[0]-r[1] for r in base[6][4]]

def allowed_exponents(row):
    row_mult={labels[0]:mult for labels,mult in row["components"]}
    t=[sum(chi[j]*row_mult.get(ids[0],0)//tag for ids,tag,chi,_ in base[5])
       for j in (1,4,10)]
    t2,t4,t8=t
    rb=(84-t2)//2
    ra=84-rb
    first=(84+t2+2*t4+4*t8)//8
    second=first-t8
    third=(84+t2-2*t4)//8
    generators=rb//4
    cap=min(first,generators)+min(second,generators)+2*min(third,generators)
    exponents={}
    for a in range(rb+1):
        a_pos=min(42-a,ra-42+a)
        def positive_pass(s):
            if ra==36:
                return a==24 and s==36
            return any(row[1]==s for row in positive.get(f"{ra}:{a_pos}",[]))
        sizes=[s for a_neg,s,_ in negative[str(rb)] if a_neg==min(a,rb-a)
               and s<=cap and positive_pass(s)]
        if sizes:
            exponents[a]=sizes
    return exponents

original=passed=0
hist=Counter()
for index,row in enumerate(source[extension[0]]):
    restricted=restrict(multiplicities(row,16),ordinary)
    info={"index":index,"components":row["components"],
          "base_index":base_indices.get(restricted)}
    if restricted==iso:
        out["isotypic"].append(info)
        continue
    assert restricted in by_key
    if restricted not in retained:
        out["excluded_by_restriction"].append(info)
        continue
    exponents=allowed_exponents(by_key[restricted])
    info["quotients"]=[]
    for q in row["quotients"]:
        rq=restrict(q,brauer)
        assert list(rq) in by_key[restricted]["quotients"]
        a=sum(d*m for d,m in zip(simple_negative,rq))
        original+=1
        if a in exponents:
            passed+=1
            info["quotients"].append({"extension":q,"base":rq,
                                     "negative_3_exponent":a,"gluing_exponents":exponents[a]})
    if info["quotients"]:
        hist[len(info["quotients"])]+=1
    out["mixed"].append(info)
assert [len(v) for v in out.values()]==[195,31,5]
print("Excluded by ordinary restriction:",len(out["excluded_by_restriction"]))
print("Mixed-over-base extension rows:",len(out["mixed"]))
print("Distinct mixed base restrictions:",len({r["base_index"] for r in out["mixed"]}))
print("Isotypic-over-base extension rows:",len(out["isotypic"]))
print("Mod-3 radical vectors on the 31 mixed-over-base rows:",original,"->",passed)
print("Mixed rows with a compatible mod-3 vector:",sum(hist.values()))
print("Histogram of positive compatible-vector counts:",dict(sorted(hist.items())))
(root/"restriction-results.json").write_text(json.dumps(out,indent=2)+"\n")
