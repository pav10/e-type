"""Refine mixed U3(3) and U3(3).2 candidate characters at rank 84."""
import argparse
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
FUSION = (1, 2, 3, 4, 5, 5, 6, 7, 8, 8, 9, 9, 10, 10)


def read_signatures(text):
    assert text.count("@@") == 1 and "Error" not in text
    ret = set(map(tuple, json.JSONDecoder().raw_decode(text.split("@@")[1].lstrip())[0]))
    assert all(i == 0 or 4 * a == 12 + i for i, j, k, a in ret)
    return ret


def signatures(options):
    data = read_signatures((HERE / "normalizer.log").read_text())
    if options.regenerate:
        ct = json.loads(options.ct.read_text())
        head = f"gram:={ct['G']};;\nmat:={ct['aut']};;\n"
        with TemporaryDirectory() as directory:
            script = Path(directory) / "normalizer.g"
            script.write_text(head + (HERE / "normalizer.g").read_text())
            out = subprocess.run(
                [options.regenerate, "-A", "-T", "-q", "-r", "-x", "4096", str(script)],
                text=True, capture_output=True, check=True,
            )
        assert not out.stderr.strip(), out.stderr
        assert data == read_signatures(out.stdout)
        print("GAP normalizer and Coxeter-Todd checks reproduced")
    return data


def mult(row):
    return {a[0]: n for a, n in row["components"]}


def char(row, table):
    m = mult(row)
    return tuple(sum(m.get(ids[0], 0) * chi[j] // tag
                     for ids, tag, chi, brauer in table[5])
                 for j in range(len(table[3])))


def projective7(m, extension):
    if extension:
        return m.get(1,0) <= m.get(13,0) and m.get(2,0) <= m.get(14,0)
    return m.get(1,0) <= m.get(10,0)


def glue8(t):
    if t[1] != -12:
        return True
    assert t[0] == 84
    a = (84 + t[1] + 2 * t[4] + 4 * t[10]) // 8
    b = a - t[10]
    c = (84 + t[1] - 2 * t[4]) // 8
    assert a + b + 2*c == 36 and a + b - 2*c == t[4]
    return max(a, b, c) <= 12


def survive(row, table, extension, sig):
    m = mult(row)
    t = char(row, table)
    r = tuple(t[i-1] for i in FUSION) if extension else t
    assert r[8:10] == (0, 0)
    if not projective7(m, extension):
        return 0
    if not glue8(r):
        return 1
    if not extension:
        assert r[3] in {z[1] for z in sig}
        return 4
    pref = (t[10], t[3], t[12])
    allowed = {z[3] for z in sig if z[:3] == pref}
    if not allowed:
        return 2
    b = table[6]
    assert b[0] == [1, 2, 4, 4, 7, 8, 2, 4, 8]
    def fixed_on_K(q):
        assert sum(v * d[4] for v, d in zip(q, b[4])) == 6
        trace_y = sum(v * (2*d[6]-d[0]) for v,d in zip(q,b[4]))
        assert (trace_y+6)%2 == 0
        return (trace_y+6)//2
    row["quotients"] = [q for q in row["quotients"] if fixed_on_K(q) in allowed]
    return 4 if row["quotients"] else 3


def main():
    assert __debug__
    ap = argparse.ArgumentParser()
    ap.add_argument("screen_dir", type=Path,
                    help="directory containing screen.py and core-tables.log")
    ap.add_argument("--regenerate", metavar="GAP", help="GAP executable")
    ap.add_argument("--ct", type=Path, help="path to inputs/ctchecks.json")
    ap.add_argument("--write", action="store_true", help="replace candidate rows")
    opts = ap.parse_args()
    sig = signatures(opts)
    print("Order-six signatures", len(sig))
    sys.path.insert(0, str(opts.screen_dir.resolve()))
    from screen import parse_groups, screen
    tables = [g for g in parse_groups(opts.screen_dir / "core-tables.log")
              if g[0] in ("U3(3)", "U3(3).2")]
    assert [g[0] for g in tables] == ["U3(3)", "U3(3).2"]
    rows = {}
    base_all = set()
    for e, g in enumerate(tables):
        survivors = screen(g)["survivors"]
        assert len(survivors) == (118,3190)[e]
        rows[g[0]] = out = []
        counts = [0]*5
        for row in survivors:
            stage = survive(row,g,e,sig)
            for i in range(stage+1):
                counts[i] += 1
            if stage == 4:
                out.append(row)
                if not e:
                    base_all.add(char(row,g))
        print(g[0], "remaining at successive stages", counts)
    iso = next(tuple(6*v for v in t) for ids,tag,t,b in tables[0][5] if ids==[6])
    res = [tuple(char(r,tables[1])[i-1] for i in FUSION) for r in out]
    assert set(res) <= base_all | {iso}
    print("Extension rows restricting to six copies of degree 14",res.count(iso))
    print("Distinct mixed restrictions",len(set(res) & base_all))
    file = HERE / "candidates.json"
    if opts.write:
        file.write_text(json.dumps(rows, separators=(",", ":")) + "\n")
    assert json.loads(json.dumps(rows)) == json.loads(file.read_text())
    print("Candidate characters and 42-dimensional factor rows agree")


if __name__ == "__main__":
    main()
