"""Route A, A7: the A4 survivors (a4_screen.json.gz, maxes_kill = null) minus the Theorem-Q kills (a5_q5.txt.gz) that have a
linear constituent.  Writes routeA/a7_lin_list.g (LIN := [[id, table, [[irr index, multiplicity], ...]], ...]) via GAP degrees."""
import gzip, json, subprocess, os, ast
R = 'research/rank84-rank96/routeA/'
D = json.load(gzip.open(R + 'a4_screen.json.gz'))
q5 = {int(l.split('|')[1]): l.split('|')[3] for l in gzip.open(R + 'a5_q5.txt.gz', 'rt')}
left = [[i + 1, s['table'], s['cons']] for i, s in enumerate(D['survivors']) if s['maxes_kill'] is None and q5.get(i + 1) != 'false']
tmp = '/tmp/a7_left_all.g'; open(tmp, 'w').write('LEFTALL := ' + json.dumps(left) + ';\n')
g = '''LoadPackage("ctbllib"); Read("%s"); names := []; tabs := []; res := [];
for e in LEFTALL do k := Position(names, e[2]); if k = fail then Add(names, e[2]); Add(tabs, CharacterTable(e[2])); k := Length(names); fi;
  if ForAny(e[3], c -> Irr(tabs[k])[c[1]][1] = 1) then Add(res, e); fi; od;
PrintTo("%sa7_lin_list.g", "LIN := ", res, ";\\n"); Print(Length(LEFTALL), " ", Length(res), "\\n"); QUIT;''' % (tmp, R)
open('/tmp/a7_mk.g', 'w').write(g)
print(subprocess.run(['gap', '-q', '-o', '4g', '/tmp/a7_mk.g'], stdin=subprocess.DEVNULL, capture_output=True, text=True).stdout.strip().split('\n')[-1])
