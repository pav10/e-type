import sys, json, collections
sys.path.insert(0, 'scripts')
import a4_screen as A
files = sys.argv[1:]
surv = collections.defaultdict(list); tot = collections.Counter()
for fn in files:
    chis, tabs, done = A.parse(fn)
    for ch in chis:
        tot[ch['table']] += 1
        if A.screen(ch) is None: surv[ch['table']].append(ch)
for t in tot: print(t, 'chars', tot[t], 'survive', len(surv[t]))
json.dump({t: [dict(cons=[[c['rep'], c['mult'], c['deg']] for c in ch['cons']]) for ch in v] for t, v in surv.items()}, open('a4surv.json', 'w'))
