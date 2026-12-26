from pathlib import Path
import shutil,zipfile
r=Path(__file__).resolve().parent
target=r.parent/'lattice-certificates'
target.mkdir(exist_ok=True)
def copy(f):
    a,b=r/f,target/f
    b.parent.mkdir(exist_ok=True,parents=True)
    shutil.copy(a,b)
for f in (r/'proofs').rglob('*'):
    if f.is_file() and f.suffix in ['.py','.md','.json'] and f.name!='odd19more.json':copy(f.relative_to(r))
for f in ['verify_mix.py','mixdata.py','mixgeom.py','mix17.py','sl17-characters.g','verify_Q.py','verify_real13.py','verify_local7.py','verify_7scalar.py','seven84scalar.cpp','verify_screen84.g','verify_screen84.py','check_u3groups.g','make_u.g','verify24.py','verify_ct3.py','ctconjugates.cpp','verify_odd84.py','verify_two84.py','verify_real17.py','roots17.cpp','verify_proofs.sh','verify_sl17.py','verify_psl17.py','verify_image.py','binary17.py','verify13.py','polar13.cpp','verify_h0.py','verify_e6.py','verify_odd.py']:copy(f)
for f in list((r/'inputs').glob('real17*.json')):copy(f.relative_to(r))
for f in ['mixP.json','mixQ.json','mixendP.json','mixendQ.json','Pnew2.json','Pnew3.json','Pproof3.json','mixed3.json','mixedw.json','Qframes.json','Qvectors.json','real13cases.json','support7.npz','seven84codes.json','short7.txt.gz','screen84.log','screen84.csv','r84g_filter84.txt','r84all.g','ctchecks.json','eta24-0.json','eta24-1.json','P48.json','sl17.json','end17.json','psl17-1.json','psl17q--1.json','h0W.json','h0orbits.out','sub13.json','odd13U.json','odd13-.json','odd13-22.json','odd13-222.json','odd13coarse-3.json','odd13minus.json','odd13layer-3.json','odd13_224_134.json']:copy(Path('inputs')/f)
shutil.copy(r/'verification_base.py',target/'base.py')
(target/'quaternion_frame.py').write_text((r/'quaternion_frame.py').read_text().split('def tinygens(')[0].replace('from verification_base import *','from base import *'))
(target/'e6.py').write_text((r/'e6.py').read_text().split('def primitive_as')[0])
(target/'craig.py').write_text((r/'craig.py').read_text().split('def short')[0].replace('from etype.core import _kron',''))
for f in ['sl17.py','sl17_modules.g','sl17_testmod.py','sl17_local.py','psl17.py','psl17q.py','psl17mod.py','sl43.py']:
    copy(f)
(target/'README.md').write_text((r/'certificates.md').read_text())
(target/'verify_all.sh').write_text('''#!/bin/sh
set -eu
cd "$(dirname "$0")"
bash verify_proofs.sh
for f in verify_screen84.py verify_two84.py verify_odd84.py verify24.py verify_ct3.py verify_local7.py verify_e6.py verify_h0.py verify_sl17.py verify_psl17.py verify_image.py verify13.py verify_odd.py verify_real17.py verify_real13.py verify_mix.py verify_Q.py; do
  python3 "$f"
done
''')
with zipfile.ZipFile(target.with_suffix('.zip'),'w',compression=zipfile.ZIP_DEFLATED,compresslevel=7) as f:
    for path in sorted(target.rglob('*')):
        if path.is_file() and '__pycache__' not in path.parts:f.write(path,path.relative_to(target.parent))
