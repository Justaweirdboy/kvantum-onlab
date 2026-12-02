"""terv_q2_v2.md 5. pont: az A job pubjainak lövésszáma a meglévő qpy-ken (merged 1024 -> 3072, explicit 1536 -> 3072, explicit_delay 1536 -> 4096 lövés/példány).
A build_q2.py változatlan (a v1 manifestet állítja elő); ez a szkript csak a pubok lövésszámát és az összegeket írja át. A qpy-fájlok és a circuits mezők nem változnak."""
import json, os, sys; sys.dont_write_bytecode=True
HERE=os.path.dirname(os.path.abspath(__file__)); p=os.path.join(HERE,'circuits_manifest.json')
man=json.load(open(p)); NEW={'merged':3072,'explicit':3072,'explicit_delay':4096}
for pub in man['jobs']['A']['pubs']:
    if pub['arm'] in NEW: pub['shots']=NEW[pub['arm']]//4
for k,j in man['jobs'].items(): j['n_pubs']=len(j['pubs']); j['total_shots']=sum(x['shots'] for x in j['pubs'])
man['total_shots']=sum(j['total_shots'] for j in man['jobs'].values()); man['reshot']='terv_q2_v2.md 5. pont (lövésszám a meglévő qpy-ken)'
open(p,'w',encoding='utf-8',newline='\n').write(json.dumps(man,sort_keys=True,indent=1)+'\n')
print({k:j['total_shots'] for k,j in man['jobs'].items()},man['total_shots'])
