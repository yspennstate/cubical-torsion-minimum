"""Reproduce the finite certificate using only Python 3.10+."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import sys

root=Path(__file__).resolve().parent


def need(ok,label):
    if not ok:
        raise ValueError(label)


def load(n):
    return json.loads((root/n).read_bytes())


def replay(program,target):
    a=subprocess.run([sys.executable,'-I','-B',str(root/program)],cwd=root,
                     check=True,capture_output=True)
    need(json.loads(a.stdout)==load(target), 'regeneration failed for '+target)
    print("Reproduced",target,flush=True)


def main():
    args=argparse.ArgumentParser()
    args.add_argument('--full',action='store_true',help='also run all four exhaustive searches')
    opt=args.parse_args()
    hashes=(root/'SHA256SUMS').read_text(encoding='ascii').splitlines()
    names=set()
    for line in hashes:
        digest,name=line.split('  ')
        need(re.fullmatch(r'[A-Za-z0-9_.-]+',name) and name not in names,'bad manifest')
        names.add(name)
        need(sha256((root/name).read_bytes()).hexdigest()==digest,'digest mismatch for '+name)
    need(set(['verify.py','verify_surface.py','orbit.py','enumerate_box.py','residual_box.py',
              'faces24.json','faces28.json','independent24.json','box_result.json',
              'result24.json','residual_result.json','cubical-torsion.tex','cubical-torsion.pdf'])<=names,
         'incomplete manifest')
    print("Matched",len(names),"SHA-256 digests.",flush=True)
    text=(root/'cubical-torsion.tex').read_text(encoding='utf-8')
    table=[]
    for line in text.splitlines():
        if re.match(r'^[0-3]{2} & \\texttt',line):
            pair=list(map(int,line[:2]))
            for corner in re.findall(r'\\texttt\{([0-2]{4})\}',line):
                table.append([list(map(int,corner)),pair])
    need(sorted(table)==sorted(load('faces24.json')),'square table does not match')
    need(re.findall(r'\b[0-2]{4}/[0-3]{2}\b',text)==
         '0001/23 0001/03 1001/23 1001/12 0011/01 0011/13 0001/23'.split(),
         'printed closed walk')
    replay('verify_surface.py','result24.json')
    subprocess.run([sys.executable,'-I','-B',str(root/'orbit.py')],cwd=root,check=True)
    box=load('box_result.json')
    need(box['checked_by_size']==dict(zip('6 10 12 14 16 18 20 22 24'.split(),
         [28,118,420,568,2716,6588,15809,41772,93518])), 'small box counts')
    need(sum(box['checked_by_size'].values())==161537,'number of exact ranks')
    need((box['dimension'],box['cycles'],box['minimum_even_torsion_support_in_box'],
          box['number_of_minimizers'])==(24,16777215,24,64),'small box summary')
    second=load('residual_result.json')
    need(second['curves']==78 and second['counts']=={'assembled':26264}
         and second['total']==0,'remaining box summary')
    eq=load('equality_result.json')
    need([u['side'] for u in eq]==[[1,1,1,3],[1,1,2,3],[1,2,2,3],[1,1,3,3],[1,2,2,2],[2,2,2,2]],'equality boxes')
    need([u['assembled'] for u in eq]==[640,1472,3360,2320,218920,330544],'equality areas')
    need([u['pass_cuts'] for u in eq]==[640,0,0,0,8080,12800],'equality cuts')
    need(all(u['rationally_independent']==0 for u in eq),'equality survivors')
    odd=load('odd_result.json')
    need([u['side'] for u in odd]==[[1,1,1,1],[1,1,1,2],[1,1,2,2],[1,2,2,2]],'odd boxes')
    need([u['counts']['assembled'] for u in odd]==[1439,30090,124180,295165],'odd assemblies')
    need([u['counts']['passes'] for u in odd]==[1379,29817,18532,4040],'odd cuts')
    need(all(u['counts'].get('binary_independent',0)==0 and not u['examples'] for u in odd),'odd survivors')
    need('4101/25' in text and '101041711' in text and 'BRAG' in text,'program statement')
    need('Declaration of competing interest' in text and 'Declaration of generative AI' in text,'disclosures')
    if opt.full:
        replay('enumerate_box.py','box_result.json')
        replay('residual_box.py','residual_result.json')
        replay('equality.py','equality_result.json')
        replay('odd.py','odd_result.json')
    else:
        print("Stored results checked. Run with --full to recompute all four enumerations.")


if __name__=='__main__':
    main()
