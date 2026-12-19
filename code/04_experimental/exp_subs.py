import sys, glob, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
import repo_paths as RP
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '03_screening'))
import numpy as np, analyze_magic_universal as A
from collections import Counter
for f in sorted(glob.glob(os.path.join(RP.data_path('04_experimental', 'cifs'), '*.cif'))):
    try:
        cell,cols,atoms=A.parse_cif(f); mols,M=A.build_molecules(cell,cols,atoms)
    except Exception as e:
        print(os.path.basename(f),'ERR',e); continue
    sizes=Counter(len(m['sym']) for m in mols)
    # pick a molecule with imide N
    desc=[]
    for m in mols:
        ci,imN=A.core_atoms(m)
        if len(imN)!=2: continue
        sym=m['sym']; gid=m['gid']; nb=[[gid[x] for x in l] for l in m['nb']]
        core=set(ci)
        for n in imN:
            for j in nb[n]:
                if j in core: continue
                # substituent atoms reachable from j without passing N
                seen={n,j}; st=[j]
                while st:
                    a=st.pop()
                    for b in nb[a]:
                        if b not in seen: seen.add(b); st.append(b)
                sub=[k for k in seen if k!=n]
                c=Counter(sym[k] for k in sub)
                hj=sum(1 for k in nb[j] if sym[k]=='H')
                arom=[k for k in nb[j] if sym[k]=='C' and k!=n]
                desc.append(''.join(f'{e}{c[e]}' for e in sorted(c))+f'(CH{hj})')
        break
    print(f"{os.path.basename(f):26s} mols={dict(sizes)} subs={desc}")
