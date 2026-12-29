import sys, os, glob, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
import repo_paths as RP
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '03_screening'))
import numpy as np
import analyze_magic_universal as A
res=[]
for f in sorted(glob.glob(os.path.join(RP.data_path('04_experimental', 'cifs'), '*.cif'))):
    try:
        out=A.analyze(f, want_detail=True)
    except Exception as e:
        print(os.path.basename(f),'ERR',repr(e)); continue
    det=out.get('detail',{})
    info=det.get('info',[])
    mols=det.get('mols',[])
    # gather all dimers passing pre-conditions with d/delta, report best ovl regardless
    print(f"{os.path.basename(f):28s} nmol_core={out['nmol_core']} warn={out['geom_warn']} core_n={out['core_n']} has_qualifying_dimer={out['has_qualifying_dimer']} n_qualifying_dimers={out.get('n_qualifying_dimers')} d={out.get('d')} delta={out.get('delta')} ovl={out.get('ovl')} X={out.get('X')} Y={out.get('Y')} la={out.get('la')}")
