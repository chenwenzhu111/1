import sys, glob, os, csv
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
import repo_paths as RP
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '03_screening'))
import numpy as np, analyze_magic_universal as A
A.COV['I']=1.39; A.COV['Br']=1.20; A.COV['Cl']=1.02
SKIP={'46_68_810.cif','4PFP-Py.cif','pbi_2NAP_β.cif'}
out=[]
for f in sorted(glob.glob(os.path.join(RP.data_path('04_experimental', 'cifs'), '*.cif'))):
    b=os.path.basename(f)
    if b in SKIP: continue
    o=A.analyze(f,want_detail=True); det=o['detail']; info=det['info']; M=det['M']
    shifts=[np.array([x,y,z]) for x in (-1,0,1) for y in (-1,0,1) for z in (-1,0,1)]
    best=[]
    for i in range(len(info)):
        for j in range(len(info)):
            for s in shifts:
                if i==j and not s.any(): continue
                dc=(info[j]['c']+s@M)-info[i]['c']
                if np.linalg.norm(dc)>18: continue
                mm=A.pair_metrics(info[i],info[j],dc)
                if mm['pn']<10 and mm['la']<10 and 3.0<=mm['perp']<=3.9 and mm['L']<9:
                    ovl,_,_=A.overlap_ratio(info[i],info[j],s,M)
                    best.append((mm['L'],mm['perp'],mm['delta'],ovl,mm['X'],mm['Y'],mm['flat_rms'],mm['flat_max'],mm['pn'],mm['la']))
    best=sorted(set(tuple(round(v,3) for v in r) for r in best))
    print(f'== {b}: has_qualifying_dimer={o["has_qualifying_dimer"]} n_qualifying_dimers={o["n_qualifying_dimers"]}')
    for r in best: print('   L=%.2f d=%.3f delta=%.2f ovl=%.3f X=%.2f Y=%.2f rms=%.3f max=%.3f pn=%.1f la=%.1f'%r)
    for r in best: out.append([b]+list(r))
with open(os.path.join(RP.out_dir('04_experimental'), 'exp_dimers.csv'), 'w', newline='', encoding='utf-8') as fo:
    w=csv.writer(fo); w.writerow(['cif','L','d','delta','ovl','X','Y','flat_rms','flat_max','pn','la']); w.writerows(out)
