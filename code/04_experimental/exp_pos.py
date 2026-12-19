import sys, glob, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
import repo_paths as RP
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '03_screening'))
import numpy as np, analyze_magic_universal as A
A.COV['I']=1.39
import networkx as nx
for f in sorted(glob.glob(os.path.join(RP.data_path('04_experimental', 'cifs'), '*.cif'))):
    b=os.path.basename(f)
    if b in ('46_68_810.cif','4PFP-Py.cif'): continue
    cell,cols,atoms=A.parse_cif(f); mols,M=A.build_molecules(cell,cols,atoms)
    m=max(mols,key=lambda m:len(m['sym']))
    sym=m['sym']; gid=m['gid']; nb=[[gid[x] for x in l] for l in m['nb']]
    G=nx.Graph(); G.add_nodes_from(range(len(sym)))
    for i,l in enumerate(nb):
        for j in l: G.add_edge(i,j)
    ci,imN=A.core_atoms(m); core=set(ci)
    out=[]
    for n in imN:
        ch2=[j for j in nb[n] if j not in core][0]
        ipso=[k for k in nb[ch2] if sym[k]=='C' and k!=n][0]
        # ring atoms: carbons in cycles containing ipso
        cyc=[c for c in nx.cycle_basis(G.subgraph([k for k in range(len(sym)) if sym[k]!='H'])) if ipso in c]
        ringset=set().union(*map(set,cyc)) if cyc else set()
        # substituents on ring (non-H, non-ring, not ch2)
        subs=[]
        for r in ringset:
            for k in nb[r]:
                if k not in ringset and sym[k]!='H' and k!=ch2:
                    dist=nx.shortest_path_length(G.subgraph(ringset),ipso,r)
                    subs.append((sym[k],dist))
        nring=len(cyc)
        # fused: ring fusion atoms adjacent to ipso?
        fus=[r for r in ringset if sum(1 for k in nb[r] if k in ringset)==3]
        dfus=min([nx.shortest_path_length(G.subgraph(ringset),ipso,r) for r in fus]) if fus else None
        out.append((nring,sorted(subs),dfus))
    print(f'{b:24s}', out)
