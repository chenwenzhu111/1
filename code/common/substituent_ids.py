# -*- coding: utf-8 -*-
"""Substituent labels S1-S24 used throughout the archive and in SI Fig. S3.

The cdxml input substituents.cdxml contains 25 fragments. Two of them (fragment 74 and fragment 1632)
are the same canonical structure, so the library uses 24 substituents. Labels are assigned
after deduplication: sorted by class (phenyl, biphenyl, heterocyclic, fused-ring) and then by cdxml
fragment id. The cdxml fragment id is kept in data/01_library/substituent_list_v4.csv
(column cdxml_fragment) for traceability to the cdxml file.

The molecule index (mol_idx 0001-0300) and the row order of index_2700.csv were fixed when
the labels were the cdxml fragment ids ("S<frag>" compared as strings). mol_idx_key() keeps
that order, so mol_idx and every file named by it (CIFs, rankings, screening tables) stay
unchanged after the renumbering.
"""

CLASS_ORDER = ['phenyl', 'biphenyl', 'heterocyclic', 'fused-ring']

# cdxml fragment id -> label, in label order (S1 ... S24; Fig. S3 row by row)
FRAG_ORDER = ['115', '137', '157', '362', '431', '652', '872', '1126',
              '231', '1177',
              '175', '481', '511', '1345', '1381', '1416', '1453',
              '74', '261', '922', '950', '1488', '1544', '1591']

# cdxml fragments that duplicate a kept fragment (fragment id -> kept fragment id)
DUPLICATE_FRAGMENTS = {'1632': '74'}

FRAG_TO_LABEL = {frag: 'S%d' % (i + 1) for i, frag in enumerate(FRAG_ORDER)}
LABEL_TO_FRAG = {v: k for k, v in FRAG_TO_LABEL.items()}


def label(frag):
    """Label (S1-S24) of a cdxml fragment id; duplicates map to the kept fragment."""
    frag = str(frag)
    frag = DUPLICATE_FRAGMENTS.get(frag, frag)
    return FRAG_TO_LABEL[frag]


def mol_idx_key(lbl):
    """Legacy sort key ('S<frag>' as a string) that reproduces the archived molecule order."""
    return 'S' + LABEL_TO_FRAG[lbl]
