"""Completability of every non-pure pattern with h cells (see jlad.py step (2)).  usage: compl.py h"""
import sys
sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory"); import _prio; _prio.below_normal()
import jlad
pats = jlad.patterns(); tot = bad = 0
for P in pats:
    fl = jlad.nonpure_fillings(list(P), all_sets=True); b = sum(1 for hh in fl if not jlad.latin_fill_exists(list(P), hh))
    tot += len(fl); bad += b
print(f"h={jlad.h}: patterns {len(pats)}, abstract non-pure fillings {tot}, not Latin-completable {bad}", flush=True)
