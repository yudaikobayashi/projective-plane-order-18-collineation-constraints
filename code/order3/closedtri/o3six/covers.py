"""Enumerate, up to isotopy (row/col/symbol perms) + conjugacy, the order-6 Latin squares
having a 3-fold transversal cover, and all such covers (as multisets of 18 transversals)."""
import sys, itertools, pickle
sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory"); import _prio; _prio.below_normal()
from ortools.sat.python import cp_model
g = 6; lam = 3
exec(open("tcover.py").read().split("cnt = feas")[0].split("g = int")[0])  # imports only
from tcover import reduced, transversals  # noqa
