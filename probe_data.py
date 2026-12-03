# -*- coding: utf-8 -*-
"""Quick look at Tox21: which task gives a usable class balance."""
import molgeom as M

csv = M.download_tox21("data")
df = M.load_tox21(csv)
print("rows:", len(df))
print("columns:", list(df.columns))
print()
print("%-16s %7s %7s %7s %7s" % ("task", "labeled", "pos", "neg", "pos%"))
for t in M.TOX21_TASKS:
    s = df[t].dropna()
    pos = int((s == 1).sum())
    neg = int((s == 0).sum())
    print("%-16s %7d %7d %7d %6.1f%%" % (t, len(s), pos, neg, 100.0 * pos / max(len(s), 1)))
