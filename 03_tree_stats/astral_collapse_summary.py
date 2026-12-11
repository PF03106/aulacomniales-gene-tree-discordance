import sys, re
sys.path.insert(0, "/blue/mcdaniel/seyeonkim/w.pablo/tree_stats/scripts")
import treeutil as T
from astral_quartets import read_annotated, group_name
D = "/blue/mcdaniel/seyeonkim/w.pablo/tree_stats/output/astral_collapse"
rows = {}
for thr in (0, 50, 80, 95):
    t, ann = read_annotated(f"{D}/scored_ufb{thr}.tre")
    allt = set(t.leaf_names())
    for n in t.traverse():
        if n.is_leaf() or n.label is None or not str(n.label).startswith("A"):
            continue
        a = ann[int(n.label[1:])]
        tips = frozenset(n.leaf_names())
        key = tips if len(tips) <= len(allt) / 2 else frozenset(allt - tips)
        q = [float(a[k]) for k in ("q1", "q2", "q3")]
        en = sum(float(a[k]) for k in ("f1", "f2", "f3"))
        rows.setdefault(key, {})[thr] = (q, en, group_name(tips, allt))
print("node\tUFBoot<x collapsed: q1/q2/q3 (EN)")
for key, d in sorted(rows.items(), key=lambda kv: -len(kv[0])):
    import collections; name = ",".join(f"{s.split("_")[-1][:4]}{c}" for s, c in sorted(collections.Counter(T.display_species(x) for x in key).items()))
    print(name[:40].ljust(40), "  ".join(f"{thr}: {q[0]:.2f}/{q[1]:.2f}/{q[2]:.2f} ({en:.0f})" for thr, (q, en, _) in sorted(d.items())))
