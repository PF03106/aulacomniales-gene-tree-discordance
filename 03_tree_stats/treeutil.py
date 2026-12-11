"""Small, dependency-free tree utilities shared by the tree_stats scripts.

- Newick parsing / writing (node labels = branch support, kept on the edge above a node)
- Re-rooting on an outgroup *edge* so support labels stay on the correct branch
  (unlike re-rooting that keeps labels on node objects)
- Clade (tip-set) helpers
- Tip-name parsing and the figure-only relabelling of mislabelled samples
- A matplotlib cladogram renderer (used by cladogram.py, phyparts.py, gcf_scf.py)
"""
import re

# ----------------------------------------------------------------------------------
# Project constants
# ----------------------------------------------------------------------------------
BASE = "/blue/mcdaniel/seyeonkim/w.pablo"
IN_DIR = f"{BASE}/loci2genes/output/meso_aula_probe_flank"
OUT_DIR = f"{BASE}/tree_stats/output"

SPECIES_TREES = {
    "concat": f"{IN_DIR}/species_tree_concat/meso_aula_probe_flank_species_tree.treefile",
    "astral": f"{IN_DIR}/astral_results/gene_level_final_species_tree_astral.tre",
}
GENE_TREES = f"{IN_DIR}/astral_results/all_gene_trees.tre"     # 228 IQ-TREE gene trees (UFBoot labels)
GENE_TREE_DIR = f"{IN_DIR}/iqtree_results"                      # same trees, one *.treefile per gene

# Mesochaete is the outgroup (sister to Aulacomnium)
OUTGROUP_PATTERN = "Mesochaete"

# Samples whose species label is wrong (they are A. palustre). Keep the tip names in all
# tree files; change the species only in figures.
RELABEL = {
    "P087_WF04": "Aulacomnium_palustre",   # labelled acuminatum
    "P088_WA03": "Aulacomnium_palustre",   # labelled androgynum
}

# Fixed categorical order (validated reference palette, slots 1-7). Colour follows species.
SPECIES_ORDER = [
    "Aulacomnium_palustre", "Aulacomnium_acuminatum", "Aulacomnium_turgidum",
    "Aulacomnium_androgynum", "Aulacomnium_heterostichum",
    "Mesochaete_undulata", "Mesochaete_taxiforme",
]
SPECIES_COLORS = dict(zip(SPECIES_ORDER, [
    "#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6"]))
INK = "#0b0b0b"
INK2 = "#52514e"
SURFACE = "#fcfcfb"


# ----------------------------------------------------------------------------------
# Tree structure
# ----------------------------------------------------------------------------------
class Node:
    __slots__ = ("name", "label", "length", "children", "parent")

    def __init__(self, name=None, label=None, length=None):
        self.name = name          # tip name (None for internal nodes)
        self.label = label        # internal node label = support of the edge above this node
        self.length = length      # length of the edge above this node
        self.children = []
        self.parent = None

    def add(self, child):
        child.parent = self
        self.children.append(child)
        return child

    def is_leaf(self):
        return not self.children

    def traverse(self, order="pre"):
        """Iterative traversal ('pre' or 'post')."""
        if order == "pre":
            stack = [self]
            while stack:
                n = stack.pop()
                yield n
                stack.extend(reversed(n.children))
        else:
            stack, out = [self], []
            while stack:
                n = stack.pop()
                out.append(n)
                stack.extend(n.children)
            yield from reversed(out)

    def leaves(self):
        return [n for n in self.traverse() if n.is_leaf()]

    def leaf_names(self):
        return [n.name for n in self.leaves()]


def parse_newick(text):
    """Parse one Newick string. Internal labels are kept as strings in node.label."""
    s = re.sub(r"\[[^\]]*\]", "", text.strip())        # drop [comments]
    if s.endswith(";"):
        s = s[:-1]
    root = cur = Node()
    i, n = 0, len(s)
    while i < n:
        c = s[i]
        if c == "(":
            cur = cur.add(Node())
            i += 1
        elif c == ",":
            cur = cur.parent.add(Node())
            i += 1
        elif c == ")":
            cur = cur.parent
            i = _read_internal(s, i + 1, cur)
        elif c.isspace():
            i += 1
        else:
            i = _read_leaf(s, i, cur)
    return root


_TOKEN = re.compile(r"[^,():;]*")


def _read_length(s, i, node):
    if i < len(s) and s[i] == ":":
        m = _TOKEN.match(s, i + 1)
        try:
            node.length = float(m.group(0))
        except ValueError:
            node.length = None
        i = m.end()
    return i


def _read_internal(s, i, node):
    m = _TOKEN.match(s, i)
    txt = m.group(0).strip().strip("'\"")
    node.label = txt or None
    return _read_length(s, m.end(), node)


def _read_leaf(s, i, node):
    m = _TOKEN.match(s, i)
    txt = m.group(0).strip().strip("'\"")
    node.name = txt or None
    return _read_length(s, m.end(), node)


def read_trees(path):
    """Read all trees in a file (one Newick per ';')."""
    with open(path) as fh:
        text = fh.read()
    return [parse_newick(t + ";") for t in text.split(";") if t.strip()]


def write_newick(node, lengths=True, labels=True):
    def rec(n):
        if n.is_leaf():
            out = n.name or ""
        else:
            out = "(" + ",".join(rec(c) for c in n.children) + ")"
            if labels and n.label is not None and n.parent is not None:
                out += str(n.label)
        if lengths and n.length is not None and n.parent is not None:
            out += f":{n.length:.10g}"
        return out
    return rec(node) + ";"


# ----------------------------------------------------------------------------------
# Rooting (edge-based, keeps branch-support labels on the right branch)
# ----------------------------------------------------------------------------------
def _to_graph(root):
    """Undirected adjacency {node: [(nbr, length, label), ...]}. A degree-2 root is suppressed."""
    adj = {}
    for n in root.traverse():
        adj.setdefault(n, [])
        if n.parent is not None:
            adj[n].append((n.parent, n.length, n.label))
            adj.setdefault(n.parent, []).append((n, n.length, n.label))
    if len(root.children) == 2:                      # rooted input: merge the two root edges
        a, b = root.children
        la = (a.length or 0.0) + (b.length or 0.0)
        if a.length is None and b.length is None:
            la = None
        # the two root edges are one branch; keep whichever has a support label
        lab = a.label if not a.is_leaf() and a.label is not None else b.label if not b.is_leaf() else None
        adj[a] = [e for e in adj[a] if e[0] is not root] + [(b, la, lab)]
        adj[b] = [e for e in adj[b] if e[0] is not root] + [(a, la, lab)]
        del adj[root]
    return adj


def _build(adj, u, came_from, length, label):
    new = Node(name=u.name, label=label, length=length)
    for v, l, lab in adj[u]:
        if v is came_from:
            continue
        new.add(_build(adj, v, u, l, lab))
    if new.children:
        new.name = None
    return new


def root_on(tree, outgroup_tips):
    """Return a new tree rooted on the branch that separates `outgroup_tips` from the
    rest. Returns None if the outgroup (restricted to the tips present) is not a clade
    on the unrooted tree, or no outgroup tip is present."""
    tips = set(tree.leaf_names())
    og = set(outgroup_tips) & tips
    if not og or og == tips:
        return None
    adj = _to_graph(tree)
    # side sets for every directed edge via a DFS from an arbitrary leaf
    start = next(n for n in adj if n.is_leaf())
    below = {}                                       # (child) -> tipset on the child side, rooted at start

    order, parent, stack = [], {start: None}, [start]
    while stack:
        u = stack.pop()
        order.append(u)
        for v, _, _ in adj[u]:
            if v is not parent[u]:
                parent[v] = u
                stack.append(v)
    for u in reversed(order):
        st = {u.name} if (u.is_leaf() and u.name) else set()
        for v, _, _ in adj[u]:
            if v is not parent[u]:
                st |= below[v]
        below[u] = frozenset(st)

    og = frozenset(og)
    for u in order:
        p = parent[u]
        if p is None:
            continue
        side = below[u]
        if side == og or (tips - side) == og:
            l, lab = next((l, lab) for v, l, lab in adj[u] if v is p)
            half = None if l is None else l / 2.0
            root = Node()
            # u-side and p-side subtrees; the branch support goes on the ingroup side
            a = _build(adj, u, p, half, None)
            b = _build(adj, p, u, half, None)
            og_side, in_side = (a, b) if side == og else (b, a)
            if not in_side.is_leaf():
                in_side.label = lab
            root.add(og_side)
            root.add(in_side)
            return root
    return None


def outgroup_of(tree, pattern=OUTGROUP_PATTERN):
    return {t for t in tree.leaf_names() if pattern in t}


# ----------------------------------------------------------------------------------
# Clades and support
# ----------------------------------------------------------------------------------
def clade_sets(root):
    """{node: frozenset(tip names)} for every node (post-order)."""
    cs = {}
    for n in root.traverse("post"):
        cs[n] = frozenset([n.name]) if n.is_leaf() else frozenset().union(*(cs[c] for c in n.children))
    return cs


def support(label, index=-1):
    """Numeric support from a node label. IQ-TREE writes 'SH-aLRT/aBayes/UFBoot';
    index selects the component (-1 = last = UFBoot). Returns None if absent."""
    if label is None:
        return None
    parts = str(label).split("/")
    try:
        return float(parts[index])
    except (ValueError, IndexError):
        return None


def ladderize(root):
    """Smaller clade first; ties broken by tip names so node numbering is reproducible
    for the same topology read from different files."""
    cs = clade_sets(root)
    for n in root.traverse():
        n.children.sort(key=lambda c: (len(cs[c]), min(cs[c])))
    return root


# ----------------------------------------------------------------------------------
# Tip names
# ----------------------------------------------------------------------------------
def parse_tip(tip):
    """'UFG_393202_P087_WG04.Aulacomnium_heterostichum' -> ('P087_WG04', 'Aulacomnium_heterostichum')
       'Aulacomnium_androgynum_genome'                 -> ('genome', 'Aulacomnium_androgynum')"""
    if "." in tip:
        sample, species = tip.split(".", 1)
        m = re.search(r"(P\d+_W[A-Z]\d+)$", sample)
        return (m.group(1) if m else sample), species
    if tip.endswith("_genome"):
        return "genome", tip[: -len("_genome")]
    return tip, tip


def display_species(tip):
    """Species used in figures (mislabelled samples corrected)."""
    sample, species = parse_tip(tip)
    return RELABEL.get(sample, species)


def display_label(tip):
    sample, species = parse_tip(tip)
    sp = RELABEL.get(sample, species)
    genus, epi = (sp.split("_", 1) + [""])[:2]
    star = "*" if sample in RELABEL else ""
    return f"{genus[0]}. {epi}", f"{sample}{star}"


# ----------------------------------------------------------------------------------
# Cladogram renderer (matplotlib)
# ----------------------------------------------------------------------------------
def tip_text(ax, x, y, tip, fontsize=8):
    """Italic species + sample ID as two plain text objects (stay editable in SVG)."""
    sp_txt, sample = display_label(tip)
    t = ax.text(x, y, sp_txt, fontsize=fontsize, style="italic", va="center", ha="left", color=INK)
    ax.annotate(sample, xy=(1, 0.5), xycoords=t, xytext=(fontsize * 0.5, 0), textcoords="offset points",
                fontsize=fontsize, va="center", ha="left", color=INK)


def layout_cladogram(root):
    """Tips aligned on the right; x = (max depth) - (edges to deepest tip) (cladogram style)."""
    leaves = root.leaves()
    y = {lf: i for i, lf in enumerate(reversed(leaves))}   # first leaf at top
    height = {}
    for n in root.traverse("post"):
        height[n] = 0 if n.is_leaf() else 1 + max(height[c] for c in n.children)
        if not n.is_leaf():
            ys = [y[c] for c in n.children]
            y[n] = (min(ys) + max(ys)) / 2.0
    H = height[root]
    x = {n: H - height[n] for n in height}
    return x, y, H


def draw_cladogram(ax, root, node_text=None, node_pies=None, pie_colors=None,
                   highlight=None, pie_size=14, title=None, text_fontsize=6.5,
                   tip_fontsize=8, tip_space=6.0, subtitle=None):
    """Draw a rooted cladogram.

    node_text  : {node: str}            text placed above-left of the node
    node_pies  : {node: [values...]}    small pie at the node (values in pie_colors order)
    highlight  : {node: colour}         colour the branch *above* the node
    """
    import matplotlib.patches as mpatches
    from matplotlib.offsetbox import AnnotationBbox, DrawingArea

    node_text = node_text or {}
    node_pies = node_pies or {}
    highlight = highlight or {}
    x, y, H = layout_cladogram(root)
    lw = 1.2

    for n in root.traverse():
        if n.parent is not None:                              # horizontal branch
            col = highlight.get(n, INK)
            ax.plot([x[n.parent], x[n]], [y[n], y[n]], color=col, lw=lw if col == INK else 2.2,
                    solid_capstyle="butt", zorder=1)
        if n.children:                                        # vertical connector
            ys = [y[c] for c in n.children]
            ax.plot([x[n], x[n]], [min(ys), max(ys)], color=INK, lw=lw, zorder=1)

    for lf in root.leaves():
        sp = display_species(lf.name)
        ax.scatter([x[lf]], [y[lf]], s=28, color=SPECIES_COLORS.get(sp, INK2),
                   edgecolors=SURFACE, linewidths=1.0, zorder=3)
        tip_text(ax, x[lf] + 0.3, y[lf], lf.name, tip_fontsize)

    for n, txt in node_text.items():
        if txt:
            off = (pie_size / 2.0 + 1.5) if n in node_pies else 2.0
            # upper child -> text above its branch, lower child -> below (avoids the parent's connector)
            up = n.parent is None or y[n] >= y[n.parent]
            ax.annotate(txt, (x[n], y[n]), xytext=(-off, off if up else -off), textcoords="offset points",
                        fontsize=text_fontsize, ha="right", va="bottom" if up else "top",
                        color=INK2, zorder=4)

    for n, vals in node_pies.items():
        tot = float(sum(vals))
        if tot <= 0:
            continue
        r = pie_size / 2.0
        da = DrawingArea(pie_size, pie_size, 0, 0)
        start = 90.0
        for v, col in zip(vals, pie_colors):
            if v <= 0:
                continue
            ang = 360.0 * v / tot
            da.add_artist(mpatches.Wedge((r, r), r, start - ang, start, facecolor=col,
                                         edgecolor=SURFACE, linewidth=0.6))
            start -= ang
        ab = AnnotationBbox(da, (x[n], y[n]), frameon=False, pad=0, zorder=5,
                            box_alignment=(0.5, 0.5))
        ax.add_artist(ab)

    nt = len(root.leaves())
    ax.set_xlim(-0.6, H + tip_space)
    ax.set_ylim(-1.0, nt)
    ax.axis("off")
    if title:
        ax.set_title(title, loc="left", fontsize=10, color=INK, pad=16)
    if subtitle:
        ax.text(0, 1.0, subtitle, transform=ax.transAxes, fontsize=6.5, color=INK2, va="bottom")
    return x, y


def save(fig, prefix, tight=True):
    """Save a figure as SVG (text stays editable). Extra formats via the environment,
    e.g. TREE_STATS_FORMATS=svg,png. tight=False keeps the exact canvas (for panels that
    must line up when placed side by side)."""
    import os
    import matplotlib
    matplotlib.rcParams["svg.fonttype"] = "none"
    kw = {"bbox_inches": "tight", "pad_inches": 0.15} if tight else {}
    for ext in os.environ.get("TREE_STATS_FORMATS", "svg").split(","):
        fig.savefig(f"{prefix}.{ext.strip()}", dpi=300, facecolor=SURFACE, **kw)


def prune(root, keep):
    """Copy of the tree restricted to tip names in `keep` (degree-2 nodes suppressed,
    branch lengths summed, the lower node's support label kept). None if < 2 tips remain."""
    keep = set(keep)

    def rec(n):
        if n.is_leaf():
            return Node(name=n.name, length=n.length) if n.name in keep else None
        kids = [k for k in (rec(c) for c in n.children) if k is not None]
        if not kids:
            return None
        if len(kids) == 1:
            k = kids[0]
            if k.length is not None or n.length is not None:
                k.length = (k.length or 0.0) + (n.length or 0.0)
            return k
        new = Node(label=n.label, length=n.length)
        for k in kids:
            new.add(k)
        return new

    r = rec(root)
    if r is None or r.is_leaf():
        return None
    r.parent, r.length = None, None
    return r


def bottom_legends(fig, ax, groups):
    """Place legends in a row under the tree. groups = [(title, handles, italic), ...]"""
    n = len(groups)
    for k, (title, handles, italic) in enumerate(groups):
        leg = ax.legend(handles=handles, title=title, loc="upper left", frameon=False,
                        bbox_to_anchor=(k / n, -0.01), fontsize=7, title_fontsize=7.5,
                        prop={"style": "italic", "size": 7} if italic else {"size": 7},
                        ncol=1, alignment="left")
        ax.add_artist(leg)
        leg.set_clip_on(False)        # add_artist clips to the axes; legends sit below it


def species_legend_handles():
    from matplotlib.lines import Line2D
    return [Line2D([], [], marker="o", ls="", markersize=6, markerfacecolor=c,
                   markeredgecolor=SURFACE, label=sp.replace("_", " "))
            for sp, c in SPECIES_COLORS.items()]


MISLABEL_NOTE = ("* P087_WF04 (field label A. acuminatum) and P088_WA03 (A. androgynum) "
                 "are shown as A. palustre; tip names in the tree files are unchanged.")
