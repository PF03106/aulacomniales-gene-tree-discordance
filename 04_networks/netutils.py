"""
Small helpers for PhyloNet (extended Newick) networks, shared by
collect_candidates.py and rescore_summary.py. No external dependencies.
"""

import re

_TOKEN = re.compile(r"\(|\)|,|;|#H\d+|::?[-0-9.eE]+|[A-Za-z0-9_]+")


def tokenize(s):
    return _TOKEN.findall(s)


def parse(s):
    """Parse an extended Newick network into nested tuples.
    node = ("leaf", name) | ("hleaf", "#H1") | ("int", [children], "#H1" or None)
    Branch lengths / gammas are skipped (we only need topology here)."""
    toks = [t for t in tokenize(s) if not t.startswith(":")]
    pos = 0

    def node():
        nonlocal pos
        if toks[pos] == "(":
            pos += 1
            ch = [node()]
            while toks[pos] == ",":
                pos += 1
                ch.append(node())
            assert toks[pos] == ")", s
            pos += 1
            lab = None
            if pos < len(toks) and toks[pos].startswith("#H"):
                lab = toks[pos]
                pos += 1
            return ("int", ch, lab)
        t = toks[pos]
        pos += 1
        if t.startswith("#H"):
            return ("hleaf", t)
        return ("leaf", t)

    return node()


def _defs(n, out):
    if n[0] == "int":
        if n[2]:
            out[n[2]] = n
        for c in n[1]:
            _defs(c, out)
    return out


def _leaves(n):
    if n[0] == "leaf":
        return {n[1]}
    if n[0] == "hleaf":
        return set()
    s = set()
    for c in n[1]:
        s |= _leaves(c)
    return s


def canonical(s):
    """Order-independent string for a network topology (used to tell whether
    two networks have the same topology). Hybrid nodes are renamed by the
    leaves below them, so #H1/#H2 numbering does not matter."""
    t = parse(s)
    defs = _defs(t, {})
    hname = {k: "H[" + "+".join(sorted(_leaves(v))) + "]" for k, v in defs.items()}

    def canon(n):
        if n[0] == "leaf":
            return n[1]
        if n[0] == "hleaf":
            return "#" + hname[n[1]]
        x = "(" + ",".join(sorted(canon(c) for c in n[1])) + ")"
        if n[2]:
            x += "#" + hname[n[2]]
        return x

    return canon(t)


def n_reticulations(s):
    return len(set(re.findall(r"#H\d+", s)))


def hybrid_clades(s):
    """List of leaf sets below each hybrid node, e.g. ['acuminatum+turgidum']."""
    defs = _defs(parse(s), {})
    return sorted("+".join(sorted(_leaves(v))) for v in defs.values())


def n_free_parameters(s):
    """Parameters for AIC/BIC when every species has ONE sampled allele:
    lengths of internal edges (edges whose child is not a leaf, incl. both
    parent edges of every hybrid node) + one gamma per reticulation.
    Edges ending at a leaf are not counted: with one allele per species
    nothing can coalesce on them, so their length does not affect the
    likelihood. The root has no edge."""
    t = parse(s)
    count = 0

    def walk(n, is_root):
        nonlocal count
        if n[0] == "leaf":
            return
        if n[0] == "hleaf":          # second parent edge of a hybrid node
            count += 1
            return
        if not is_root:
            count += 1
        for c in n[1]:
            walk(c, False)

    walk(t, True)
    return count + n_reticulations(s)
