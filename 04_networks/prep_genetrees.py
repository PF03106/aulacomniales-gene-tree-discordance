#!/usr/bin/env python
"""
Preprocess IQ-TREE gene trees for PhyloNet InferNetwork_MPL.

Design: Aulacomnium (5 spp) + ONE outgroup genus (--outgroup), i.e. 6 species units.
Each outgroup gets its own analysis folder:  <base>/aula_<outgroup>/genetrees/

For each UFBoot threshold (default 0, 50, 95), each gene tree is:

  1. collapsed   : internal branches with UFBoot < threshold -> polytomy
                   (branches IQ-TREE left unlabeled, e.g. zero-length branches
                   between identical sequences, are treated as UFBoot 0)
                   (done on the unrooted tree BEFORE re-rooting, so support values
                   can never be shifted to the wrong branch by re-rooting)
  2. rooted      : on the Aulacomnium stem, using ALL non-Aulacomnium tips
                   (Mesochaete, Leptotheca, Hymenodontopsis, ...), whatever --outgroup is.
                   If the stem branch was collapsed but the tree is still compatible
                   with Aulacomnium monophyly, the polytomy is minimally resolved
                   by grouping the Aulacomnium children (no new ingroup relationships
                   are created).
                   Trees with no outgroup, or with a supported conflict against
                   Aulacomnium monophyly, are excluded.
  3. pruned      : keep only Aulacomnium + --outgroup tips (root position is kept)
  4. cleaned     : branch lengths and support removed; tips renamed to short names
  5. checked     : >= 3 species units must remain, no duplicated tip names

Outputs (in <base>/aula_<outgroup>/genetrees/):
  rename.tsv                original name, short name, species unit
  taxon_map.txt             -a <...> string for PhyloNet
  bs<T>/genetrees.tre       one rooted Newick per line (topology only)
  bs<T>/genetrees_loci.txt  locus name for each line of genetrees.tre
  bs<T>/prep_log.tsv        per-locus status and reason
  summary.tsv               kept/excluded counts per threshold

Usage:
  python -I prep_genetrees.py \
      --treedir  /blue/mcdaniel/seyeonkim/w.pablo/loci2genes/output/probe_flank/iqtree_results \
      --outgroup Mesochaete \
      --base     /blue/mcdaniel/seyeonkim/w.pablo/phylonet/output \
      --thresholds 0 50 95
  -> writes /blue/mcdaniel/seyeonkim/w.pablo/phylonet/output/aula_mesochaete/genetrees/

Requires ete3 (e.g. ~/miniconda3/envs/uvfinder/bin/python).
"""

import argparse
import glob
import os
import sys
from collections import Counter, OrderedDict

from ete3 import Tree

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
INGROUP_GENUS = "Aulacomnium"

# Mislabeled samples: keep their original names, but map them to the correct species.
SPECIES_OVERRIDE = {
    "UFG_393202_P087_WF04.Aulacomnium_acuminatum": "palustre",
    "UFG_393202_P088_WA03.Aulacomnium_androgynum": "palustre",
}

# Genome-derived sequences (names without a UFG sample ID)
GENOME_NAMES = {
    "Aulacomnium_androgynum_genome": ("and_genome", "androgynum"),
    "Aulacomnium_turgidum_genome": ("tur_genome", "turgidum"),
}


def analysis_name(outgroup):
    return f"aula_{outgroup.lower()}"


# ---------------------------------------------------------------------------
# Naming
# ---------------------------------------------------------------------------
def genus_of(name):
    if name in GENOME_NAMES:
        return INGROUP_GENUS
    return name.split(".")[-1].split("_")[0]


def short_name_and_unit(name, outgroup):
    """Return (short tip name, species unit) for a tip kept in the analysis.
    Short names keep the ORIGINAL species label (e.g. acu_WF04), the species
    unit comes from SPECIES_OVERRIDE when present. All outgroup tips form one
    species unit named after the genus (e.g. mesochaete)."""
    if name in GENOME_NAMES:
        return GENOME_NAMES[name]
    sample, taxon = name.split(".", 1)          # UFG_393202_P087_WF04 , Aulacomnium_acuminatum
    well = sample.split("_")[-1]                # WF04
    genus, epithet = taxon.split("_", 1)
    if genus == INGROUP_GENUS:
        short = f"{epithet[:3]}_{well}"
        unit = SPECIES_OVERRIDE.get(name, epithet)
    elif genus == outgroup:
        short = f"{genus[:3].lower()}_{well}"
        unit = outgroup.lower()
    else:
        raise ValueError(f"tip not in ingroup/outgroup: {name}")
    return short, unit


# ---------------------------------------------------------------------------
# Tree operations
# ---------------------------------------------------------------------------
def read_tree(newick):
    """Read an IQ-TREE tree, taking UFBoot values from internal node labels.
    IQ-TREE leaves some branches unlabeled (e.g. zero-length branches between
    identical sequences). ete3 would silently give those support=1.0, so labels
    are parsed explicitly: unlabeled branches get support 0 (collapsed at any
    threshold > 0). Returns (tree, number of unlabeled internal branches)."""
    t = Tree(newick, format=1)          # internal labels -> node.name
    n_missing = 0
    for n in t.traverse():
        if n.is_leaf():
            continue
        label = n.name
        n.name = ""
        if n.is_root():
            continue
        if label == "":
            n.support = 0.0
            n_missing += 1
        else:
            n.support = float(label)
    return t, n_missing


def collapse(tree, threshold):
    """Collapse internal (non-root) branches with support < threshold."""
    if threshold <= 0:
        return 0
    to_delete = [n for n in tree.traverse()
                 if not n.is_leaf() and not n.is_root() and n.support < threshold]
    for n in to_delete:
        n.delete(prevent_nondicotomic=False, preserve_branch_length=True)
    return len(to_delete)


def root_on_ingroup_stem(tree, ingroup):
    """Root the (unrooted) tree on the branch separating `ingroup` from all
    other tips. Returns (rooted_tree, status) where status is
    'ok', 'resolved_polytomy', or 'conflict'."""
    ingroup = set(ingroup)
    others = [l for l in tree.get_leaf_names() if l not in ingroup]
    # temporarily root on an outgroup tip so "clade" is well-defined
    tree.set_outgroup(tree & others[0])
    mrca = tree.get_common_ancestor(list(ingroup)) if len(ingroup) > 1 else (tree & next(iter(ingroup)))
    mrca_leaves = set(mrca.get_leaf_names())

    if mrca_leaves == ingroup:
        tree.set_outgroup(mrca)
        return tree, "ok"

    # Not a clade. Compatible only if every child of the MRCA is purely
    # ingroup or purely outgroup (i.e. the conflict was collapsed away).
    pure_in = []
    for ch in mrca.children:
        s = set(ch.get_leaf_names())
        if s <= ingroup:
            pure_in.append(ch)
        elif s & ingroup:
            return tree, "conflict"
    # minimal resolution: group the ingroup children under a new node
    new = mrca.add_child()
    for ch in pure_in:
        ch.detach()
        new.add_child(ch)
    new.support = 0
    tree.set_outgroup(new)
    return tree, "resolved_polytomy"


def prune_keep(tree, keep):
    tree.prune(list(keep), preserve_branch_length=True)
    # remove a unary root left behind by pruning (e.g. no outgroup tip kept)
    while len(tree.children) == 1:
        child = tree.children[0]
        child.detach()
        tree = child
    return tree


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def process_tree(newick, threshold, outgroup, rename, rename_by_short):
    """Return (status, reason, newick_out, info dict)."""
    t, n_missing = read_tree(newick)
    info = OrderedDict(n_tips_in=len(t), n_unlabeled_branches=n_missing, n_collapsed=0,
                       rooting="", n_tips_out=0, n_units=0, outgroup_present="no", units="")

    leaves = t.get_leaf_names()
    if len(leaves) != len(set(leaves)):
        return "excluded", "duplicated_tip_names", None, info

    ingroup = [l for l in leaves if genus_of(l) == INGROUP_GENUS]
    others = [l for l in leaves if genus_of(l) != INGROUP_GENUS]
    if not others:
        return "excluded", "no_outgroup_for_rooting", None, info
    if len(ingroup) < 2:
        return "excluded", "lt2_ingroup_tips", None, info

    # 1. collapse (unrooted tree, before re-rooting)
    info["n_collapsed"] = collapse(t, threshold)

    # 2. root on Aulacomnium stem (all non-Aulacomnium tips are used for rooting)
    t, rstat = root_on_ingroup_stem(t, ingroup)
    info["rooting"] = rstat
    if rstat == "conflict":
        return "excluded", "aulacomnium_nonmonophyly_supported", None, info

    # 3. prune to Aulacomnium + chosen outgroup
    keep = ingroup + [l for l in others if genus_of(l) == outgroup]
    info["outgroup_present"] = "yes" if len(keep) > len(ingroup) else "no"
    t = prune_keep(t, keep)

    # 4. rename + clean
    for leaf in t:
        leaf.name = rename[leaf.name][0]
    units = sorted({rename_by_short[l][1] for l in t.get_leaf_names()})
    info["n_tips_out"] = len(t)
    info["n_units"] = len(units)
    info["units"] = ",".join(units)

    # 5. checks
    if len(units) < 3:
        return "excluded", "lt3_species_units", None, info

    return "kept", "", t.write(format=9), info


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--treedir", required=True, help="directory with IQ-TREE *.treefile")
    ap.add_argument("--pattern", default="*.treefile")
    ap.add_argument("--outgroup", required=True,
                    help="outgroup genus kept for PhyloNet, e.g. Mesochaete or Leptotheca")
    ap.add_argument("--base", required=True,
                    help="output base; results go to <base>/aula_<outgroup>/genetrees")
    ap.add_argument("--thresholds", type=float, nargs="+", default=[0, 50, 95])
    args = ap.parse_args()

    outgroup = args.outgroup[0].upper() + args.outgroup[1:].lower()
    outdir = os.path.join(os.path.abspath(args.base), analysis_name(outgroup), "genetrees")

    files = sorted(glob.glob(os.path.join(args.treedir, args.pattern)))
    if not files:
        sys.exit(f"no tree files found in {args.treedir}")
    loci = [os.path.basename(f).split("_")[0] for f in files]   # L4471_supercontig_trim.treefile -> L4471
    newicks = [open(f).read().strip() for f in files]

    # ---- rename table from all tips seen ------------------------------------
    all_tips = sorted({l for nw in newicks for l in Tree(nw, format=1).get_leaf_names()})
    genera = Counter(genus_of(l) for l in all_tips)
    if outgroup not in genera:
        sys.exit(f"outgroup genus '{outgroup}' not found. genera in data: "
                 f"{', '.join(g for g in sorted(genera) if g != INGROUP_GENUS)}")
    og_species = sorted({l.split(".")[-1] for l in all_tips if genus_of(l) == outgroup})
    if len(og_species) > 1:
        print(f"NOTE: outgroup '{outgroup}' has {len(og_species)} species {og_species}; "
              f"all are mapped to one unit '{outgroup.lower()}'", file=sys.stderr)

    rename, rename_by_short = {}, {}
    for name in all_tips:
        if genus_of(name) not in (INGROUP_GENUS, outgroup):
            continue
        short, unit = short_name_and_unit(name, outgroup)
        if short in rename_by_short:
            sys.exit(f"short name collision: {short} <- {name} and {rename_by_short[short][0]}")
        rename[name] = (short, unit)
        rename_by_short[short] = (name, unit)

    os.makedirs(outdir, exist_ok=True)
    with open(os.path.join(outdir, "rename.tsv"), "w") as fh:
        fh.write("original\tshort\tspecies_unit\n")
        for name, (short, unit) in sorted(rename.items(), key=lambda x: (x[1][1], x[1][0])):
            fh.write(f"{name}\t{short}\t{unit}\n")

    unit_members = OrderedDict()
    for short, (_, unit) in sorted(rename_by_short.items(), key=lambda x: (x[1][1], x[0])):
        unit_members.setdefault(unit, []).append(short)
    taxon_map = "<" + "; ".join(f"{u}:{','.join(m)}" for u, m in unit_members.items()) + ">"
    with open(os.path.join(outdir, "taxon_map.txt"), "w") as fh:
        fh.write(taxon_map + "\n")

    # ---- process each threshold ----------------------------------------------
    summary = []
    for thr in args.thresholds:
        tag = f"bs{int(thr)}"
        d = os.path.join(outdir, tag)
        os.makedirs(d, exist_ok=True)
        kept_trees, kept_loci, reasons = [], [], Counter()
        with open(os.path.join(d, "prep_log.tsv"), "w") as log:
            header = None
            for locus, nw in zip(loci, newicks):
                status, reason, out, info = process_tree(nw, thr, outgroup, rename, rename_by_short)
                if header is None:
                    header = ["locus", "status", "reason"] + list(info.keys())
                    log.write("\t".join(header) + "\n")
                log.write("\t".join([locus, status, reason] + [str(v) for v in info.values()]) + "\n")
                if status == "kept":
                    kept_trees.append(out)
                    kept_loci.append(locus)
                else:
                    reasons[reason] += 1
        with open(os.path.join(d, "genetrees.tre"), "w") as fh:
            fh.write("\n".join(kept_trees) + "\n")
        with open(os.path.join(d, "genetrees_loci.txt"), "w") as fh:
            fh.write("\n".join(kept_loci) + "\n")
        summary.append((tag, len(newicks), len(kept_trees), reasons))
        print(f"[{tag}] input={len(newicks)} kept={len(kept_trees)} excluded={dict(reasons)}")

    with open(os.path.join(outdir, "summary.tsv"), "w") as fh:
        fh.write("set\tn_input\tn_kept\texcluded_by_reason\n")
        for tag, n_in, n_kept, reasons in summary:
            fh.write(f"{tag}\t{n_in}\t{n_kept}\t{';'.join(f'{k}={v}' for k, v in reasons.items())}\n")
    print(f"taxon map: {taxon_map}")
    print(f"output   : {outdir}")


if __name__ == "__main__":
    main()
