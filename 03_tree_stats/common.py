"""Shared paths and tree helpers for the tree_stats analyses (PhyParts, gCF/sCF, cladogram).

All analyses use the same rooted trees made by prep_trees.py, and identify a clade
by the set of its tip names, so results from the different tools can be joined.
"""
from pathlib import Path

from ete3 import Tree

# ---------------------------------------------------------------- paths
INPUT_DIR = Path("/blue/mcdaniel/seyeonkim/w.pablo/loci2genes/output/meso_aula_probe_flank")
GENE_TREE_DIR = INPUT_DIR / "iqtree_results"          # <gene>.treefile, IQ-TREE ML trees with UFBoot labels
ASTRAL_TREE = INPUT_DIR / "astral_results" / "gene_level_final_species_tree_astral.tre"
CONCAT_PREFIX = INPUT_DIR / "species_tree_concat" / "meso_aula_probe_flank_species_tree"
CONCAT_TREE = Path(f"{CONCAT_PREFIX}.treefile")
SUPERMATRIX = INPUT_DIR / "species_tree_concat" / "meso_aula_probe_flank_supermatrix.fasta"
BEST_MODEL_NEX = Path(f"{CONCAT_PREFIX}.best_model.nex")               # merged partitions + fitted models

OUT_DIR = Path("/blue/mcdaniel/seyeonkim/w.pablo/tree_stats/output")
PREP_DIR = OUT_DIR / "prep"
SPECIES_TREES = {"astral": ASTRAL_TREE, "concat": CONCAT_TREE}

OUTGROUP_TAG = "Mesochaete"          # tips containing this are the outgroup
REF_OUTGROUP_TIP = "UFG_393202_P096_WB12.Mesochaete_undulata"   # used to orient bipartitions

# Samples whose label species is wrong (they are A. palustre). Names are kept in
# all analyses; only figures show the corrected species (with an asterisk).
RELABEL_IN_FIGURES = {
    "UFG_393202_P087_WF04.Aulacomnium_acuminatum": "Aulacomnium_palustre",
    "UFG_393202_P088_WA03.Aulacomnium_androgynum": "Aulacomnium_palustre",
}


# ---------------------------------------------------------------- helpers
def is_outgroup(name):
    return OUTGROUP_TAG in name


def read_newick_lines(path):
    with open(path) as fh:
        return [ln.strip() for ln in fh if ln.strip()]


def root_on_outgroup(tree):
    """Root `tree` (ete3, modified in place) on the Mesochaete tips.

    Returns a status string:
      'clade'    - both/all outgroup tips present and monophyletic, rooted on their clade
      'single'   - only one outgroup tip present, rooted on that tip
      'nonmono'  - outgroup tips present but not monophyletic (tree is NOT rooted usefully)
      'absent'   - no outgroup tip
    """
    leaves = tree.get_leaves()
    og = [lf for lf in leaves if is_outgroup(lf.name)]
    if not og:
        return "absent"
    if len(og) == 1:
        tree.set_outgroup(og[0])
        return "single"
    # Root on an ingroup tip first, so the outgroup can appear as one clade
    ingroup_tip = next(lf for lf in leaves if not is_outgroup(lf.name))
    tree.set_outgroup(ingroup_tip)
    ca = tree.get_common_ancestor(og)
    if len(ca) != len(og):
        return "nonmono"
    tree.set_outgroup(ca)
    return "clade"


def bipartition_values(tree, attr="support"):
    """{frozenset(side without REF_OUTGROUP_TIP or, if absent, without the first tip): node.<attr>}

    Used to check that re-rooting kept each support value / label on the same branch.
    """
    all_tips = frozenset(tree.get_leaf_names())
    ref = REF_OUTGROUP_TIP if REF_OUTGROUP_TIP in all_tips else sorted(all_tips)[0]
    out = {}
    for node in tree.traverse():
        if node.is_leaf() or node.is_root():
            continue
        side = frozenset(node.get_leaf_names())
        if ref in side:
            side = all_tips - side
        if len(side) < 2 or len(all_tips - side) < 2:
            continue                       # trivial split (the old root's edge to a tip)
        out[side] = getattr(node, attr)
    return out


def clade_key(tips, all_tips):
    """Unrooted bipartition key: the side that does not contain REF_OUTGROUP_TIP."""
    tips = frozenset(tips)
    return all_tips - tips if REF_OUTGROUP_TIP in tips else tips


def load_rooted_species_tree(name):
    """Rooted, topology-only species tree written by prep_trees.py."""
    return Tree(str(PREP_DIR / f"{name}_rooted.tre"), format=9)


def species_of(tip, for_figure=False):
    if for_figure and tip in RELABEL_IN_FIGURES:
        return RELABEL_IN_FIGURES[tip]
    return tip.split(".", 1)[1] if "." in tip else tip.rsplit("_genome", 1)[0]


def sample_of(tip):
    """'UFG_393202_P087_WF04.Aulacomnium_acuminatum' -> 'P087_WF04'; genome tips -> 'genome'."""
    if "." not in tip:
        return "genome"
    return tip.split(".", 1)[0].replace("UFG_393202_", "").replace("UFG_393201_", "")
