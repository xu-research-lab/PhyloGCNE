import pandas as pd
import numpy as np
import skbio
from skbio import TreeNode
import dendropy

def normalize_tree_for_gnn(input_path, output_path):
    """
    Normalize branch lengths of a phylogenetic tree for use in a Graph Neural Network (GNN).

    Reads a Newick-format (.nwk) tree file, scales all branch lengths by dividing
    by the maximum root-to-tip distance, so that the longest path from root to any
    tip equals 1.0. The normalized tree is then written to the specified output path.

    Parameters
    ----------
    input_path : str
        Path to the input Newick (.nwk) tree file.
    output_path : str
        Path where the normalized Newick tree will be saved.

    Notes
    -----
    - Only nodes with non-None branch lengths are normalized.
    - If the tree contains at least two tips, the distance between the first two
      tips is computed (currently unused, reserved for future validation).
    - The tree structure and topology are preserved; only branch lengths are modified.

    Example
    -------
    >>> normalize_tree_for_gnn("tree.nwk", "tree_normalized.nwk")
    """
    tree = TreeNode.read(input_path)
    max_depth = 0.0
    for tip in tree.tips():
        dist = tip.accumulate_to_ancestor(tree)
        if dist > max_depth:
            max_depth = dist

    count = 0
    for node in tree.traverse():
        if node.length is not None:
            node.length = node.length / max_depth
            count += 1

    tips = list(tree.tips())
    if len(tips) >= 2:
        d = tips[0].distance(tips[1])

    tree.write(output_path)


input_path = ""
output_path = ""
normalize_tree_for_gnn(input_tree_file, output_tree_file)