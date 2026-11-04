from rich import print
import skbio
import polars as pl

from ._ncbi import NcbiTaxonomy
from ._constants import LINEAGE_ORDERED, PHYLUM, RANK, TAXID, DOMAIN


def cache_nearest_tip(tree, id_set):
    """For each node, set min distance and name for tips in the target set"""
    # TODO: consider pushing to skbio, perhaps a "tree tools" set"?

    for node in tree.postorder(include_self=True):
        if node.is_tip():
            if node.name in id_set:
                node.id_and_distance = (node.name, 0.0)
            else:
                node.id_and_distance = (None, 0.0)
        else:
            candidates = sorted(
                [
                    (c, *c.id_and_distance)
                    for c in node.children
                    if c.id_and_distance[0] is not None
                ],
                key=lambda x: x[2],
            )

            if len(candidates) == 0:
                node.id_and_distance = (None, 0.0)
            else:
                child, best_tip, distance = candidates[0]
                node.id_and_distance = (best_tip, distance + child.length)


def struct_to_taxonomy_tree(df, acc_base, lin_base):
    lin_struct = lin_base.struct

    lineages = [
        (acc, [s[r] for r in LINEAGE_ORDERED])
        for acc, s in df.lazy().select([acc_base, lin_struct]).collect().iter_rows()
        if s[PHYLUM] is not None
    ]
    return skbio.TreeNode.from_taxonomy(lineages)


def ncbi_to_taxonomy_tree(df, acc_base, lin_base):
    # IMPORTANT: this code, against LTP, genereates an incomplete taxonomy
    # because LTP mixes synonyms and scientific names
    # TODO: express as tax ID? relax the scientific name constraint?
    def insert_f(obj, value):
        obj.insert(0, value)
        return obj

    species = lin_base.species
    # fmt: off
    df = (df.lazy()
            .filter(pl.col(species).is_not_null()))

    nodes = {}
    for sp, accs in (df.select(acc_base, species)
                       .group_by(species).agg(acc_base)
                       .collect().iter_rows()):
        node = skbio.TreeNode(name=sp,
                              children=[skbio.TreeNode(name=acc)
                                        for acc in accs])
        nodes[sp] = node
    current_names = list(nodes)

    parent_taxid = 'parent_tax_id'
    name = 'name_txt'
    name_parent = 'parent_name'
    name_class = 'name_class'

    n_df = (NcbiTaxonomy.df
                        .lazy()
                        .filter(pl.col(name_class) == 'scientific name')
                        .select(TAXID, parent_taxid, name, RANK))

    for ridx in range(len(LINEAGE_ORDERED))[::-1]:
        rank = LINEAGE_ORDERED[ridx]

        if rank == DOMAIN:
            rank = 'superkingdom'
            parent_rank = 'no rank'
        else:
            parent_rank = LINEAGE_ORDERED[ridx - 1]

        if parent_rank == DOMAIN:
            parent_rank = 'superkingdom'


        # fmt: off
        p_to_c = (n_df.filter(pl.col(RANK) == rank,
                              pl.col(name).is_in(current_names))
                      .select([name, parent_taxid])
                      .join(n_df.filter(pl.col(RANK) == parent_rank)
                                .drop(parent_taxid, RANK)
                                .rename({name: name_parent}),
                            left_on=parent_taxid,
                            right_on=TAXID,
                            how='inner')
                      .select(name_parent, name)
                      .group_by(name_parent)
                      .agg(name)
                      .collect())
        # fmt: on
        for pn, cns in p_to_c.iter_rows():
            children = [nodes[cn] for cn in cns]
            node = skbio.TreeNode(name=pn, children=children)
            nodes[pn] = node
        current_names = p_to_c[name_parent].to_list()

    return nodes['cellular organisms']
