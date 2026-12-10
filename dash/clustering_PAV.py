#!/usr/bin/env python3

"""
PAV matrix analysis functions.

This module provides a generic analysis pipeline for binary
presence/absence matrices.

Input:
    A TSV file containing a binary presence/absence matrix.
    The first column contains strain identifiers.

Example:

    strain    gene1    gene2    gene3
    strain1   1        0        1
    strain2   1        1        1
    strain3   0        1        0

Analyses:
    - Jaccard distance matrix
    - Hierarchical clustering (UPGMA)
    - Cluster assignment
    - PCoA based on Jaccard distances
    - Newick tree export

The function can be used with different types of PAV matrices:
    - gene PAV
    - graph segment PAV
    - CRISPR spacer PAV
    - AMR PAV
    - virulence factor PAV
    - etc.
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from scipy.spatial.distance import pdist, squareform
from scipy.cluster.hierarchy import linkage, fcluster, dendrogram

from skbio.stats.ordination import pcoa

from Bio import Phylo
from Bio.Phylo.TreeConstruction import (
    DistanceMatrix,
    DistanceTreeConstructor
)

# ==========================================================
# Hierarchical clustering identical to R's hclust()
# (port of R's src/library/stats/src/hclust.f: HCLUST + HCASS2)
# Used to reproduce the genome tree / genome order of the
# PanExplorer workflow (R/heatmap.R: dist(method="manhattan")
# + hclust(method="ward.D") on the 0/1 accessory PAV matrix).
# ==========================================================

R_HCLUST_METHODS = ("ward.D", "single", "complete", "average", "mcquitty", "ward.D2")


def r_hclust(condensed, n, method="ward.D"):
    """Same agglomeration (same tie-breaking) as R's hclust(d, method).
    condensed: condensed distance vector (scipy pdist order = R dist order).
    Returns (merge, height, order) with R conventions:
      merge: list of (a, b), negative = singleton (1-based), positive = earlier merge (1-based)
      height: list of heights
      order: list of 0-based leaf indices (R's hc$order - 1)"""
    if method not in R_HCLUST_METHODS:
        raise ValueError("Unsupported hclust method: " + str(method))
    INF = 1.0e300
    diss = [float(x) for x in condensed]
    if method == "ward.D2":
        diss = [x * x for x in diss]
    is_ward = method in ("ward.D", "ward.D2")

    def ioffst(i, j):       # 0-based, i < j
        return n * i - (i * (i + 1)) // 2 + (j - i - 1)

    membr = [1.0] * n
    flag = [True] * n
    nn = [0] * n
    disnn = [INF] * n
    for i in range(n - 1):
        dmin, jm = INF, i + 1
        for j in range(i + 1, n):
            d = diss[ioffst(i, j)]
            if dmin > d:
                dmin, jm = d, j
        nn[i], disnn[i] = jm, dmin

    ia, ib, crit = [], [], []
    ncl = n
    while ncl > 1:
        dmin, im, jm = INF, 0, 0
        for i in range(n - 1):
            if flag[i] and disnn[i] < dmin:
                dmin, im, jm = disnn[i], i, nn[i]
        ncl -= 1
        i2, j2 = min(im, jm), max(im, jm)
        ia.append(i2)
        ib.append(j2)
        crit.append(dmin ** 0.5 if method == "ward.D2" else dmin)
        flag[j2] = False

        dmin, jj = INF, 0
        xx = diss[ioffst(i2, j2)]
        for k in range(n):
            if flag[k] and k != i2:
                ind1 = ioffst(i2, k) if i2 < k else ioffst(k, i2)
                ind2 = ioffst(j2, k) if j2 < k else ioffst(k, j2)
                d1, d2 = diss[ind1], diss[ind2]
                if is_ward:
                    v = ((membr[i2] + membr[k]) * d1 + (membr[j2] + membr[k]) * d2 - membr[k] * xx) \
                        / (membr[i2] + membr[j2] + membr[k])
                elif method == "single":
                    v = min(d1, d2)
                elif method == "complete":
                    v = max(d1, d2)
                elif method == "average":
                    v = (membr[i2] * d1 + membr[j2] * d2) / (membr[i2] + membr[j2])
                else:  # mcquitty
                    v = 0.5 * d1 + 0.5 * d2
                diss[ind1] = v
                if i2 < k:
                    if v < dmin:
                        dmin, jj = v, k
                elif v < disnn[k]:
                    disnn[k], nn[k] = v, i2
        membr[i2] += membr[j2]
        disnn[i2], nn[i2] = dmin, jj

        for i in range(n - 1):
            if flag[i] and (nn[i] == i2 or nn[i] == j2):
                dmin2, jj2 = INF, 0
                for j in range(i + 1, n):
                    if flag[j]:
                        d = diss[ioffst(i, j)]
                        if d < dmin2:
                            dmin2, jj2 = d, j
                nn[i], disnn[i] = jj2, dmin2

    # HCASS2: R's merge matrix and order
    m = n - 1
    a = [x + 1 for x in ia]
    b = [x + 1 for x in ib]
    iia, iib = list(a), list(b)
    for i in range(m - 1):
        k = min(a[i], b[i])
        for j in range(i + 1, m):
            if a[j] == k:
                iia[j] = -(i + 1)
            if b[j] == k:
                iib[j] = -(i + 1)
    iia = [-x for x in iia]
    iib = [-x for x in iib]
    for i in range(m):
        if iia[i] > 0 and iib[i] < 0:
            iia[i], iib[i] = iib[i], iia[i]
        if iia[i] > 0 and iib[i] > 0:
            iia[i], iib[i] = min(iia[i], iib[i]), max(iia[i], iib[i])
    merge = list(zip(iia, iib))
    order = [iia[m - 1], iib[m - 1]]
    for i in range(m - 1, 0, -1):          # merges m-1 .. 1 (1-based)
        j = order.index(i)
        order[j:j + 1] = [iia[i - 1], iib[i - 1]]
    order = [-x - 1 for x in order]
    return merge, crit, order


def r_merge_rotate(merge, order_rank):
    """Swaps the two children of each merge so that the child holding the genome with the smallest
    rank in order_rank (list: leaf index -> rank) comes first. When the tree is the one computed by R,
    this gives back exactly the genome order of the workflow matrix (each subtree is a contiguous
    block of that order). Returns a new merge list."""
    best = {}
    new_merge = []
    for i, (x, y) in enumerate(merge):
        rx = order_rank[-x - 1] if x < 0 else best[x]
        ry = order_rank[-y - 1] if y < 0 else best[y]
        if ry < rx:
            x, y, rx, ry = y, x, ry, rx
        new_merge.append((x, y))
        best[i + 1] = rx
    return new_merge


def r_merge_leaf_order(merge):
    """0-based leaf order of a merge list (children visited first, then second)."""
    def leaves(node):
        out, stack = [], [node]
        while stack:
            v = stack.pop()
            if v < 0:
                out.append(-v - 1)
            else:
                x, y = merge[v - 1]
                stack.append(y)
                stack.append(x)
        return out
    return leaves(len(merge))


def r_merge_to_linkage(merge, height, n):
    """scipy linkage matrix (for fcluster / dendrogram) from an R merge list."""
    import numpy as np
    Z = np.zeros((n - 1, 4))
    size = {}
    for i, (x, y) in enumerate(merge):
        ids, cnt = [], 0
        for v in (x, y):
            if v < 0:
                ids.append(-v - 1)
                cnt += 1
            else:
                ids.append(n + v - 1)
                cnt += size[v]
        size[i + 1] = cnt
        Z[i] = [ids[0], ids[1], height[i], cnt]
    return Z


def r_merge_to_newick(merge, height, labels):
    """Newick string identical to ape::write.tree(ape::as.phylo(hc)): branch lengths = height / 2,
    children written in merge order."""
    def fmt(v):
        s = ("%.10g" % v)
        return s

    def node(v, parent_h):
        if v < 0:
            return str(labels[-v - 1]) + ":" + fmt((parent_h) / 2.0)
        x, y = merge[v - 1]
        h = height[v - 1]
        return "(" + node(x, h) + "," + node(y, h) + "):" + fmt((parent_h - h) / 2.0)

    root = len(merge)
    x, y = merge[root - 1]
    h = height[root - 1]
    return "(" + node(x, h) + "," + node(y, h) + ");"



def analyze_pav_matrix(
    input_file,
    distance_output,
    cluster_output,
    pcoa_output,
    newick_output,
    pcoa_plot=None,
    dendrogram_plot=None,
    cluster_distance_threshold=0.3,
    clustering_method="average",
    criterion="distance",
    metric="jaccard",
    r_hclust_method=None,
    tree_metric="cityblock",
    relative_threshold=False
):
    """
    Analyze a binary presence/absence matrix.

    Parameters
    ----------
    input_file : str
        Input TSV file containing the presence/absence matrix.
        The first column must contain strain identifiers.

    distance_output : str
        Output TSV file for the Jaccard distance matrix.

    cluster_output : str
        Output TSV file containing strain-to-cluster assignments.

    pcoa_output : str
        Output TSV file containing PCoA coordinates.

    newick_output : str
        Output Newick tree file.

    pcoa_plot : str, optional
        Output file for the PCoA plot.
        Example: "pcoa.pdf".
        If None, no PCoA plot is generated.

    dendrogram_plot : str, optional
        Output file for the dendrogram.
        Example: "dendrogram.pdf".
        If None, no dendrogram is generated.

    cluster_distance_threshold : float, default=0.3
        Distance threshold used to define clusters.

        For example:
            0.3 means that groups are defined by cutting
            the hierarchical clustering tree at a Jaccard
            distance of 0.3.

    clustering_method : str, default="average"
        Linkage method used for hierarchical clustering.

        "average" corresponds to UPGMA.

        Other possible methods include:
            - "complete"
            - "single"
            - "ward"

        Note that Ward linkage should not be used with
        Jaccard distances.

    criterion : str, default="distance"

        Other possible criterion include: maxclust

    r_hclust_method : str, optional
        If set (e.g. "ward.D"), the tree and the clusters are computed exactly as R's
        hclust(dist(matrix, tree_metric), method=r_hclust_method) (same as the PanExplorer
        workflow, R/heatmap.R: Manhattan distance + "ward.D" on the 0/1 matrix), and the leaves
        are written in the order of the rows of the input matrix whenever the tree allows it
        (= order of the genomes in the workflow matrix). The distance matrix and the PCoA
        stay based on `metric`.

    tree_metric : str, default="cityblock"
        scipy metric used for the tree when r_hclust_method is set ("cityblock" = Manhattan).

    relative_threshold : bool, default=False
        With criterion="distance", cluster_distance_threshold is a fraction (0-1) of the
        height of the tree instead of an absolute height.

    Returns
    -------
    dict
        Dictionary containing the main analysis results:

            {
                "matrix": input matrix,
                "distance": distance matrix,
                "clusters": cluster assignments,
                "pcoa": PCoA coordinates,
                "linkage": linkage matrix
            }

    """

    # ==========================================================
    # 1. Read the presence/absence matrix
    # ==========================================================

    print("Reading presence/absence matrix...")

    df = pd.read_csv(
        input_file,
        sep="\t",
        index_col=0
    )

    print(
        f"Number of strains: {df.shape[0]}"
    )

    print(
        f"Number of features: {df.shape[1]}"
    )


    # ==========================================================
    # 2. Validate the matrix
    # ==========================================================

    print("Checking matrix...")

    # Check that all values are 0 or 1.
    #unique_values = set(df.values.flatten())
    if all(pd.api.types.is_numeric_dtype(t) for t in df.dtypes):
        # fast path (usual case): numeric matrix, missing values = NaN
        arr = df.to_numpy(dtype=float)
        unique_values = set(np.unique(arr[~np.isnan(arr)]).tolist())
    else:
        values = df.values.flatten()

        # Ignorer les valeurs manquantes, les chaînes vides,
        # les espaces et les chaînes "na"
        values = [
            v for v in values
            if not (
                pd.isna(v)
                or (isinstance(v, str) and v.strip().lower() in {"", "na", "nan"})
            )
        ]

        unique_values = set(values)

    # metric "jaccard": binary PAV matrix; other scipy metrics (e.g. "hamming" = categorical
    # distance, "cityblock" = Manhattan) can be used on numeric matrices (e.g. repeat numbers)
    if metric == "jaccard" and not unique_values.issubset({0, 1}):
        raise ValueError(
            "The presence/absence matrix must contain only "
            "0 and 1 values."
        )

    # Check for duplicated strain identifiers.
    if df.index.duplicated().any():
        duplicated = df.index[
            df.index.duplicated()
        ].tolist()

        raise ValueError(
            "Duplicated strain identifiers found: "
            + ", ".join(duplicated)
        )

    # Convert the matrix to boolean.
    # This is appropriate for presence/absence data.
    if metric == "jaccard":
        # one block (DataFrame.astype goes column by column: ~2 s on 50,000 genes); same result
        X = pd.DataFrame(df.to_numpy().astype(bool), index=df.index, columns=df.columns)
    else:
        X = df.apply(pd.to_numeric, errors="coerce").astype(float)


    # ==========================================================
    # 3. Calculate distances
    # ==========================================================

    # With r_hclust_method, ONE distance (tree_metric) is computed and shared by the tree,
    # the clusters and the ordination. On a 0/1 matrix, sqrt(Manhattan) is the Euclidean
    # distance: the ordination is then exactly a PCA of the presence/absence matrix.
    ordination = "PCoA"
    if r_hclust_method:
        print(f"Calculating {tree_metric} distances...")
        if metric == "jaccard":
            # 0/1 matrix, converted in one block (a column-by-column apply takes ~10 s on 50,000 genes)
            num = pd.to_numeric(pd.Series(df.to_numpy().ravel()), errors="coerce").to_numpy(dtype=float)
            X_tree = (np.nan_to_num(num.reshape(df.shape)) > 0).astype(np.uint8)
        else:
            X_tree = X.fillna(0).to_numpy(dtype=float)
        tree_condensed = pdist(X_tree, metric=tree_metric)
        jaccard_condensed = tree_condensed
        jaccard_square = squareform(tree_condensed)
        distance_df = pd.DataFrame(jaccard_square, index=df.index, columns=df.index)
        if metric == "jaccard" and tree_metric == "cityblock":
            ordination = "PCA"
            ordination_df = pd.DataFrame(np.sqrt(jaccard_square), index=df.index, columns=df.index)
        else:
            ordination_df = distance_df
    else:
        print("Calculating Jaccard distances...")

        # Jaccard distance is appropriate for PAV data because
        # shared absences (0/0) are ignored.
        #
        # pdist returns a condensed distance matrix.
        jaccard_condensed = pdist(
            X,
            metric=metric
        )

        # Convert the condensed matrix into a square matrix.
        jaccard_square = squareform(
            jaccard_condensed
        )

        distance_df = pd.DataFrame(
            jaccard_square,
            index=df.index,
            columns=df.index
        )
        ordination_df = distance_df

    # Save the distance matrix.
    distance_df.to_csv(
        distance_output,
        sep="\t"
    )

    print(
        f"Distance matrix written to: "
        f"{distance_output}"
    )


    # ==========================================================
    # 4. Hierarchical clustering
    # ==========================================================

    print(
        f"Performing hierarchical clustering "
        f"({clustering_method})..."
    )

    r_tree = None
    if r_hclust_method:
        # same procedure as the PanExplorer workflow (R hclust)
        r_merge, r_height, _ = r_hclust(tree_condensed, df.shape[0], method=r_hclust_method)
        # leaves in the order of the matrix rows (the workflow order) when the tree allows it
        r_merge = r_merge_rotate(r_merge, list(range(df.shape[0])))
        linkage_matrix = r_merge_to_linkage(r_merge, r_height, df.shape[0])
        r_tree = (r_merge, r_height)
    else:
        # Average linkage corresponds to UPGMA.
        linkage_matrix = linkage(
            jaccard_condensed,
            method=clustering_method
        )

    if criterion == "distance" and relative_threshold and len(linkage_matrix):
        cluster_distance_threshold = float(cluster_distance_threshold) * float(linkage_matrix[:, 2].max())


    # ==========================================================
    # 5. Assign strains to clusters
    # ==========================================================

    print(
        "Assigning strains to clusters..."
    )

    # Cut the hierarchical tree using the specified
    # Jaccard distance threshold.
    clusters = fcluster(
        linkage_matrix,
        t=cluster_distance_threshold,
        criterion=criterion
    )

    if r_tree is not None:
        # number the clusters in the order of the genomes in the matrix (cluster 1 = first genomes)
        renum = {}
        for c in clusters:
            renum.setdefault(c, len(renum) + 1)
        clusters = [renum[c] for c in clusters]

    cluster_df = pd.DataFrame({
        "strain": df.index,
        "HierarchicalClustering": clusters
    })
    cluster_df.index.name = "strain_index"
    cluster_df = cluster_df.reset_index()
    cluster_df.to_csv(
        cluster_output,
        sep="\t",
        index=False
    )

    print(
        f"Cluster assignments written to: "
        f"{cluster_output}"
    )

    print("\nCluster sizes:")

    print(
        cluster_df["HierarchicalClustering"]
        .value_counts()
        .sort_index()
    )


    # ==========================================================
    # 6. Generate dendrogram
    # ==========================================================

    if dendrogram_plot is not None:

        print("Generating dendrogram...")

        plt.figure(
            figsize=(12, 8)
        )

        dendrogram(
            linkage_matrix,
            labels=df.index.tolist(),
            leaf_rotation=90,
            leaf_font_size=8
        )

        plt.xlabel("Strains")

        plt.ylabel(
            "Height (" + str(r_hclust_method) + ", " + str(tree_metric) + " distance)"
            if r_tree else "Jaccard distance"
        )

        plt.title(
            "Hierarchical clustering (" + str(r_hclust_method) + ", " + str(tree_metric) + " distance)"
            if r_tree else "Hierarchical clustering based on Jaccard distance"
        )

        plt.tight_layout()

        plt.savefig(
            dendrogram_plot,
            bbox_inches="tight"
        )

        plt.close()

        print(
            f"Dendrogram written to: "
            f"{dendrogram_plot}"
        )


    # ==========================================================
    # 7. Perform PCoA
    # ==========================================================

    print("Performing PCoA...")

    # PCoA is performed directly on the Jaccard distance matrix.
    #
    # This is different from PCA, which would operate directly
    # on the original feature matrix.
    pcoa_result = pcoa(
        ordination_df
    )

    # Extract the first two PCoA axes.
    pcoa_coordinates = (
        pcoa_result.samples.iloc[:, :2]
        .copy()
    )

    pcoa_coordinates.columns = [
        "PCoA1",
        "PCoA2"
    ]

    # Add cluster assignments.
    pcoa_coordinates["HierarchicalClustering"] = clusters

    # df_propre = pcoa_coordinates.drop(columns='HierarchicalClustering')
    pcoa_coordinates.index.name = "strain_index"
    pcoa_coordinates = pcoa_coordinates.reset_index()

    cluster_df = cluster_df.drop(columns=['HierarchicalClustering'])
    cluster_df['strain_index'] = cluster_df['strain_index'].astype(str)
    pcoa_coordinates_merged = pd.merge(cluster_df, pcoa_coordinates, left_on='strain_index', right_on='strain_index')
    

    # pcoa_coordinates.index.name = "strain"
    # pcoa_coordinates = pcoa_coordinates.reset_index()

    # Save PCoA coordinates.
    pcoa_coordinates_merged.to_csv(
        pcoa_output,
        sep="\t",
        index=False
    )
    # pcoa_coordinates.to_csv(
    #     pcoa_output,
    #     sep="\t"
    # )

    print(
        f"PCoA coordinates written to: "
        f"{pcoa_output}"
    )


    # ==========================================================
    # 8. Get explained variance
    # ==========================================================

    axis1_variance = (
        pcoa_result
        .proportion_explained
        .iloc[0]
        * 100
    )

    axis2_variance = (
        pcoa_result
        .proportion_explained
        .iloc[1]
        * 100
    )

    print(
        f"PCoA1 explained variance: "
        f"{axis1_variance:.2f}%"
    )

    print(
        f"PCoA2 explained variance: "
        f"{axis2_variance:.2f}%"
    )


    # ==========================================================
    # 9. Generate PCoA plot
    # ==========================================================

    if pcoa_plot is not None:

        print("Generating PCoA plot...")

        plt.figure(
            figsize=(8, 7)
        )

        # Plot each cluster separately.
        for cluster_id in sorted(
            pcoa_coordinates["HierarchicalClustering"].unique()
        ):

            subset = pcoa_coordinates[
                pcoa_coordinates["HierarchicalClustering"] == cluster_id
            ]

            plt.scatter(
                subset["PCoA1"],
                subset["PCoA2"],
                label=f"Cluster {cluster_id}",
                s=50
            )

        plt.xlabel(
            f"PCoA1 ({axis1_variance:.1f}%)"
        )

        plt.ylabel(
            f"PCoA2 ({axis2_variance:.1f}%)"
        )

        plt.title(
            "PCA of the presence/absence matrix" if ordination == "PCA"
            else "PCoA based on " + ("Jaccard" if metric == "jaccard" else str(metric)) + " distance"
        )

        plt.legend(
            title="Cluster"
        )

        plt.tight_layout()

        plt.savefig(
            pcoa_plot,
            bbox_inches="tight"
        )

        plt.close()

        print(
            f"PCoA plot written to: "
            f"{pcoa_plot}"
        )


    # ==========================================================
    # 10. Build UPGMA tree
    # ==========================================================

    print("Building UPGMA tree...")

    names = list(df.index)

    if r_tree:
        # same tree as R (ape::write.tree(as.phylo(hclust(...))))
        from io import StringIO
        newick_string = r_merge_to_newick(r_tree[0], r_tree[1], [str(x) for x in names])
        with open(newick_output, "w") as fh:
            fh.write(newick_string + "\n")
        tree = Phylo.read(StringIO(newick_string), "newick")
    else:
        # Biopython requires a lower-triangular distance matrix.
        lower_triangle = [[float(jaccard_square[i, j]) for j in range(i + 1)] for i in range(len(names))]
        biopython_distance = DistanceMatrix(names=names, matrix=lower_triangle)

        # Build the UPGMA tree.
        constructor = DistanceTreeConstructor()

        tree = constructor.upgma(
            biopython_distance
        )


        # ==========================================================
        # 11. Export Newick tree
        # ==========================================================

        Phylo.write(
            tree,
            newick_output,
            "newick"
        )

    print(
        f"Newick tree written to: "
        f"{newick_output}"
    )


    # ==========================================================
    # 12. Return results
    # ==========================================================

    return {
        "matrix": df,
        "distance": distance_df,
        "clusters": cluster_df,
        "pcoa": pcoa_coordinates,
        "linkage": linkage_matrix,
        "ordination": ordination,
        "tree": tree
    }
