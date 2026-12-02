import warnings

import numpy as np
import scanpy as sc
import symphonypy as sp


class TestTools:
    adata_query_fp = "tests/data/PBMC_Satija.query_subsample.h5ad"
    adata_query_res_fp = "tests/data/PBMC_Satija.symphony.h5ad"
    adata_ref_fp = "tests/data/PBMC_Satija.harmony.h5ad"
    query_batch_key = "orig.ident"
    query_clusters = "leiden"

    @staticmethod
    def assert_equals(f, s, threshold=1e-7):
        assert (abs(f - s) < threshold).all()

    def test_map_embedding(self):
        adata_query = sc.read_h5ad(self.adata_query_fp)
        adata_ref = sc.read_h5ad(self.adata_ref_fp)
        sp.tl.map_embedding(
            adata_query=adata_query, adata_ref=adata_ref, key=self.query_batch_key
        )

        adata_query_res = sc.read_h5ad(self.adata_query_res_fp)

        self.assert_equals(
            adata_query.obsm["X_pca_reference"], adata_query_res.obsm["X_pca_reference"]
        )
        self.assert_equals(
            adata_query.obsm["X_pca_harmony"], adata_query_res.obsm["X_pca_harmony"]
        )

        sp.tl.per_cell_confidence(adata_query, adata_ref)

        self.assert_equals(
            adata_query.obs["symphony_per_cell_dist"],
            adata_query_res.obs["symphony_per_cell_dist"],
        )

        sp.tl.per_cluster_confidence(adata_query, adata_ref, self.query_clusters)

        self.assert_equals(
            adata_query.obs["symphony_per_cluster_dist"],
            adata_query_res.obs["symphony_per_cluster_dist"],
        )

        self.assert_equals(
            adata_query.uns["symphony_per_cluster_dist"]["dist"],
            adata_query_res.uns["symphony_per_cluster_dist"]["dist"],
        )

        assert (
            adata_query.uns["symphony_per_cluster_dist"]["cluster_labels"]
            == adata_query_res.uns["symphony_per_cluster_dist"]["cluster_labels"]
        ).all()

    def test_ingest(self):
        adata_ref = sc.read_h5ad(self.adata_ref_fp)
        adata_query = sc.read_h5ad(self.adata_query_res_fp)

        sc.pp.neighbors(adata_ref, use_rep="X_pca_harmony", random_state=0)
        sc.tl.umap(adata_ref, random_state=0)

        # 1. Default inplace=True + obs label transfer (with different var_names)
        q_inplace = adata_query.copy()
        del q_inplace.obs["celltype.l1"]
        ret = sp.tl.ingest(q_inplace, adata_ref, obs="celltype.l1")
        assert ret is None
        assert "X_umap" in q_inplace.obsm
        assert q_inplace.obsm["X_umap"].shape == (q_inplace.n_obs, 2)
        assert np.isfinite(q_inplace.obsm["X_umap"]).all()
        assert "rep" not in q_inplace.obsm
        assert "celltype.l1" in q_inplace.obs
        assert set(q_inplace.obs["celltype.l1"].unique()).issubset(
            set(adata_ref.obs["celltype.l1"].unique())
        )

        # 2. inplace=False returns a modified copy without mutating input
        q_orig = adata_query.copy()
        q_copy = sp.tl.ingest(q_orig, adata_ref, inplace=False)
        assert q_copy is not None
        assert q_copy is not q_orig
        assert "X_umap" not in q_orig.obsm
        assert "X_umap" in q_copy.obsm
        assert q_copy.obsm["X_umap"].shape == (q_orig.n_obs, 2)
        assert np.isfinite(q_copy.obsm["X_umap"]).all()

        # 3. Explicit use_rep + embedding_method="pca" (with missing genes)
        adata_ref_pca = sc.read_h5ad(self.adata_ref_fp)
        sc.pp.neighbors(adata_ref_pca, use_rep="X_pca", random_state=0)
        sc.tl.umap(adata_ref_pca, random_state=0)

        q_use_rep = adata_query.copy()
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            sp.tl.ingest(q_use_rep, adata_ref_pca, use_rep="X_pca_harmony")
        assert "X_umap" in q_use_rep.obsm
        assert any("was used for query" in str(w.message) for w in caught)

        # Drop several reference genes from query to exercise _pca missing-gene handling
        keep_genes = adata_query.var_names[
            ~adata_query.var_names.isin(adata_ref_pca.var_names[:20])
        ]
        q_pca = adata_query[:, keep_genes].copy()
        sp.tl.ingest(q_pca, adata_ref_pca, embedding_method="pca")
        assert "X_pca" in q_pca.obsm
        assert q_pca.obsm["X_pca"].shape == (
            q_pca.n_obs,
            adata_ref_pca.varm["PCs"].shape[1],
        )
        assert np.isfinite(q_pca.obsm["X_pca"]).all()
