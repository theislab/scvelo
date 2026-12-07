import numpy as np
import pandas as pd

import matplotlib.pyplot as plt

from anndata import AnnData

import scvelo as scv


class TestProportions:
    def test_bar_labels_match_bars_for_integer_categories(self):
        # Categories start at 1 instead of 0 (see GitHub issue #1092)
        n_obs = 12
        rng = np.random.default_rng(0)
        adata = AnnData(rng.random((n_obs, 3)).astype(np.float32))
        adata.layers["spliced"] = rng.random((n_obs, 3)).astype(np.float32)
        adata.layers["unspliced"] = rng.random((n_obs, 3)).astype(np.float32)
        adata.obs["clusters"] = pd.Categorical(np.repeat([1, 2, 3], 4))

        _, ax = scv.pl.proportions(adata, groupby="clusters", show=False)
        try:
            bar_centers = sorted({p.get_y() + p.get_height() / 2 for p in ax.patches})
            text_positions = sorted({t.get_position()[1] for t in ax.texts})
            tick_labels = [t.get_text() for t in ax.get_yticklabels()]
        finally:
            plt.close("all")

        np.testing.assert_allclose(bar_centers, text_positions)
        assert tick_labels == ["1", "2", "3"]
