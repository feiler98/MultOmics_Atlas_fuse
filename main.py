# imports
# ----------------------------------------------------------------------------------------------------------------------
import utilTOSICA.preprocessing as uTp
import scanpy as sc
import numpy as np
from pathlib import Path
from scipy.sparse import csr_matrix
import urllib.request
import json
# ----------------------------------------------------------------------------------------------------------------------

def rand_split_adata_obs(obs_idx_list: list, chunk_size: int) -> list:
    shuffled_index = np.random.permutation(obs_idx_list)
    return [shuffled_index[i:i + chunk_size] for i in range(0, len(shuffled_index), chunk_size)]


def get_json_dict(json_file_path: (str | Path)) -> dict:
    """
    Parameters
    ----------
    json_file_path : str | Path
        Absolute-path of JSON file.

    Returns
    -------
    dict
        JSON file as dictionary.
    """

    if not Path(json_file_path).exists():
        raise FileExistsError("JSON File could not be found!")
    with open(json_file_path, 'r') as in_file:
        return json.load(in_file)


if __name__ == "__main__":
    out_dir = Path.cwd() / "benchFusion_out"
    out_dir.mkdir(exist_ok=True, parents=True)

    # retrieve h5ad GBM atlas (cell x gene)
    # https://cellxgene.cziscience.com/collections/999f2a15-3d7e-440b-96ae-2c806799c08c; retrieved 02.06.2026
    url = "https://datasets.cellxgene.cziscience.com/b07b7eb7-1613-4d5e-b7d1-1b19aada8534.h5ad"
    tag = "GBM_atlas"
    retrive_as_path = out_dir / f"{tag}.h5ad"
    urllib.request.urlretrieve(url, retrive_as_path)
    print(f"Dataset < {url} > has been retrieved as {retrive_as_path}")

    # import anndata
    adata = sc.read(retrive_as_path)
    # unique tags only!
    adata.obs_names_make_unique()
    adata.var_names_make_unique()
    adata.var["ensb_id"] = adata.var.index
    adata = uTp.var_idx_ensg_to_symbol(adata)

    # gene reduction by 10X flex protocol json file
    list_probe_genes = get_json_dict(Path(__file__).parent / "agKerl_fixed10X_probe_set.json")['probe_gene_set']
    list_interesect_genes = [gene for gene in list_probe_genes if gene in adata.var.index]
    adata = adata[:, list_interesect_genes]

    obs_new_celltags = [f"{t3} | {t1}" for t3, t1 in zip(list(adata.obs["annotation_level_3"]), list(adata.obs["annotation_level_1"]))]
    adata.obs["curated_cell_tag"] = obs_new_celltags

    dict_keep = uTp.reduce_cellclasses_by_cluster(adata, "curated_cell_tag", n_count_max=2000)
    list_keep = []
    for list_obs_class in dict_keep.values():
        list_keep.extend(list_obs_class)
    adata_red = adata.copy()[list_keep, :]
    # make X dense
    if type(adata_red.X) != np.ndarray:
        adata_red.X = csr_matrix.todense(adata_red.X.copy())
    adata_red.X = np.nan_to_num(adata_red.X.copy(), nan=0.0)
    adata_red.write(out_dir / "gbm_atlas_10Xflex_class2k.h5")
