#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
File:    QualityControl_scRNAseq
Author:  davidR

Quality control for the scRNA-seq
"""
import pathlib
from datetime import datetime
import anndata as ad
from _utils import *

# Set paths
main_path = pathlib.Path("/Volumes/David-1TB/Hamza-young-old")
input_path = main_path / "Data"
matrix_path = "filtered_feature_bc_matrix"

results_path = main_path / "Results"
object_path = results_path / "Objects"
figure_path = results_path / "Figures"


# Variables
cutoff = 800
metrics_filename = f"metrics-QC-mouse-Hamza-corrected-{cutoff}_{datetime.today().strftime('%Y-%m-%d')}.txt"
metrics_path = results_path / metrics_filename

# Quality Control
for directory in os.listdir(input_path):
    if directory.startswith("."):
        continue
    quality_control(
        matrix=str(input_path / directory / matrix_path),
        metrics_path=str(metrics_path),
        object_path=str(object_path),
        object_name=directory + f"-{cutoff}_cutoff.h5ad",
        n_genes=cutoff,
        cut_mt=7.5

    )

# Integration
sample_keys, condition_key = "sample", "condition"
object_list = [f for f in os.listdir(object_path) if ".h5ad" in f and str(cutoff) in f]
adata_dict = {obj.split('-')[0]: sc.read_h5ad(os.path.join(object_path, obj)) for obj in object_list}
adata_concat = ad.concat(
    adata_dict.values(), label='sample', keys=adata_dict.keys(), index_unique='-', join='outer', fill_value=0
)
condition_metadata = {
    'mouse1': 'young', 'mouse2': 'young', 'mouse3': 'young', 'mouse5': 'old', 'mouse6': 'old'
}
adata_concat.obs['condition'] = [condition_metadata[s] for s in adata_concat.obs['sample'].tolist()]

sc.pp.highly_variable_genes(adata_concat)
adataIg = integration(
    adata_concat,
    'sample',
    ['sample', condition_key],
    figure_path,
    cutoff,
    Ugp=True,
    Qcp=True
)

sc.tl.leiden(adataIg, key_added='leiden_res0_3', resolution=0.3)
sc.tl.leiden(adataIg, key_added='leiden_res0_3', resolution=0.25)
umap_plot(adataIg, 'leiden_res0_3', 'Leiden Resolution 0.3', figure_path, 'Leiden-clustering-res0_3.png', True)
umap_plot(adataIg, 'leiden_res0_25', 'Leiden Resolution 0.25', figure_path, 'Leiden-clustering-res0_3.png', True)
write_to_h5ad(adataIg, object_path, 'hamza-integrated-800-cutoff.h5ad')

# Annotation
adataIg = sc.read_h5ad(os.path.join(object_path, 'hamza-integrated-250-cutoff.h5ad'))
sc.tl.rank_genes_groups(adataIg, 'leiden_res0_3', method='wilcoxon')
sc.pl.rank_genes_groups_dotplot(adataIg, groupby='leiden_res0_3', n_genes=5, key="rank_genes_groups", show=False)
plt.savefig(os.path.join(figure_path, 'Dotplot-leiden_res0_3_raw.png'), dpi=500, bbox_inches='tight')


markers_df = pd.read_csv('/Volumes/David-1TB/Hamza-young-old/Markers_EC.txt', sep='\t')
EC_marker_genes = {
    'EC_artery': markers_df.artery.tolist(),
    'EC_capillary': markers_df.capillary.tolist(),
    'EC_vein': markers_df.vein.tolist(),
    'EC_lymphatic': markers_df.lymphatic.tolist()
}
for cell, markers in EC_marker_genes.items():
    plot_markers(adataIg, markers,
                 figure_path, '{}_{}.png'.format(cell, datetime.today().strftime('%Y-%m-%d')), True)

clusters_name = {'0': 'Artery/Capillary-1',
                 '1': 'Artery/Capillary-2',
                 '2': 'Artery/Vein',
                 '3': 'Vein',
                 '4': 'Unknown',
                 '5': 'Lymphatic',
                 '6': 'Capillary-3',
                 '7': 'IMEC-like',
                 '8': 'Proliferative EC'
                 }
adataIg.obs['annotation_res0_25'] = [clusters_name[s] for s in adataIg.obs['leiden_res0_25'].tolist()]
umap_plot(adataIg, 'annotation_res0_25', 'Leiden 0.25 Resolution',
          figure_path, 'Leiden-clustering-annotated' + str(cutoff) + '.png', True)

write_to_h5ad(adataIg, object_path, 'Hamza-integrated-annotated.h5ad')
