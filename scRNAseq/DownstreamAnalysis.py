#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
File:    DownstreamAnalysis
Author:  davidR
"""
import os
import pathlib

from _utils import *
import scanpy as sc
import scanpy.external as sce
import anndata as ad

# Paths
main_path = pathlib.Path('/Volumes/David-1TB/')
object_path = main_path / 'Hamza-and-youngOld/Results/' / 'Objects/'
figure_path = main_path / 'Hamza-and-youngOld/Results/' / 'Figures/'
table_path = main_path / 'Hamza-and-youngOld/Results/' / 'Tables'

main_ec = main_path / 'Hamza-young-old/'
results_ec = main_ec / 'Results/'
object_ec = results_ec / 'Objects/'

main_yo = main_path / 'single_cell_old_young/'
results_yo = main_yo / 'Results/'
object_yo = results_yo / 'Objects/'



# Load Data
cutoff = 800
dict_of_adata = {}
for ads in os.listdir(object_ec):
    if str(cutoff) not in ads and '.h5ad' not in ads or 'integrated' in ads:
        continue
    dict_of_adata[ads.split('_')[0]] = sc.read_h5ad(os.path.join(object_ec, ads))
for ads in os.listdir(object_yo):
    if str(cutoff) not in ads and '.h5ad' not in ads or 'integrated' in ads:
        continue
    dict_of_adata[ads.split('-')[0]] = sc.read_h5ad(os.path.join(object_yo, ads))

adata_concat = ad.concat(
    dict_of_adata.values(), label='sample', keys=dict_of_adata.keys(),
    index_unique='-', join='outer', fill_value=0
)

# Add metadata
condition_metadata = {
    'mouse1': 'young', 'mouse2': 'young', 'mouse3': 'young',
    'mouse4': 'old', 'mouse5': 'old', 'mouse6': 'old'
}

condition_column = []
sample_column = []
for s in adata_concat.obs['sample'].tolist():
    if 'mouse' not in s:
        condition_column.append(s.split('_')[0])
        sample_column.append(s.split('_')[1])
    else:
        condition_column.append(condition_metadata[s.split('-')[0]])
        sample_column.append(s.split('-')[0])
adata_concat.obs['condition'] = condition_column
adata_concat.obs['sample'] = sample_column



# Integration
sc.pp.highly_variable_genes(adata_concat)
adataIg = integration(
    adata_concat, 'sample', ['sample', 'condition'],
    figure_path, str(cutoff) + '-Hamza-and-YoungOld-' + str(cutoff),
    Ugp=False, Qcp=True
)
sc.tl.leiden(adataIg, key_added='leiden_res0_3', resolution=0.3)
umap_plot(adataIg, 'leiden_res0_3', 'Leiden Resolution 0.3', figure_path,
          'Leiden-clustering-Hamza-and-YoungOld.png', True)
write_to_h5ad(adataIg, object_path, 'Hamza-and-YoungOld-Integrated.h5ad')

# Plot Markers
adataIg = sc.read_h5ad(os.path.join(object_path, 'Hamza-and-YoungOld-Integrated.h5ad'))

# Dotplot of markers
sc.tl.rank_genes_groups(adataIg, 'leiden_res0_3', method='wilcoxon')
sc.pl.rank_genes_groups_dotplot(adataIg, groupby='leiden_res0_3', n_genes=5, key="rank_genes_groups", show=False)
plt.savefig(os.path.join(figure_path, 'Dotplot-leiden_res0_3_raw.png'), dpi=500)

dict_of_markers = {
    'Fibroblasts': ['Bgn', 'Pdgfra', 'Mgp', 'Col1a1'],
    'Monocytes_Macrophages': ['Cd14', 'Lyz2'],
    'EC': ['Lyve1', 'Sox17', 'Cd93', 'Cdh5', 'Emcn', 'Esam', 'Prox1', 'Gpihb1', 'Pecam1', 'H19', 'Vwf'],
    'SMC': ['Acta2', 'Myl9'],
    'Den': ['Cd48', 'Cd209a'],
    'TC': ['Cd3d', 'Ptprc'],  # T cell
    'BC': ['Cd79a', 'Cd69'],  # B cell
}
for cell, markers in dict_of_markers.items():
    plot_markers(adataIg, markers,
                 figure_path, '{}_{}.png'.format(cell, datetime.today().strftime('%Y-%m-%d')), True)

markers_df = pd.read_csv('/Volumes/David-1TB/Hamza-young-old/Data/Markers_EC.txt', sep='\t')
EC_marker_genes = {
    'EC_artery': markers_df.artery.tolist(),
    'EC_capillary': markers_df.capillary.tolist(),
    'EC_vein': markers_df.vein.tolist(),
    'EC_lymphatic': markers_df.lymphatic.tolist()
}
for cell, markers in EC_marker_genes.items():
    plot_markers(adataIg, markers,
                 figure_path, '{}_{}.png'.format(cell, datetime.today().strftime('%Y-%m-%d')), True)

# Annotation 1st version
clusters_name = {'0': 'EC-Artery-Capillary1',
                 '1': 'EC-Artery-Capillary2',
                 '2': 'Fibroblasts',
                 '3': 'EC-Vein',
                 '4': 'Immune-cells1',
                 '5': 'SMC',
                 '6': 'Immune-cells2',
                 '7': 'EC-lymphatic',
                 '8': 'EC-Artery-Capillary3',
                 '9': 'Unknown'
                 }
adataIg.obs['annotation_res0_3'] = [clusters_name[s] for s in adataIg.obs['leiden_res0_3'].tolist()]
umap_plot(adataIg, 'annotation_res0_3', 'Leiden 0.3 Resolution',
          figure_path, 'Leiden-clustering-annotated.png', True)
adataIg.write(os.path.join(object_path, 'Hamza-and-YoungOld-Integrated-Annotated.h5ad'))


# DGE
for cluster in set(adataIg.obs['annotation_res0_3']):
    # Create subset
    subset = adataIg[adataIg.obs['annotation_res0_3'] == cluster]
    # Rank genes
    sc.tl.rank_genes_groups(subset, 'condition', method='wilcoxon', key_added=cluster)
    subset_table = generate_results(subset, cluster)
    subset_table.to_csv(os.path.join(table_path, 'DGE-young-vs-old-' + cluster + '.csv'), sep='\t')



# Refine annotation for manuscript
adata = sc.read_h5ad(object_path / 'Hamza-and-YoungOld-Integrated-Annotated.h5ad')
adata.obs['annotation'] = adata.obs['leiden_res0_3'].copy()


# Immune cells
ic = adata[adata.obs.leiden_res0_3.isin(['4', '6'])]
sc.pp.highly_variable_genes(ic)
sc.pp.pca(ic)
sce.pp.harmony_integrate(ic, key='sample', max_iter_harmony=20)
sce.pp.bbknn(ic, batch_key='sample', use_rep='X_pca_harmony')
sc.tl.umap(ic)
sc.tl.leiden(ic, flavor='igraph', n_iterations=2, directed=False, resolution=0.3)
ic = automatic_annotation(ic, 'leiden')
sc.pl.umap(ic, color=['sample', 'leiden', 'condition', 'autoAnnot'])
sc.pl.dotplot(ic, var_names=['Cd79a', 'Cd3e', 'Lyve1', 'Ccr2', 'Cd68', 'Klrk1'], groupby='leiden')

ic.obs['annotation'] = ic.obs.leiden.map({
    '0': 'MP', '1': 'B_cells', '2': 'T_cells', '3': 'B_cells',  '4': 'MP_recruit',
    '5': 'MP_recruit',  '6': 'T_cells', '7': 'MP_recruit', '8': 'NK', '9': 'T_cells',
    '10': 'T_cells', }
)
transfer_labels(adata, ic, 'annotation', 'annotation', ['4', '6'])

# Fibroblasts
fb = adata[adata.obs.leiden_res0_3.isin(['2'])]
sc.pp.highly_variable_genes(fb)
sc.pp.pca(fb)
sce.pp.harmony_integrate(fb, key='sample', max_iter_harmony=20)
sce.pp.bbknn(fb, batch_key='sample', use_rep='X_pca_harmony')
sc.tl.umap(fb)
sc.tl.leiden(fb, flavor='igraph', n_iterations=2, directed=False, resolution=0.3)
fb = automatic_annotation(fb, 'leiden')
sc.pl.umap(fb, color=['sample', 'leiden', 'condition', 'autoAnnot'])
sc.pl.dotplot(fb, var_names=['Postn', 'Acta2', 'Pdgfra', 'Cadm2'], groupby='leiden')

fb.obs['annotation'] = fb.obs.leiden.map({
    '0': 'Fibroblasts', '1': 'Fibroblasts', '2': 'Neural', '3': 'Fibro_activ'}
)
transfer_labels(adata, fb, 'annotation', 'annotation',['2'])

# Mural cells
mc = adata[adata.obs.leiden_res0_3.isin(['5'])]
sc.pp.highly_variable_genes(mc)
sc.pp.pca(mc)
sce.pp.harmony_integrate(mc, key='sample', max_iter_harmony=20)
sce.pp.bbknn(mc, batch_key='sample', use_rep='X_pca_harmony')
sc.tl.umap(mc)
sc.tl.leiden(mc, flavor='igraph', n_iterations=2, directed=False, resolution=0.3)
mc = automatic_annotation(mc, 'leiden')
sc.pl.umap(mc, color=['sample', 'leiden', 'condition', 'autoAnnot'])
sc.pl.dotplot(mc, var_names=['Tagln', 'Acta2', 'Pdgfrb', 'Rgs5', 'Sema3g'], groupby='leiden')

mc.obs['annotation'] = mc.obs.leiden.map({
    '0': 'SMC', '1': 'SMC', '2': 'SMC',  '3': 'Pericytes', '4': 'SMC'})
transfer_labels(adata, mc, 'annotation', 'annotation',['5'])

# ECs cells
ec = adata[adata.obs.leiden_res0_3.isin(['0', '1', '3', '8', '7'])]
sc.pp.highly_variable_genes(ec)
sc.pp.pca(ec)
sce.pp.harmony_integrate(ec, key='sample', max_iter_harmony=20)
sce.pp.bbknn(ec, batch_key='sample', use_rep='X_pca_harmony')
sc.tl.umap(ec)
sc.tl.leiden(ec, flavor='igraph', n_iterations=2, directed=False, resolution=1)
ec = automatic_annotation(ec, 'leiden')
sc.pl.umap(ec, color=['condition', 'leiden', 'autoAnnot'])
sc.pl.dotplot(ec, var_names=['Sema3g', 'Vwf', 'Npr3', 'Rgcc', 'Mmrn1', 'Nr2f2'], groupby='leiden')

ec.obs['annotation'] = ec.obs.leiden.map({
    '0': 'CapEC', '1': 'CapEC',  '2': 'CapEC', '3': 'CapEC', '4': 'VeinEC',
    '5': 'CapEC', '6': 'ArtEC', '7': 'CapEC','8': 'CapEC','9': 'ArtEC',
    '10': 'EndoEC', '11': 'CapEC','12': 'LymphEC',})
transfer_labels(adata, ec, 'annotation', 'annotation',['0', '1', '3', '8', '7'])
adata.obs['annotation'] = adata.obs['annotation'].str.replace('9', 'Epi_cells')
adata.obs['condition'] = adata.obs['condition'].map({'young': 'Young', 'old': 'Old'})
adata.write(object_path / 'scRNA_HamzaLukas_detailedAnnotation_300425.h5ad')



