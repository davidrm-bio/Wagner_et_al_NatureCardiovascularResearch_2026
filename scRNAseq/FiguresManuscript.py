#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
File:    FiguresManuscript
Author:  david

Module description here.
"""
import pathlib
import numpy as np
import pandas as pd
from scipy.stats import sem, mannwhitneyu
import scanpy as sc
import dotools_py as do
import matplotlib.pyplot as plt
import seaborn as sns
from dotools_py.pl._plot_utils import spine_format

figure_path = pathlib.Path("/mnt/davidr/ZMM_shared/DavidR/ForJulianW/LymphaticsPaper/")

adata = do.io.read_h5ad(
    "/mnt/davidr/scStorage/DavidR/Requests/ForHamza/single_cell_hamza_lukas/Results/Objects/scRNA_HamzaLukas_detailedAnnotation_300425.h5ad"
)
# From Rodriguez Morales et al. CircRes (2025)
sdata = do.io.read_h5ad('/media/Storage/DavidR/Objects_Submission/Visium_YoungOld_AgingProject_28August_Cleaned.h5ad')

# Vidal et al. JCI Insight (2019)
adata_vidal = do.io.read_h5ad("/mnt/davidr/scStorage/DavidR/Spatial/Xenium/PanelDesign/Results/Objects/Julian-Aging.h5ad")

adata_ecs = adata[adata.obs['annotation'].isin(['CapEC', 'ArtEC', 'EndoEC', 'VeinEC', 'LymphEC'])]
adata_ecs.X = adata_ecs.layers['logcounts'].copy()

# Figure 4a
do.pl.umap(
    adata_ecs, 'annotation', figsize=(5, 4), labels='annotation', title='Annotation',
    path=figure_path, filename='UMAP_annotation.svg'
) # UMAP showing the annotation of ECs only

# Figure 4b Dotplots showing the expression of marker genes
do.pl.dotplot(adata_ecs, 'condition', 'Cdh5', 'annotation',
              x_categories_order=['Young', 'Old'], figsize=(3, 4),
              y_categories_order=['ArtEC', 'CapEC', 'EndoEC', 'LymphEC', 'VeinEC'],
              path=figure_path, filename='3dDotplot_Cdh5.svg')
do.pl.dotplot(adata_ecs, 'condition', 'Lyve1', 'annotation',
              x_categories_order=['Young', 'Old'], figsize=(3, 4),
              y_categories_order=['ArtEC', 'CapEC', 'EndoEC', 'LymphEC', 'VeinEC'],
              path=figure_path, filename='3dDotplot_Lyve1.svg')
do.pl.dotplot(adata_ecs, 'condition', 'Prox1', 'annotation',
              x_categories_order=['Young', 'Old'], figsize=(3, 4),
              y_categories_order=['ArtEC', 'CapEC', 'EndoEC', 'LymphEC', 'VeinEC'],
              path=figure_path, filename='3dDotplot_Prox1.svg')

# Figure 4d Dotplot showing the mean expression of genes of interest
do.pl.dotplot(adata_ecs, 'condition', 'Il33', 'annotation',
              x_categories_order=['Young', 'Old'], figsize=(3, 4),
              y_categories_order=['ArtEC', 'CapEC', 'EndoEC', 'LymphEC', 'VeinEC'],
              path=figure_path, filename='3dDotplot_Il33.svg')

do.pl.dotplot(adata_ecs, 'condition', 'Cldn5', 'annotation',
              x_categories_order=['Young', 'Old'], figsize=(3, 4),
              y_categories_order=['ArtEC', 'CapEC', 'EndoEC', 'LymphEC', 'VeinEC'],
              path=figure_path, filename='3dDotplot_Cldn5.svg')

# Extract the Raw Data for figure 4d and 5c
# Il33
df = do.get.expr(adata_ecs, 'Il33', ['annotation', 'condition', "sample"])
df = df[df.annotation == 'LymphEC']
df['expm1(expr)'] = np.expm1(df['expr'])
# Mean
data_mean = df[['condition',"sample", 'expm1(expr)']].groupby(['condition', "sample"]).agg('mean').reset_index()
data_mean.columns = ['condition', "sample", 'mean']
data_mean= data_mean.dropna()
# SEM
data_sterr = df[['condition',"sample", 'expm1(expr)']].groupby(['condition', "sample"]).agg(sem).reset_index()
data_sterr.columns = ['condition',"sample", 'SEM']
data_sterr= data_sterr.dropna()
# Merge
data = pd.merge(data_mean, data_sterr, on='condition')
data['Log(mean)'] = np.log1p(data['mean'])
data['Log(sem)'] = np.log1p(data['SEM'])
data["gene"] = "Il33"
data["annotation"] = "LymphEC"
data = data[['condition', 'sample', 'annotation', 'mean', 'SEM', 'Log(mean)', 'Log(sem)', 'gene']]

# Ifng
df = do.get.expr(adata, 'Ifng', ['annotation', 'condition', "sample"])
df = df[df.annotation.isin(["T_cells", "NK"])]
df['expm1(expr)'] = np.expm1(df['expr'])
# Mean
data_mean = df[['condition',"sample", "annotation", 'expm1(expr)']].groupby(['condition', "sample", "annotation"]).agg('mean').reset_index()
data_mean.columns = ['condition', "sample", "annotation", 'mean']
data_mean_batch= data_mean.dropna()
# SEM
data_sterr = df[['condition',"sample",  "annotation",'expm1(expr)']].groupby(['condition', "sample",  "annotation"]).agg(sem).reset_index()
data_sterr.columns = ['condition',"sample", "annotation",'SEM']
data_sterr_batch= data_sterr.dropna()
# Merge
data2 = pd.merge(data_mean_batch, data_sterr_batch, on=['condition', "sample", "annotation"])
data2['Log(mean)'] = np.log1p(data2['mean'])
data2['Log(sem)'] = np.log1p(data2['SEM'])
data2["gene"] = "Ifng"

# Combine everything
data_total = pd.concat([data, data2])
data_total.to_excel(figure_path / "Table_Il33_Ifng_MeanSEM_OnBatch_scRNA_HamzaLukasT.xlsx", index=False)


# DGE using Mast
adata_lymph = adata[adata.obs.annotation == "LymphEC"].copy()
sc.pp.filter_genes(adata_lymph, min_cells=5)
df = do.tl.run_mast(adata_lymph, cond_key="condition", reference="Young", disease="Old")
print(df[df.GeneName == "Il33"])
adata_nk = adata[adata.obs.annotation == "NK"].copy()
sc.pp.filter_genes(adata_nk, min_cells=5)
df = do.tl.run_mast(adata_nk, cond_key="condition", reference="Young", disease="Old")
print(df[df.GeneName == "Ifng"])
adata_t = adata[adata.obs.annotation == "T_cells"].copy()
sc.pp.filter_genes(adata_t, min_cells=5)
df = do.tl.run_mast(adata_t, cond_key="condition", reference="Young", disease="Old")
print(df[df.GeneName == "Ifng"])


# Figure 5b
do.pl.umap(
    adata, "annotation", figsize=(6, 5), path=figure_path, filename="UMAP_Annot.pdf",
    title=""
) # UMAP showing the complete annotation
do.pl.umap(
    adata, "Ifng", figsize=(6, 5), path=figure_path, filename="UMAP_Ifng.pdf",
    title=""
) # UMAP showing the expression of Ifng

# Raw data for Figure 5d - Co-localization of T cells and LymphEC
df = sdata.obsm['c2l_prop'].copy()
df = df[['T_cells', 'LymphEC']].copy()

df.loc[df['T_cells'] < 0.01, 'T_cells'] = 0
df.loc[df['LymphEC'] < 0.01, 'LymphEC'] = 0
df['T'] = df['T_cells']
df['LEC'] = df['LymphEC']
df['T+LEC'] = df['LEC'] + df['T']
df.loc[(df['T+LEC'] == df['LEC']) | (df['T+LEC'] == df['T']), 'T+LEC'] = 0
sdata.obs['tmp'] = df['T+LEC']
sdata.obs['tmp_catg'] = ['both' if val !=0 else 'none' for val in sdata.obs.tmp]
df = sdata.obs[['tmp_catg', 'condition', 'sample']].value_counts().reset_index()
df = df[df.tmp_catg == 'both']
df.to_excel(figure_path / "Table_LymphEC_Tcells_CoLocCounts_PerSample.xlsx")

# Figure 5i
cm = do.get.subset(adata, "celltypes", "Cardiomiocytes")
ec = do.get.subset(adata, "celltypes", "ECs")
fb = do.get.subset(adata, "celltypes", "Fibroblasts")
ics = do.get.subset(adata, "celltypes", 'Dentritic Cells')

df_cm = do.tl.run_mast(cm, "condition",  reference="Young", disease="Old")
df_cm["celltypes"] = "Cardiomiocytes"
df_ec = do.tl.run_mast(ec, "condition", reference="Young", disease="Old")
df_ec["celltypes"] = "ECs"
df_fb = do.tl.run_mast(fb, "condition",  reference="Young", disease="Old")
df_fb["celltypes"] = "Fibroblasts"
df_ic = do.tl.run_mast(ics, "condition",  reference="Young", disease="Old")
df_ic["celltypes"] = "Dentritic Cells"
df = pd.concat([df_cm, df_ec, df_fb, df_ic])


df_filt = df[df.GeneName.isin(["Reln", "Apln", "Vegfc"])]
df_tmp = do.get.mean_expr(adata,[ "celltypes", "condition"], ["Reln", "Apln", "Vegfc"])
df_tmp = df_tmp.pivot(index=["gene", "celltypes"], columns="condition", values="expr")
df_tmp.columns = ["MeanExpr_Old", "MeanExpr_Young"]
df_tmp = df_tmp.reset_index()
df_tmp.columns = ["GeneName", "celltypes", "MeanExpr_Old", "MeanExpr_Young"]
df_filt = pd.merge(df_filt, df_tmp, on =["GeneName", "celltypes"])
df_filt.to_excel("/Users/david/Desktop/DGE_Vidal_et_al_OriginalAnnotation_MAST.xlsx", index=False)


genes = ["Vegfc", "Reln", "Apln"]
# P-vals come from the ExcelSheet where we tested Young Vs Old, is symetric, but
# we want to indicate where it is significantly upregulated. For ECs everything is
# downregulated in aging, so we put 1 to have the stats in young
mast_pvals = pd.DataFrame(
    [[0.001219238, 0.769833038, 0.71084287], [1,1, 1]], index=["Young", "Old"], columns=["Vegfc", "Reln", "Apln"],
)
do.pl.heatmap(
    ec, group_by="condition", features=genes, add_stats=True, groups_order=["Young", "Old"], df_pvals=mast_pvals,
    legend_title="LogMean(nUMI)\nin condition", title="Endothelial Cells", title_fontproperties={"weight":"bold"},
    path="/Volumes/ZMM_shared/DavidR/ForJulianW/LymphaticsPaper/Reln_Apln_Vegfc",
    filename="Heatmap_RelnAplnVegfc_ECs_withMastPvals.pdf"
)

mast_pvals = pd.DataFrame(
    [[1, 1, 1], [1,1, 1]], index=["Young", "Old"], columns=["Vegfc", "Reln", "Apln"],
)
do.pl.heatmap(
    ics, group_by="condition", features=genes, add_stats=True, groups_order=["Young", "Old"], df_pvals=mast_pvals,
    legend_title="LogMean(nUMI)\nin condition", title="Immune Cells", title_fontproperties={"weight":"bold"},
    path="/Volumes/ZMM_shared/DavidR/ForJulianW/LymphaticsPaper/Reln_Apln_Vegfc",
    filename="Heatmap_RelnAplnVegfc_ICs_withMastPvals.pdf"
)

mast_pvals = pd.DataFrame(
    [[0.009162187, 1, 1], [1,6.5804E-11, 1]], index=["Young", "Old"], columns=["Vegfc", "Reln", "Apln"],
)
do.pl.heatmap(
    cm, group_by="condition", features=genes, add_stats=True, groups_order=["Young", "Old"], df_pvals=mast_pvals,
    legend_title="LogMean(nUMI)\nin condition", title="Cardiomyocytes", title_fontproperties={"weight":"bold"},
    path="/Volumes/ZMM_shared/DavidR/ForJulianW/LymphaticsPaper/Reln_Apln_Vegfc",
    filename="Heatmap_RelnAplnVegfc_CM_withMastPvals.pdf"
)


# Supplementary Figure 1d Check LymphECs in the HHA
lv = do.io.read_h5ad(
    '/mnt/davidr/scStorage/DavidR/Spatial/Visium/Results/Revision/Objects/visium-OCT_LV_lognormalised.h5ad')
lv.obs['age'] = lv.obs['age'].str.replace('-', '_')
vmax = np.percentile(lv.obs['EC8_ln'], 99)
for batch in lv.obs.sangerID.unique():
    sdata = do.utility.select_slide(lv, batch, 'sangerID')
    samplename = sdata.obs['sangerID'].unique()[0] + '_Age_' + sdata.obs['age'].unique()[0]

    fig, axs = plt.subplots(1, 1, figsize=(5, 6))
    ax = sc.pl.spatial(
        sdata, color='EC8_ln', show=False, size=1.5, title='LymphEC', ax=axs,
        colorbar_loc=None, vmax=vmax
    )[0]
    spine_format(ax, 'SP')
    cbar_ax = fig.add_axes([0.8, .1, 0.15, 0.03])  # Position [left, bottom, width, height]
    norm = plt.Normalize(vmin=-2.5, vmax=2.5)
    sm = plt.cm.ScalarMappable(cmap='Reds', norm=norm)
    sm.set_array([])
    cbar = fig.colorbar(sm, cax=cbar_ax, orientation='horizontal')
    cbar.ax.set_title('Proportion', fontweight='bold', loc='left', fontsize=12)
    cbar.set_ticks([-2.5, 2.5])
    cbar.set_ticklabels(['Min', 'Max'], fontweight='bold')
    cbar.ax.grid(False)
    plt.savefig(f'/mnt/davidr/ZMM_shared/DavidR/ForJulianW/LymphaticsPaper/Human/SP_LeftVentricle_{samplename}.pdf')

# Left Ventricle
df = pd.DataFrame(lv.obsm['prop']['EC8_ln']) * 100 # Show as Percentage
df['age'] = lv.obs['age'].copy()
_, p = mannwhitneyu(df[df['age'] == '60-65']['EC8_ln'], df[df['age'] == '65-70']['EC8_ln'])

fig, axs = plt.subplots(1, 1, figsize=(4, 5))
bx = sns.boxplot(df, x='age', y='EC8_ln', showfliers=False, palette={'60-65': 'sandybrown', '65-70': 'lightsteelblue'})
plotter = do.pl.StatsPlotter(
    bx, 'age', 'EC8_ln', '60-65', ['65-70'],[p], kind='box', txt='p = ')
plotter.plot_stats()
bx.set_xlabel('')
bx.set_ylabel('LymphEC Percentage (%)\nper spot')
bx.set_xticklabels(bx.get_xticklabels(), fontweight='bold', fontsize=14)
bx.set_yticklabels(bx.get_yticklabels(), fontsize=14)
bx.set_title('Left ventricle')
plt.savefig(figure_path / 'Boxplot_LymphECProportion_HumanHeartAtlasLV.pdf', bbox_inches='tight')



# Supplementary Data Table DGE of Lymphatics
lymphatics = adata[adata.obs.annotation_res0_3 == 'EC-lymphatic']
sc.tl.rank_genes_groups(lymphatics, groupby='condition', method='wilcoxon', tie_correct=True, pts=True)
data = sc.get.rank_genes_groups_df(lymphatics, group='old')
data.index = data.names
df_averg = do.get.mean_expr(lymphatics, group_by='condition', feature=data.names, out_format='wide')
df_averg.columns = ['MeanExpr_Old', 'MeanExpr_Young']

# Add Uniprot Annotation
uniprot = pd.read_excel('/mnt/davidr/scStorage/DavidR/Uniprot_DataBase_Mice_September2024.xlsx').set_index('Unnamed: 0')
uniprot = uniprot[uniprot.index.isin(data.names)]
uniprot = uniprot[['Function', 'Tissue specificity']]
uniprot['Uniprot_Function'] = uniprot['Function'].str.split('FUNCTION: ').str[-1]
uniprot['Uniprot_Tisuee_Specificity'] = uniprot['Tissue specificity'].str.split('TISSUE SPECIFICITY: ').str[-1]
uniprot = uniprot[['Uniprot_Function','Uniprot_Tisuee_Specificity' ]]

annot = pd.concat([data, df_averg, uniprot], axis=1)
annot['gene'] = annot['names']
annot_filt = annot[['gene', 'scores', 'MeanExpr_Old', 'MeanExpr_Young', 'logfoldchanges',
                    'pvals', 'pvals_adj', 'pct_nz_group', 'pct_nz_reference',
                    'Uniprot_Function', 'Uniprot_Tisuee_Specificity']]
# Exclude Ribosomal and Mitochondrial genes
rm_genes = annot_filt.gene[annot_filt.gene.str.startswith(('mt-', 'Rps', 'Rpl'))]
annot_filt = annot_filt[~annot_filt.gene.isin(rm_genes)]

annot_filt.to_excel("/mnt/davidr/scStorage/DavidR/Requests/ForHamza/single_cell_hamza_lukas/Tables/241116_DGE_LymphaticsAging_LukasTHamza_WithAnnotations.xlsx", index=False)


