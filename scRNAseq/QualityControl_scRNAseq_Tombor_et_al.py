#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
File:    QualityControl_scRNAseq_Tombor_et_al
Author:  davidR

"""

# Libraries
import os
import pathlib

from _utils import *
import anndata as ad
import scanpy as  sc
import pandas as pd
from datetime import datetime
import celltypist
from celltypist import models


# Global paths
main_path = pathlib.Path('/Volumes/David-1TB/single_cell_old_young/')

input_path = main_path / 'Data'
results_path = main_path / 'Results/'
object_path = results_path / 'Objects/'
figure_path = results_path / 'Figures/'

# Global variables
cutoff = 800

metrics_filename = f"metrics-QC-Mouse-OldVsYoung-SingleCell-{cutoff}_{datetime.today().strftime('%Y-%m-%d')}.txt"
metrics_path = os.path.join(results_path, metrics_filename)

# Quality Control
for directory in os.listdir(input_path):
    if directory.startswith('.'):
        continue
    quality_control(
        matrix= str(input_path / directory),
        metrics_path=str(metrics_path),
        object_path=str(object_path),
        object_name=directory + f'-{cutoff}_cutoff.h5ad',
        n_genes=cutoff
    )

# Integration
object_names = [d for d in os.listdir(object_path) if not d.startswith('.') and str(cutoff) in d]
adata_dict = {obj.split('-')[0]: sc.read_h5ad(os.path.join(object_path, obj)) for obj in object_names}
adata_concat = ad.concat(
    adata_dict.values(), label='sample', keys=adata_dict.keys(), index_unique='-', join='outer', fill_value=0
)
adata_concat.obs['condition'] = adata_concat.obs['sample'].str.split('_').str[0]
adata_concat.obs['sample'] = adata_concat.obs['sample'].str.split('_').str[1]
sc.pp.highly_variable_genes(adata_concat)
adataIg = integration(adata_concat, 'sample', ['sample', 'condition'], figure_path, cutoff, Ugp=True, Qcp=True)
sc.tl.leiden(adataIg, key_added='leiden_res0_3', resolution=0.3)

umap_plot(adataIg, 'leiden_res0_3','Leiden Resolution 0.3',
          figure_path, f'Leiden-Resolution-0_3-{cutoff}-cutoff.png', True)
write_to_h5ad(adataIg, object_path, f'old_and_young_integrated_{cutoff}_cutoff.h5ad')

# Annotation
adata = sc.read_h5ad(os.path.join(object_path, 'old_and_young_integrated_800_cutoff.h5ad'))
heart_model = models.Model.load(model='Healthy_Adult_Heart.pkl')  # Note is for human; there is no Mouse Model

adata_copy = adata.copy()
adata_copy.var_names = adata_copy.var_names.str.upper()

adata_copy.X = adata_copy.X.toarray()  # Leads to high memory usage
predictions_heart = celltypist.annotate(
    adata_copy, model=heart_model, majority_voting=True, over_clustering='leiden_res0_3'
)
predictions_heart_adata = predictions_heart.to_adata()
adata_copy.obs["celltypist_cell_label_coarse"] = predictions_heart_adata.obs.loc[adata_copy.obs.index, "majority_voting"]
adata_copy.obs["celltypist_conf_score_coarse"] = predictions_heart_adata.obs.loc[adata_copy.obs.index, "conf_score"]


mouse_markers_dict = {'Endothelial': ['Pecam', 'Kdr', 'Nos3', 'Cdh5', 'Tie2', 'Vwf', 'Ets1', 'Cd34', 'Vcam1'],
                      'EC-venous': ['Vwf', 'Ephb4', 'Lefty1', 'Lefty2', 'Flt4', 'Tie2', 'Emcn'],
                      'EC-arterial': ['Vwf', 'Efnb2', 'Nrp1', 'Gja5', 'Bmx', 'Notch1', 'Notch4', 'Notch5', 'Deltac',
                                      'Flk1', 'Tbx20', 'Alk1', 'Epas', 'Depp', 'Vegf'],
                      'EC-lymphatic': ['Prox1', 'Lyve1', 'Pdpn', 'Ccl20', 'Reln'],
                      'EC-endocard': ['Nfatc', 'Npr3', 'Pecam1', 'Cdh5', 'Etv2', 'Flk1'],
                      'EC-sinous-venosus': ['Apln'],
                      'Coronary EC': ['Fabp4', 'Ets1', 'Gata4', 'Cd31', 'Cdh5', 'Vwf'],
                      'SMC': ['Acta2', 'Tagln', 'Cnn1', 'Gata4', 'Gata6', 'Tgfb', 'Sm1', 'Sm2', 'Myh11'],
                      'Pericytes': ['Pdgfrb', 'Ng2', 'Stro1', 'Des', 'Cd248', 'Mcam', 'Cald1', 'Fn1', 'Col1', 'Col4',
                                    'Cd105', 'Cd146', 'Cd73'],
                      'Fibroblast': ['Vim', 'Timp1', 'Acta2', 'Fn1', 'Col3', 'Col1', 'Hsp47',
                                     'Fap', 'Pdgfra', 'Thy1', 'Pdgfrb'],
                      'Fibroblast-activated': ['Postn'],
                      'Neurons': ['Pax3', 'Tuj1', 'Neun', 'Nfm', 'Gad', 'Psd95', 'Vamp'],
                      'Neural-Progenitors': ['A2b5', 'Brg1', 'Cd168', 'Cd4', 'Troy', 'Hes5', 'Hud', 'Tbr1', 'Tbr2',
                                             'Pax6', 'Nk2'],
                      'Cadiomyocyte': ['Tnnt2', 'Tnni3', 'Myh7', 'Mybpc3', 'Ctnt', 'Tbx5', 'Irx4'],
                      'Cardiac-progenitor': ['Nkx2.5', 'Gata4', 'Tbx5', 'Isl1', 'Mef2c'],
                      'Conduction-Pacemarker': ['Hcn', 'Tbx18', 'Tbx3', 'Shox2', 'Cd166', 'Hcn4', 'Nkx2', 'Nkx3',
                                                'Nkx4', 'Nkx5'],
                      'B-cells': ['Cd79a', 'Cd69'],
                      'T-cells': ['Cd3d', 'Ptprc'],
                      'Monocytes-Macrophages': ['Cd14', 'Lyz2'],
                      'Mesothelial cells': ['Adgrd1', 'Cdh1', 'Calb2', 'Dpp4', 'Ano1', 'Gbp2', 'C1ra'],
                        }

for cell, markers in mouse_markers_dict.items():
    plot_markers(adata, markers, figure_path, f'UMAP-{cell}.png', True)

annotation_dict = {'0': 'Fibroblast-1',
                   '1': 'Fibroblast-2',
                   '2': 'EC-lymph+EC-coron',
                   '3': 'EC-venus+EC-art',
                   '4': 'T-cells',
                   '5': 'Monocytes-Macroph',
                   '6': 'Fibroblast-Activated',
                   '7': 'B-cells',
                   '8': 'Pericytes_SMC',
                   '9': 'Mesothelial cells',
                   '10': 'Unknown'}
adata.obs['Annotation'] = [annotation_dict[bc] for bc  in adata.obs['leiden_res0_3']]
adata.write(os.path.join(object_path, 'old_and_young-annotated.h5ad'))
