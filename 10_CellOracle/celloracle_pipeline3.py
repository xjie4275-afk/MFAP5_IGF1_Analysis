# ===============================
# Terminal version CellOracle script
# ===============================

import matplotlib
matplotlib.use("Agg")  # 必须在 import pyplot 之前

import os
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import celloracle as co
from matplotlib.backends.backend_pdf import PdfPages
from celloracle.applications import Gradient_calculator
from celloracle.applications import Oracle_development_module

# ===============================
# 工作目录
# ===============================

os.chdir("/public/home/oj0197/celloracle")

print("Loading oracle object...")
oracle = co.load_hdf5("wound.celloracle.oracle")
links = co.load_hdf5("wound.celloracle.links")

# ===============================
# 构建模拟模型
# ===============================

print("Preparing GRN model...")
links.filter_links()
oracle.get_cluster_specific_TFdict_from_Links(links_object=links)
oracle.fit_GRN_for_simulation(alpha=10, use_cluster_specific_TFdict=True)

# ===============================
# ATF5 Knockout simulation
# ===============================

print("Running TWIST1 KK simulation...")
oracle.simulate_shift(perturb_condition={'TWIST1': 0.0}, n_propagation=3)

oracle.estimate_transition_prob(
    n_neighbors=200,
    knn_random=True,
    sampled_fraction=1
)

oracle.calculate_embedding_shift(sigma_corr=0.05)

n_grid = 40
oracle.calculate_p_mass(smooth=0.8, n_grid=n_grid, n_neighbors=200)

min_mass = 7.4
oracle.calculate_mass_filter(min_mass=min_mass)

# ===============================
# 保存所有图到一个 PDF
# ===============================

print("Saving figures to PDF...")
scale_simulation = 6
scale_dev = 40
vm = 0.08

with PdfPages("TWIST1_KK_results.pdf") as pdf:

    # 1Simulation vector field
    fig, ax = plt.subplots(1, 2, figsize=[13, 6])
    oracle.plot_simulation_flow_on_grid(scale=scale_simulation, ax=ax[0])
    ax[0].set_title("TWIST1 KK Simulation Vector")

    oracle.plot_simulation_flow_random_on_grid(scale=scale_simulation, ax=ax[1])
    ax[1].set_title("Randomized Simulation Vector")

    pdf.savefig(fig)
    plt.close()


    # 2️Gradient calculation
    print("Calculating gradient...")
    gradient = Gradient_calculator(oracle_object=oracle, pseudotime_key="pseudotime")

    gradient.calculate_p_mass(smooth=0.8, n_grid=n_grid, n_neighbors=200)
    gradient.calculate_mass_filter(min_mass=min_mass)
    gradient.transfer_data_into_grid(args={"method": "polynomial", "n_poly":3})
    gradient.calculate_gradient()

    fig = gradient.visualize_results(scale=scale_dev, s=5)
    pdf.savefig(fig)
    plt.close()


    # 3Development comparison
    print("Calculating perturbation score...")
    dev = Oracle_development_module()

    dev.load_differentiation_reference_data(gradient_object=gradient)
    dev.load_perturb_simulation_data(oracle_object=oracle)

    dev.calculate_inner_product()
    dev.calculate_digitized_ip(n_bins=10)

    fig, ax = plt.subplots(1, 2, figsize=[12, 6])
    dev.plot_inner_product_on_grid(vm=vm, s=50, ax=ax[0])
    ax[0].set_title("Perturbation Score")

    dev.plot_inner_product_random_on_grid(vm=vm, s=50, ax=ax[1])
    ax[1].set_title("Randomized Perturbation Score")

    pdf.savefig(fig)
    plt.close()


    # 4️Overlay plot
    fig, ax = plt.subplots(figsize=[6, 6])
    dev.plot_inner_product_on_grid(vm=vm, s=50, ax=ax)
    oracle.plot_simulation_flow_on_grid(scale=scale_simulation, show_background=False, ax=ax)

    pdf.savefig(fig)
    plt.close()

print("All done!")
print("PDF saved as: TWIST1_KK_results.pdf")
