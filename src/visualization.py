"""LLM generated in full"""

import re

import numpy as np
import pandas as pd
import plotly.express as px

from scipy.sparse import csr_matrix
from sklearn.decomposition import TruncatedSVD

from .utils import get_bglb_wt
from .paths import REF_DIR, DATA_DIR

import json
from pathlib import Path
import shutil
import subprocess

AA_LIB = "ACDEFGHIKLMNPQRSTVWY"
pca_path = DATA_DIR / "protein_pca.html"

#ESMFOLD_URL = "https://api.esmatlas.com/foldSequence/v1/pdb/"


def show_manifold(
    good_mutants: pd.DataFrame,
    bad_mutants: pd.DataFrame,
    max_points: int = 30000,
) -> None:
    """
    Visualizes in-silico DMS using a 3D sequence-identity projection.

    X/Y: Two-dimensional sequence identity projection.
    Z: Thermostability advantage relative to WT.
    Color: Good vs. bad mutants.
    Surface: Nonlinear thin-plate spline fitted to mutant scores.
    """

    from scipy.interpolate import RBFInterpolator

    # Combine mutants and assign labels
    good = good_mutants.copy()
    bad = bad_mutants.copy()

    good["category"] = "Good"
    bad["category"] = "Bad"

    df = pd.concat([good, bad], ignore_index=True)

    if len(df) < 3:
        raise ValueError("At least three mutants are required.")

    if not np.isfinite(df["score"]).all():
        raise ValueError("Mutant scores must be finite.")

    # Recover WT sequence
    wt = get_bglb_wt()

    # Encode single mutations as sparse features
    rows = []
    cols = []

    for i, mutation in enumerate(df["seq"]):
        if mutation == "wt":
            continue

        match = re.fullmatch(r"([A-Z])(\d+)([A-Z])", mutation)

        if match is None:
            raise ValueError(
                f"Invalid mutation identifier: {mutation}"
            )

        aa_wt, position, aa_mut = match.groups()
        position = int(position) - 1

        if position < 0 or position >= len(wt):
            raise ValueError(f"Invalid mutation position: {mutation}")

        if wt[position] != aa_wt:
            raise ValueError(f"WT residue mismatch: {mutation}")

        if aa_mut not in AA_LIB:
            raise ValueError(f"Invalid amino acid: {aa_mut}")

        feature = position * len(AA_LIB) + AA_LIB.index(aa_mut)

        rows.append(i)
        cols.append(feature)

    # Sparse mutation identity matrix
    X = csr_matrix(
        (
            np.ones(len(rows), dtype=np.float32),
            (rows, cols),
        ),
        shape=(len(df), len(wt) * len(AA_LIB)),
    )

    # Reduce sequence identity to two dimensions
    svd = TruncatedSVD(n_components=2, random_state=42)
    coordinates = svd.fit_transform(X)

    df["PC1"] = coordinates[:, 0]
    df["PC2"] = coordinates[:, 1]

    # Prepare data for surface fitting
    # Average scores at identical PC1/PC2 coordinates
    surface_data = (
        df.groupby(["PC1", "PC2"], as_index=False)["score"]
        .mean()
    )

    if len(surface_data) < 3:
        raise ValueError(
            "Not enough unique PCA coordinates to fit a surface."
        )

    surface_coordinates = surface_data[
        ["PC1", "PC2"]
    ].to_numpy()

    surface_scores = surface_data["score"].to_numpy()

    # Fit nonlinear thin-plate spline surface
    surface_model = RBFInterpolator(
        surface_coordinates,
        surface_scores,
        kernel="thin_plate_spline",
        smoothing=0.05,
        neighbors=min(50, len(surface_data)),
    )

    # Generate grid covering the PCA projection
    pc1_range = np.linspace(
        df["PC1"].min(),
        df["PC1"].max(),
        80,
    )

    pc2_range = np.linspace(
        df["PC2"].min(),
        df["PC2"].max(),
        80,
    )

    PC1, PC2 = np.meshgrid(pc1_range, pc2_range)

    grid = np.column_stack([
        PC1.ravel(),
        PC2.ravel(),
    ])

    # Predict surface heights
    Z = surface_model(grid).reshape(PC1.shape)

    # Sample points for visualization
    if len(df) > max_points:
        good_sample = df[df["category"] == "Good"]
        bad_sample = df[df["category"] == "Bad"]

        good_n = min(len(good_sample), max_points // 2)
        bad_n = min(len(bad_sample), max_points - good_n)

        remaining = max_points - good_n - bad_n

        if remaining > 0:
            good_n += min(remaining, len(good_sample) - good_n)
            bad_n = max_points - good_n

        df = pd.concat(
            [
                good_sample.sample(n=good_n, random_state=42),
                bad_sample.sample(n=bad_n, random_state=42),
            ]
        )

    # 3D visualization
    fig = px.scatter_3d(
        df,
        x="PC1",
        y="PC2",
        z="score",
        color="category",
        color_discrete_map={
            "Good": "#2ca02c",
            "Bad": "#d62728",
        },
        hover_data=["seq", "score"],
        opacity=0.7,
        title="BglB Deep Mutational Scanning",
        labels={
            "PC1": "Sequence identity (component 1)",
            "PC2": "Sequence identity (component 2)",
            "score": "Thermostability advantage (ΔTM50)",
        },
    )

    # Add nonlinear fitted surface
    fig.add_surface(
        x=PC1,
        y=PC2,
        z=Z,
        opacity=0.4,
        colorscale="Viridis",
        showscale=False,
        name="Thin-plate spline surface",
        hoverinfo="skip",
    )

    fig.update_traces(
        marker=dict(size=3),
        selector=dict(type="scatter3d"),
    )

    fig.update_layout(
        scene=dict(
            xaxis_title="Sequence identity 1",
            yaxis_title="Sequence identity 2",
            zaxis_title="Thermostability advantage (ΔTM50)",
        ),
        legend_title="Mutant classification",
    )

    fig.write_html(pca_path)
    fig.show()


if __name__ == "__main__":
    """Testing"""
    good_mutants = pd.DataFrame({
        "seq": [
            "G12W", "D25W", "I40F", "I45W", "D55Y",
            "S78W", "I91F", "E100W", "G110W", "W120F"
        ],
        "score": [
            5.2, 4.8, 4.5, 4.3, 4.1,
            3.9, 3.7, 3.5, 3.3, 3.1
        ]
    })

    bad_mutants = pd.DataFrame({
        "seq": [
            "G12P", "D25P", "I40P", "I45P", "D55P",
            "S78P", "I91P", "E100P", "G110P", "W120P",
            "G130P", "D150P", "T175P", "G200P", "N220P"
        ],
        "score": [
            -5.2, -4.8, -4.5, -4.3, -4.1,
            -3.9, -3.7, -3.5, -3.3, -3.1,
            -2.9, -2.7, -2.5, -2.3, -2.1
        ]
    })
    show_manifold(good_mutants, bad_mutants)
