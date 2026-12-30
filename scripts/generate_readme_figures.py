#!/usr/bin/env python3
"""Generate the SVG figures used in the FACET README."""

from __future__ import annotations

import argparse
import sys
import tempfile
from itertools import combinations, permutations, product
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from ase import Atoms
from ase.build import bulk
from ase.io import read
from matplotlib.patches import Circle, FancyBboxPatch, Rectangle

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from facet.core import GenerateConfig, generate_slabs  # noqa: E402

INK = "#102a43"
MUTED = "#52606d"
GRID = "#d9e2ec"
CARD = "#f7fafc"
LAYER_COLORS = ["#1f4e79", "#2f78b5", "#56a9dc", "#9bd3ef"]
FIXED = "#1f4e79"
RELAXED = "#d97706"
ELEMENT_COLORS = {"Sr": "#2a9d8f", "Ti": "#3b6ea8", "O": "#d95f5f"}
ELEMENT_RADII = {"Sr": 150, "Ti": 105, "O": 52}
FACET_COLORS = {"111": "#2a9d8f", "100": "#e0a458", "110": "#3b6ea8"}
FACET_ENERGIES = {
    (1, 1, 1): 1.00,
    (1, 0, 0): 1.05,
    (1, 1, 0): 1.15,
}
FACET_STYLE = {
    (1, 1, 1): ("#177e72", "#2a9d8f"),
    (1, 0, 0): ("#b8791a", "#e0a458"),
    (1, 1, 0): ("#2c5585", "#6f9fd1"),
}


def _hkl_label(hkl) -> str:
    return "(" + "".join(str(int(index)) for index in hkl) + ")"


def _save(fig, path: Path, preview_dir: Path | None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, format="svg", bbox_inches="tight", facecolor="white")
    if preview_dir is not None:
        preview_dir.mkdir(parents=True, exist_ok=True)
        fig.savefig(
            preview_dir / f"{path.stem}.png",
            dpi=170,
            bbox_inches="tight",
            facecolor="white",
        )
    plt.close(fig)


def _layer_indices(atoms: Atoms, tolerance: float = 0.35):
    z = atoms.positions[:, 2]
    unique = []
    for value in np.sort(z):
        if not unique or value - unique[-1] > tolerance:
            unique.append(value)
    levels = np.asarray(unique)
    indices = np.argmin(np.abs(z[:, None] - levels[None, :]), axis=1)
    return indices, levels


def _card(ax, x, y, width, height, facecolor=CARD, edgecolor=GRID, radius=0.02):
    patch = FancyBboxPatch(
        (x, y),
        width,
        height,
        boxstyle=f"round,pad=0.012,rounding_size={radius}",
        linewidth=0.9,
        edgecolor=edgecolor,
        facecolor=facecolor,
        transform=ax.transAxes,
        clip_on=False,
        zorder=0,
    )
    ax.add_patch(patch)
    return patch


def _dot(ax, x, y, color, radius=0.014, edgecolor="white"):
    dot = Circle(
        (x, y),
        radius,
        transform=ax.transAxes,
        facecolor=color,
        edgecolor=edgecolor,
        linewidth=0.8,
        clip_on=False,
        zorder=3,
    )
    ax.add_patch(dot)


def _miller_gallery(output_dir: Path, preview_dir: Path | None) -> None:
    copper = bulk("Cu", "fcc", a=3.615, cubic=True)
    hkls = [(1, 0, 0), (1, 1, 0), (1, 1, 1), (2, 1, 1)]
    bands = [(0.28, -32), (0.32, -32), (0.36, -32), (0.62, -24)]

    fig, axes = plt.subplots(1, 4, figsize=(11.6, 3.55), dpi=160)
    fig.patch.set_facecolor("white")
    fig.subplots_adjust(left=0.015, right=0.985, top=0.77, bottom=0.14, wspace=0.03)

    with tempfile.TemporaryDirectory() as temporary:
        root = Path(temporary)
        result = generate_slabs(
            copper,
            hkls,
            root,
            GenerateConfig(
                layers=4,
                vacuum=8.0,
                supercell_a=2,
                supercell_b=2,
                relax_top_layers=2,
            ),
        )
        records = {tuple(record["hkl"]): record for record in result.records}

        for ax, hkl, (tilt, azimuth_degrees) in zip(axes, hkls, bands):
            record = records[tuple(hkl)]
            atoms = read(root / record["poscar"])
            positions = atoms.positions
            layer_index, _ = _layer_indices(atoms)
            azimuth = np.deg2rad(azimuth_degrees)
            horizontal = positions[:, 0] * np.cos(azimuth) - positions[
                :, 1
            ] * np.sin(azimuth)
            depth = positions[:, 0] * np.sin(azimuth) + positions[
                :, 1
            ] * np.cos(azimuth)
            vertical = positions[:, 2] + tilt * depth
            order = np.argsort(depth)
            colors = [
                LAYER_COLORS[int(index) % len(LAYER_COLORS)] for index in layer_index
            ]

            ax.scatter(
                horizontal[order],
                vertical[order],
                s=112,
                c=[colors[index] for index in order],
                edgecolors="white",
                linewidths=0.55,
                alpha=0.96,
                zorder=3,
            )
            span_x = max(np.ptp(horizontal), 1.0)
            span_y = max(np.ptp(vertical), 1.0)
            ax.set_xlim(
                horizontal.min() - 0.08 * span_x,
                horizontal.max() + 0.08 * span_x,
            )
            ax.set_ylim(
                vertical.min() - 0.16 * span_y,
                vertical.max() + 0.16 * span_y,
            )
            ax.set_aspect("equal", adjustable="box")
            ax.set_anchor("N")
            ax.axis("off")
            ax.set_title(
                _hkl_label(hkl),
                color=INK,
                fontsize=16,
                fontweight="bold",
                pad=6,
            )
            ax.text(
                0.5,
                -0.02,
                f"{record['natoms']} atoms · "
                f"{record['geometry']['surface_area_angstrom2']:.1f} Å² cell",
                transform=ax.transAxes,
                ha="center",
                va="top",
                fontsize=8.2,
                color=MUTED,
            )

    fig.suptitle(
        "One bulk crystal, four surface orientations",
        color=INK,
        fontsize=19,
        fontweight="bold",
        y=0.985,
    )
    fig.text(
        0.5,
        0.018,
        "fcc Cu · 4 atomic layers · 2×2 lateral supercell · layers colored "
        "bottom → top · slabs generated by FACET",
        ha="center",
        va="bottom",
        color=MUTED,
        fontsize=8.6,
    )
    _save(fig, output_dir / "miller-gallery.svg", preview_dir)


def _slab_anatomy(output_dir: Path, preview_dir: Path | None) -> None:
    copper = bulk("Cu", "fcc", a=3.615, cubic=True)
    with tempfile.TemporaryDirectory() as temporary:
        root = Path(temporary)
        result = generate_slabs(
            copper,
            [(1, 1, 0)],
            root,
            GenerateConfig(
                layers=4,
                vacuum=8.0,
                supercell_a=3,
                supercell_b=1,
                relax_top_layers=2,
            ),
        )
        record = result.records[0]
        atoms = read(root / record["poscar"])
        geometry = record["geometry"]
        layer_index, levels = _layer_indices(atoms)
        n_layers = len(levels)
        relaxed_from = n_layers - 2

    fig = plt.figure(figsize=(10.2, 4.5), dpi=160)
    fig.patch.set_facecolor("white")
    grid = fig.add_gridspec(
        1,
        2,
        width_ratios=[1.22, 1.0],
        left=0.035,
        right=0.975,
        top=0.78,
        bottom=0.11,
        wspace=0.10,
    )
    ax = fig.add_subplot(grid[0, 0])
    ax_info = fig.add_subplot(grid[0, 1])
    ax_info.axis("off")

    positions = atoms.positions
    cell_a = float(atoms.cell.lengths()[0])
    cell_b = float(atoms.cell.lengths()[1])
    cell_c = float(atoms.cell.lengths()[2])
    z_min = float(positions[:, 2].min())
    z_max = float(positions[:, 2].max())
    horizontal = positions[:, 0] + 0.32 * positions[:, 1]
    x_min = float(horizontal.min())
    x_max = float(horizontal.max())

    slab_height = z_max - z_min
    ax.add_patch(
        Rectangle(
            (x_min - 0.25, z_min - 0.35),
            (x_max - x_min) + 0.5,
            slab_height + 0.7,
            facecolor="#edf4fa",
            edgecolor="none",
            zorder=0,
        )
    )
    ax.add_patch(
        Rectangle(
            (x_min - 0.25, 0.0),
            (x_max - x_min) + 0.5,
            z_min,
            facecolor="#f8fafc",
            edgecolor="none",
            zorder=0,
        )
    )
    ax.add_patch(
        Rectangle(
            (x_min - 0.25, z_max),
            (x_max - x_min) + 0.5,
            cell_c - z_max,
            facecolor="#f8fafc",
            edgecolor="none",
            zorder=0,
        )
    )
    for boundary in (0.0, cell_c):
        ax.axhline(boundary, color=GRID, linewidth=0.9, linestyle=(0, (4, 4)), zorder=1)
    ax.vlines(
        [x_min - 0.25, x_max + 0.25],
        0.0,
        cell_c,
        color=GRID,
        linewidth=0.9,
        linestyle=(0, (4, 4)),
        zorder=1,
    )

    order = np.argsort(positions[:, 1])
    for index in order:
        relaxed = int(layer_index[index]) >= relaxed_from
        ax.scatter(
            horizontal[index],
            positions[index, 2],
            s=150,
            c=RELAXED if relaxed else FIXED,
            edgecolors="white",
            linewidths=0.7,
            zorder=4,
        )

    arrow_x = x_max + 0.75
    ax.annotate(
        "",
        xy=(arrow_x, z_max + 0.18),
        xytext=(arrow_x, z_min - 0.18),
        arrowprops=dict(
            arrowstyle="<->",
            color=INK,
            linewidth=1.0,
            shrinkA=0,
            shrinkB=0,
        ),
        zorder=5,
    )
    ax.text(
        arrow_x + 0.22,
        (z_min + z_max) / 2,
        "atomic thickness · "
        f"{geometry['atomic_thickness_angstrom']:.2f} Å · {n_layers} layers",
        color=INK,
        fontsize=8.6,
        va="center",
        ha="left",
        rotation=90,
    )

    vacuum_x = x_min - 0.72
    half_vacuum = z_min
    for y0, y1 in ((0.0, z_min), (z_max, cell_c)):
        ax.annotate(
            "",
            xy=(vacuum_x, y1),
            xytext=(vacuum_x, y0),
            arrowprops=dict(
                arrowstyle="<->",
                color=MUTED,
                linewidth=0.9,
                shrinkA=0,
                shrinkB=0,
            ),
            zorder=5,
        )
    ax.text(
        vacuum_x - 0.18,
        half_vacuum / 2,
        f"vacuum\n{half_vacuum:.1f} Å",
        color=MUTED,
        fontsize=8.2,
        ha="right",
        va="center",
        linespacing=1.2,
    )
    ax.text(
        vacuum_x - 0.18,
        (z_max + cell_c) / 2,
        f"vacuum\n{half_vacuum:.1f} Å",
        color=MUTED,
        fontsize=8.2,
        ha="right",
        va="center",
        linespacing=1.2,
    )

    ax.set_xlim(vacuum_x - 1.55, arrow_x + 2.15)
    ax.set_ylim(-0.1, cell_c + 0.1)
    ax.set_aspect("equal", adjustable="box")
    ax.axis("off")
    ax.text(
        0.0,
        1.035,
        "Cu(110) side view",
        transform=ax.transAxes,
        color=INK,
        fontsize=13,
        fontweight="bold",
        ha="left",
    )

    _card(ax_info, 0.0, 0.64, 1.0, 0.31)
    ax_info.text(
        0.045,
        0.885,
        "Selective dynamics",
        transform=ax_info.transAxes,
        color=INK,
        fontsize=11,
        fontweight="bold",
        va="top",
    )
    legend_rows = [
        (0.795, RELAXED, "Relaxed: top 2 layers"),
        (0.72, FIXED, "Fixed: bottom 2 layers"),
    ]
    for y, color, label in legend_rows:
        _dot(ax_info, 0.065, y, color)
        ax_info.text(
            0.12,
            y,
            label,
            transform=ax_info.transAxes,
            color=INK,
            fontsize=9.2,
            va="center",
        )
    ax_info.text(
        0.045,
        0.685,
        "Only the top two layers carry relaxation flags.",
        transform=ax_info.transAxes,
        color=MUTED,
        fontsize=8.0,
        va="top",
        style="italic",
    )
    cell_origin = (0.76, 0.70)
    ax_info.text(
        0.76,
        0.925,
        "surface cell",
        transform=ax_info.transAxes,
        color=MUTED,
        fontsize=7.4,
        va="top",
    )
    ax_info.annotate(
        "",
        xy=(0.94, cell_origin[1]),
        xytext=cell_origin,
        xycoords=ax_info.transAxes,
        textcoords=ax_info.transAxes,
        arrowprops=dict(arrowstyle="->", color=INK, linewidth=1.2),
    )
    ax_info.annotate(
        "",
        xy=(cell_origin[0], 0.85),
        xytext=cell_origin,
        xycoords=ax_info.transAxes,
        textcoords=ax_info.transAxes,
        arrowprops=dict(arrowstyle="->", color=INK, linewidth=1.2),
    )
    ax_info.text(
        0.85,
        0.68,
        "a (3×)",
        transform=ax_info.transAxes,
        color=INK,
        fontsize=7.8,
        fontweight="bold",
        ha="center",
        va="top",
    )
    ax_info.text(
        0.785,
        0.79,
        "b",
        transform=ax_info.transAxes,
        color=INK,
        fontsize=7.8,
        fontweight="bold",
        ha="left",
        va="center",
    )

    _card(ax_info, 0.0, 0.015, 1.0, 0.585)
    ax_info.text(
        0.045,
        0.555,
        "Generated geometry",
        transform=ax_info.transAxes,
        color=INK,
        fontsize=11,
        fontweight="bold",
        va="top",
    )
    rows = [
        ("Formula", record["formula"]),
        ("Surface area", f"{geometry['surface_area_angstrom2']:.2f} Å²"),
        ("Atomic thickness", f"{geometry['atomic_thickness_angstrom']:.2f} Å"),
        ("Total vacuum", f"{geometry['vacuum_thickness_angstrom']:.2f} Å"),
        ("Cell height", f"{geometry['cell_height_angstrom']:.2f} Å"),
        ("Min. distance", f"{geometry['minimum_interatomic_distance_angstrom']:.2f} Å"),
        ("Lateral supercell", f"3×1 (a = {cell_a:.2f}, b = {cell_b:.2f} Å)"),
    ]
    for row_index, (label, value) in enumerate(rows):
        y = 0.47 - row_index * 0.056
        ax_info.text(
            0.045,
            y,
            label,
            transform=ax_info.transAxes,
            color=MUTED,
            fontsize=8.8,
            va="center",
        )
        ax_info.text(
            0.955,
            y,
            value,
            transform=ax_info.transAxes,
            color=INK,
            fontsize=8.8,
            va="center",
            ha="right",
            fontweight="bold",
        )
    ax_info.text(
        0.045,
        0.035,
        "Validation: geometry + vacuum checks passed",
        transform=ax_info.transAxes,
        color="#177e72",
        fontsize=8.4,
        va="bottom",
        fontweight="bold",
    )

    fig.suptitle(
        "Anatomy of a FACET slab",
        color=INK,
        fontsize=19,
        fontweight="bold",
        y=0.975,
    )
    fig.text(
        0.5,
        0.02,
        "One generated Cu(110) slab: atomic layers, fixed vs relaxed regions, "
        "lateral supercell, and vacuum spacing.",
        ha="center",
        va="bottom",
        color=MUTED,
        fontsize=8.8,
    )
    _save(fig, output_dir / "slab-anatomy.svg", preview_dir)


def _termination_gallery(output_dir: Path, preview_dir: Path | None) -> None:
    perovskite = Atoms(
        ["Sr", "Ti", "O", "O", "O"],
        scaled_positions=[
            [0.0, 0.0, 0.0],
            [0.5, 0.5, 0.5],
            [0.5, 0.5, 0.0],
            [0.5, 0.0, 0.5],
            [0.0, 0.5, 0.5],
        ],
        cell=[3.905, 3.905, 3.905],
        pbc=True,
    )
    with tempfile.TemporaryDirectory() as temporary:
        root = Path(temporary)
        result = generate_slabs(
            perovskite,
            [(0, 0, 1)],
            root,
            GenerateConfig(
                layers=3,
                vacuum=6.0,
                supercell_a=2,
                supercell_b=1,
                relax_top_layers=1,
                terminations=True,
                oxidation_states={"Sr": 2, "Ti": 4, "O": -2},
            ),
        )
        entries = []
        for record in result.records:
            atoms = read(root / record["poscar"])
            entries.append((record, atoms))

    fig = plt.figure(figsize=(11.2, 4.55), dpi=160)
    fig.patch.set_facecolor("white")
    grid = fig.add_gridspec(
        1,
        2,
        left=0.035,
        right=0.965,
        top=0.73,
        bottom=0.16,
        wspace=0.14,
    )
    for column, (record, atoms) in enumerate(entries):
        ax = fig.add_subplot(grid[0, column])
        stack = record["termination_stack_bottom_to_top"]
        display_stack = [
            formula.replace("O2Ti", "TiO₂").replace("OSr", "SrO")
            for formula in stack
        ]
        terminated_by = display_stack[0]

        positions = atoms.positions
        z_min = float(positions[:, 2].min())
        z_max = float(positions[:, 2].max())
        horizontal = positions[:, 0] + 0.16 * positions[:, 1]
        levels = sorted(set(np.round(positions[:, 2], 3)))
        for level in levels:
            ax.axhline(
                level,
                color=GRID,
                linewidth=0.8,
                linestyle=(0, (3, 3)),
                zorder=0,
            )
        order = np.argsort(positions[:, 1])
        for index in order:
            symbol = atoms[index].symbol
            ax.scatter(
                horizontal[index],
                positions[index, 2],
                s=ELEMENT_RADII[symbol],
                c=ELEMENT_COLORS[symbol],
                edgecolors="white",
                linewidths=0.65,
                alpha=0.97,
                zorder=3,
            )
        ax.set_xlim(horizontal.min() - 0.75, horizontal.max() + 0.75)
        ax.set_ylim(z_min - 1.15, z_max + 1.15)
        ax.set_aspect("equal", adjustable="box")
        ax.set_anchor("N")
        ax.axis("off")
        ax.set_title(
            f"{terminated_by}-terminated",
            color=INK,
            fontsize=15,
            fontweight="bold",
            pad=8,
        )
        stack_text = "  ·  ".join(display_stack)
        ax.text(
            0.5,
            -0.015,
            f"layer stack (bottom → top):  {stack_text}",
            transform=ax.transAxes,
            ha="center",
            va="top",
            color=INK,
            fontsize=8.7,
            fontweight="bold",
        )
        ax.text(
            0.5,
            -0.095,
            f"{record['natoms']} atoms · nonpolar by formal-charge screen",
            transform=ax.transAxes,
            ha="center",
            va="top",
            color=MUTED,
            fontsize=8.1,
        )

    handles = [
        plt.Line2D(
            [0],
            [0],
            marker="o",
            linestyle="",
            markersize=8,
            markerfacecolor=ELEMENT_COLORS[symbol],
            markeredgecolor="white",
            label=symbol,
        )
        for symbol in ("Sr", "Ti", "O")
    ]
    fig.legend(
        handles=handles,
        loc="upper right",
        bbox_to_anchor=(0.965, 0.912),
        ncol=3,
        frameon=False,
        fontsize=9,
        handletextpad=0.25,
        columnspacing=1.0,
    )

    fig.suptitle(
        "Surface termination candidates from one command",
        color=INK,
        fontsize=19,
        fontweight="bold",
        y=0.985,
    )
    fig.text(
        0.035,
        0.905,
        "SrTiO₃(001) · 3 atomic layers · 2×1 supercell · vacuum cropped for clarity",
        color=MUTED,
        fontsize=9.0,
        ha="left",
        va="top",
    )
    fig.text(
        0.5,
        0.028,
        "Layer-stack deduplication yields two distinct candidates here. This "
        "is a candidate enumerator, not proof of all possible surface "
        "reconstructions.",
        ha="center",
        va="bottom",
        color=MUTED,
        fontsize=8.3,
    )
    _save(fig, output_dir / "termination-gallery.svg", preview_dir)


def _equivalent_family_normals(hkl):
    h, k, ell = (int(value) for value in hkl)
    normals = set()
    for perm in permutations((h, k, ell)):
        for signs in product((-1, 1), repeat=3):
            normal = tuple(perm[i] * signs[i] for i in range(3))
            if any(normal):
                normals.add(normal)
    return sorted(normals)


def _wulff_polyhedron(surfaces, energies):
    planes = []
    for family, hkl in enumerate(surfaces):
        for normal in _equivalent_family_normals(hkl):
            vector = np.asarray(normal, dtype=float)
            vector = vector / np.linalg.norm(vector)
            planes.append((vector, float(energies[family]), family))

    vertices = []
    for first, second, third in combinations(range(len(planes)), 3):
        matrix = np.asarray(
            [planes[first][0], planes[second][0], planes[third][0]]
        )
        if abs(np.linalg.det(matrix)) < 1e-8:
            continue
        distances = np.asarray(
            [planes[first][1], planes[second][1], planes[third][1]]
        )
        point = np.linalg.solve(matrix, distances)
        if not all(
            float(normal @ point) <= distance + 1e-7
            for normal, distance, _ in planes
        ):
            continue
        if not any(np.linalg.norm(point - existing) < 1e-6 for existing in vertices):
            vertices.append(point)

    faces = []
    exposed_families = set()
    for normal, distance, family in planes:
        on_plane = [
            vertex
            for vertex in vertices
            if abs(float(normal @ vertex) - distance) < 1e-6
        ]
        if len(on_plane) < 3:
            continue
        center = np.mean(on_plane, axis=0)
        reference = np.asarray([1.0, 0.0, 0.0])
        if abs(float(normal @ reference)) > 0.9:
            reference = np.asarray([0.0, 1.0, 0.0])
        axis_one = np.cross(normal, reference)
        axis_one = axis_one / np.linalg.norm(axis_one)
        axis_two = np.cross(normal, axis_one)
        on_plane.sort(
            key=lambda point: np.arctan2(
                float((point - center) @ axis_two),
                float((point - center) @ axis_one),
            )
        )
        area = 0.0
        for index in range(1, len(on_plane) - 1):
            area += 0.5 * np.linalg.norm(
                np.cross(
                    on_plane[index] - on_plane[0],
                    on_plane[index + 1] - on_plane[0],
                )
            )
        if area < 1e-8:
            continue
        faces.append((np.asarray(on_plane), family, normal))
        exposed_families.add(family)

    if not faces:
        raise RuntimeError("Wulff construction produced no exposed facets")
    radius = max(float(np.linalg.norm(vertex)) for vertex in vertices)
    scaled_faces = [
        (polygon / radius, family, normal)
        for polygon, family, normal in faces
    ]
    return scaled_faces, exposed_families


def _shade_color(color, brightness):
    from matplotlib.colors import to_rgb

    channels = np.asarray(to_rgb(color))
    return tuple(np.clip(channels * brightness, 0.0, 1.0))


def _wulff_morphology(output_dir: Path, preview_dir: Path | None) -> None:
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection

    surfaces = [(1, 1, 1), (1, 0, 0), (1, 1, 0)]
    energies = [FACET_ENERGIES[surface] for surface in surfaces]
    faces, exposed = _wulff_polyhedron(surfaces, energies)
    polygons = []
    face_colors = []
    light = np.asarray([-0.35, -0.50, 0.80])
    light = light / np.linalg.norm(light)
    for polygon, family, normal in faces:
        _, fill = FACET_STYLE[surfaces[family]]
        brightness = 0.80 + 0.20 * max(0.0, float(normal @ light))
        polygons.append(polygon)
        face_colors.append(_shade_color(fill, brightness))

    fig = plt.figure(figsize=(10.6, 4.45), dpi=160)
    fig.patch.set_facecolor("white")
    ax = fig.add_axes([-0.045, 0.015, 0.60, 0.865], projection="3d")
    ax.set_facecolor("white")
    collection = Poly3DCollection(
        polygons,
        facecolors=face_colors,
        edgecolors="white",
        linewidths=0.9,
        alpha=1.0,
    )
    ax.add_collection3d(collection)
    limit = 1.04
    ax.set_xlim(-limit, limit)
    ax.set_ylim(-limit, limit)
    ax.set_zlim(-limit, limit)
    ax.set_box_aspect((1, 1, 1))
    ax.set_proj_type("ortho")
    ax.view_init(elev=23, azim=34)
    ax.set_axis_off()

    ax_info = fig.add_axes([0.55, 0.115, 0.42, 0.735])
    ax_info.axis("off")
    _card(ax_info, 0.0, 0.0, 1.0, 1.0)

    ax_info.text(
        0.07,
        0.90,
        "Facet legend",
        transform=ax_info.transAxes,
        color=INK,
        fontsize=11,
        fontweight="bold",
        va="top",
    )
    for index, hkl in enumerate(surfaces):
        y = 0.77 - index * 0.11
        edge, fill = FACET_STYLE[hkl]
        is_exposed = index in exposed
        if is_exposed:
            _dot(ax_info, 0.115, y, fill, radius=0.015, edgecolor=edge)
            status = "exposed"
        else:
            dot = Circle(
                (0.115, y),
                0.015,
                transform=ax_info.transAxes,
                facecolor="white",
                edgecolor=edge,
                linewidth=1.0,
                linestyle=(0, (2, 1.5)),
                clip_on=False,
                zorder=3,
            )
            ax_info.add_patch(dot)
            status = "not exposed"
        ax_info.text(
            0.205,
            y,
            f"{{{hkl[0]}{hkl[1]}{hkl[2]}}}",
            transform=ax_info.transAxes,
            color=INK,
            fontsize=10.5,
            fontweight="bold",
            va="center",
        )
        ax_info.text(
            0.94,
            y,
            f"γ = {energies[index]:.2f} · {status}",
            transform=ax_info.transAxes,
            color=MUTED,
            fontsize=8.2,
            ha="right",
            va="center",
        )

    ax_info.plot(
        [0.07, 0.93],
        [0.46, 0.46],
        color=GRID,
        linewidth=0.9,
        transform=ax_info.transAxes,
        clip_on=False,
    )
    ax_info.text(
        0.07,
        0.405,
        "Facet distance scales with surface energy γ.\n"
        "Higher-energy facets can disappear from\n"
        "the equilibrium shape.",
        transform=ax_info.transAxes,
        color=INK,
        fontsize=8.8,
        va="top",
        linespacing=1.35,
    )
    ax_info.text(
        0.07,
        0.22,
        "Illustrative ratios only — not a DFT result.\n"
        "Supply calculated γ values for production shapes.",
        transform=ax_info.transAxes,
        color="#9a4a12",
        fontsize=8.1,
        va="top",
        style="italic",
        linespacing=1.35,
    )
    ax_info.text(
        0.07,
        0.085,
        "Cu fcc · a = 3.615 Å · ideal Wulff polyhedron",
        transform=ax_info.transAxes,
        color=MUTED,
        fontsize=7.9,
        va="top",
    )

    fig.suptitle(
        "Wulff morphology from surface energies",
        color=INK,
        fontsize=19,
        fontweight="bold",
        y=0.985,
    )
    fig.text(
        0.55,
        0.897,
        "Cu fcc · γ(111) : γ(100) : γ(110) = 1.00 : 1.05 : 1.15 · illustrative ratios",
        color=MUTED,
        fontsize=8.8,
        ha="left",
        va="top",
    )
    fig.text(
        0.5,
        0.022,
        "The Wulff construction converts positive surface energies into an "
        "equilibrium shape; facet.wulff.wulff_cluster builds finite atomic "
        "clusters approximating it.",
        ha="center",
        va="bottom",
        color=MUTED,
        fontsize=8.4,
    )
    _save(fig, output_dir / "wulff-morphology.svg", preview_dir)

def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=ROOT / "docs" / "assets",
        help="Directory for generated SVG figures",
    )
    parser.add_argument(
        "--preview-dir",
        type=Path,
        default=None,
        help="Optional directory for PNG previews",
    )
    args = parser.parse_args()

    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "svg.fonttype": "path",
            "figure.facecolor": "white",
        }
    )
    _miller_gallery(args.output_dir, args.preview_dir)
    _slab_anatomy(args.output_dir, args.preview_dir)
    _termination_gallery(args.output_dir, args.preview_dir)
    _wulff_morphology(args.output_dir, args.preview_dir)


if __name__ == "__main__":
    main()
