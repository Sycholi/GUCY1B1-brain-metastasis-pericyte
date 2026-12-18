from pathlib import Path
from sys import argv
from tempfile import TemporaryDirectory

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch
from PIL import Image
from pypdf import PdfReader, PdfWriter
import pymupdf

source = Path(__file__).resolve().parents[1] / "cluster"
destination = Path(argv[1])
dpi = 300
blue, orange, green, purple, gray = "#0072B2", "#D55E00", "#009E73", "#A15C90", "#828282"
state_colors = [blue, orange, green, purple, gray]
plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Carlito", "DejaVu Sans"],
    "font.size": 7, "axes.labelsize": 8, "axes.linewidth": 0.8,
    "axes.spines.right": False, "axes.spines.top": False,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "pdf.fonttype": 42, "text.color": "#202020",
})
depth = "gucy1b1_depth_detection"
states = ["classical_contractile", "proliferative", "interferon", "matrix_remodeling", "mixed_unassigned"]
state_labels = ["Contractile/classical", "Proliferative", "Interferon", "Matrix-remodeling", "Unassigned"]


def box_points(ax, values, position, color, width=0.50, hollow=False):
    values = np.sort(np.asarray(values, dtype=float)) * 100
    assert len(values) and np.isfinite(values).all()
    ax.boxplot(values, positions=[position], widths=width, showfliers=False,
               manage_ticks=False, patch_artist=True,
               boxprops={"facecolor": color + "16", "edgecolor": color, "linewidth": 0.8},
               medianprops={"color": color, "linewidth": 1.1},
               whiskerprops={"color": color, "linewidth": 0.7},
               capprops={"color": color, "linewidth": 0.7})
    offsets = ((np.arange(len(values)) * 0.61803398875) % 1 - .5) * width * .63
    ax.scatter(position + offsets, values, s=7 if len(values) > 35 else 12, facecolors="white" if hollow else color,
               edgecolors=color, linewidths=.5, alpha=.75, zorder=3)


def save_panel(fig, ax, letter, path, left=.04):
    fig.text(left, .957, letter, size=9, weight="bold", va="top")
    fig.canvas.draw()
    extent = ax.get_window_extent()
    print(f"{path.stem}: canvas ratio={fig.get_figwidth()/fig.get_figheight():.3f}; "
          f"axes={extent.width/fig.dpi:.2f} x {extent.height/fig.dpi:.2f} in")
    renderer = fig.canvas.get_renderer()
    tick_bounds = [tick.get_window_extent(renderer) for tick in ax.get_xticklabels()]
    if path.stem == "t1_1":
        for first, second in zip(tick_bounds, tick_bounds[1:]):
            assert not first.overlaps(second), (path, first, second)
    canvas = fig.bbox
    letter_bounds = fig.texts[-1].get_window_extent(renderer)
    if ax.get_ylabel():
        assert not letter_bounds.overlaps(ax.yaxis.label.get_window_extent(renderer)), path
    for item in [ax.get_tightbbox(renderer), *[entry.get_window_extent(renderer) for entry in fig.texts]]:
        assert item.x0 >= -1 and item.y0 >= -1 and item.x1 <= canvas.x1 + 1 and item.y1 <= canvas.y1 + 1, (path, item, canvas)
    fig.savefig(path, bbox_inches="tight", pad_inches=.01)
    if path.stem == "t1_1":
        with pymupdf.open(path) as document:
            bounds = document[0].rect
            panel_ratio = bounds.height / bounds.width
            print(f"figS13_2b: exported height/width={panel_ratio:.3f}")
            assert panel_ratio >= 2, panel_ratio
    plt.close(fig)


def assemble(name, panels, gap=3, vertical=False):
    readers = [PdfReader(path) for path in panels]
    pages = [reader.pages[0] for reader in readers]
    sizes = [(float(page.mediabox.width), float(page.mediabox.height)) for page in pages]
    if vertical:
        width = max(w for w, h in sizes)
        height = sum(h for w, h in sizes) + gap * (len(sizes) - 1)
    else:
        width = sum(w for w, h in sizes) + gap * (len(sizes) - 1)
        height = max(h for w, h in sizes)
    writer = PdfWriter()
    page = writer.add_blank_page(width, height)
    x, y = 0, height
    for panel, (w, h) in zip(pages, sizes):
        page.merge_translated_page(panel, x, y - h)
        if vertical:
            y -= h + gap
        else:
            x += w + gap
    pdf = destination / f"{name}.pdf"
    with pdf.open("wb") as stream:
        writer.write(stream)
    trim_and_render(pdf)


def trim_and_render(pdf):
    png = pdf.with_suffix(".png")
    with pymupdf.open(pdf) as document:
        assert len(document) == 1 and document[0].get_text().strip()
        page = document[0]
        raster = page.get_pixmap(dpi=dpi, alpha=False)
        rgb = np.frombuffer(raster.samples, dtype="uint8").reshape(raster.height, raster.width, 3)
        bounds = Image.fromarray((rgb.min(axis=2) < 255).astype("uint8")).getbbox()
        assert bounds is not None
        l, t, r, b = bounds
        clip = pymupdf.Rect(l*72/dpi-.55, t*72/dpi-.55, r*72/dpi+.55, b*72/dpi+.55)
        page.set_cropbox(clip & page.rect)
        document.saveIncr()
        width, height = page.rect.width, page.rect.height
        page.get_pixmap(dpi=dpi, alpha=False).save(png)
    with Image.open(png) as image:
        assert all(abs(actual - target*dpi/72) <= 1.01
                   for actual, target in zip(image.size, (width, height)))
        assert all(abs(dpi - value) < 0.1 for value in image.info["dpi"])
        bounds = Image.fromarray((np.asarray(image)[:, :, :3].min(axis=2) < 255).astype("uint8")).getbbox()
        assert bounds is not None
        l, t, r, b = bounds
        margin = 100 * (1 - (r-l)*(b-t)/(image.width*image.height))
        print(f"{pdf.stem}: {width/72*25.4:.1f} x {height/72*25.4:.1f} mm; "
              f"{image.width} x {image.height} px; {dpi} dpi; outer margin {margin:.3f}%")
        assert margin <= 2, margin
    for path in (pdf, png):
        print(path, path.stat().st_size)


if argv[1] == "--trim-fig1":
    trim_and_render(Path("figS13_1.pdf"))
    raise SystemExit(0)


patient = pd.read_csv(source / "s03_full/patient_readouts.tsv", sep="\t")
state = pd.read_csv(source / "s03_full/patient_state_readouts.tsv", sep="\t")
main = pd.read_csv(source / "s03_full/comparison_status.tsv", sep="\t")
sensitivity = pd.read_csv(source / "s03_sens/comparison_status.tsv", sep="\t")
assert patient[depth].dropna().between(0, 1).all()

destination.mkdir(parents=True, exist_ok=True)
with TemporaryDirectory(dir=destination, prefix="panels_") as temporary:
    panel = Path(temporary)
    sc_names = ["Breast", "LUAD", "Lung_unspecified", "Melanoma", "RCC",
                "CRC", "Ovary", "SCLC", "Rhabdomyosarcoma"]
    sc_labels = ["Breast", "LUAD", "Lung unspecified", "Melanoma", "RCC",
                 "CRC", "Ovary", "SCLC", "Rhabdomyosarcoma"]
    sn_labels = ["GSE223499-NSCLC", "GSE200218-Melanoma", "GSE188545-Normal MTG",
                 "GSE243292-Normal DLPFC"]
    sn_groups = [("GSE223499", "BrM"), ("GSE200218", "BrM"), ("GSE188545", "MTG"), ("GSE243292", "DLPFC")]
    sc = patient.loc[patient.modality.eq("scRNA-seq") & patient.tissue_site.eq("BrM")]
    sn = patient.loc[patient.modality.eq("snRNA-seq")]
    groups = [
        [sc.loc[sc.histology.eq(name), depth].dropna().to_numpy() for name in sc_names],
        [sn.loc[sn.dataset.eq(dataset) & sn.tissue_site.eq(tissue), depth].dropna().to_numpy()
         for dataset, tissue in sn_groups],
    ]
    assert all(len(values) >= 3 for values in groups[0][:5])
    assert all(len(values) < 3 for values in groups[0][5:])
    ceiling = max(max(values) for values in groups[0] + groups[1]) * 109
    for index, (modality, labels, width, left) in enumerate([
        ("scRNA-seq", sc_labels, 4.28, .45),
        ("snRNA-seq", sn_labels, 1.65, .36),
    ]):
        height = 3.70
        fig = plt.figure(figsize=(width, height))
        ax = fig.add_axes([left/width, .87/height, (width-left-.14)/width, 2.52/height])
        for position, values in enumerate(groups[index]):
            color = gray if (index == 0 and len(values) < 3) or (index == 1 and position >= 2) else blue
            box_points(ax, values, position, color)
        test = main.loc[main.endpoint.eq(depth) & main.modality.eq(modality) & main.contrast.eq("Kruskal-Wallis")].iloc[0]
        p = f"{test.p_value:.3f}"
        assert p == ["0.615", "0.428"][index]
        print(f"{modality}: n={[len(values) for values in groups[index]]}; KW P={p}; {test.reason}")
        ax.set_ylim(-1.4, ceiling)
        ax.set_xlim(-.61, len(labels)-.43)
        if index == 0:
            ax.set_xticks(range(len(labels)), [f"{label} (n={len(values)})" for label, values in zip(labels, groups[index])],
                          rotation=42, ha="right", rotation_mode="anchor")
        else:
            ax.set_xticks(range(len(labels)), [f"{label.replace('-', '-\n', 1)}\n(n={len(values)})"
                                              for label, values in zip(labels, groups[index])], fontsize=6,
                          rotation=90, ha="right", rotation_mode="anchor", linespacing=.95)
        for position, label in enumerate(ax.get_xticklabels()):
            if index == 0 and position >= 5:
                label.set_color("#59616A")
        if index == 0:
            ax.set_ylabel("Depth-matched $\\it{GUCY1B1}$ detection (%)")
        heading = f"{modality}   |   Kruskal–Wallis $P$ = {p}" if index == 0 else f"{modality}\nKruskal–Wallis $P$ = {p}"
        ax.text(.99, 1.105, heading, transform=ax.transAxes, ha="right", va="top", fontsize=7)
        save_panel(fig, ax, "ab"[index], panel / f"t1_{index}.pdf", left=.115 if index == 0 else .055)
    if "3" not in argv[2:] and "4" not in argv[2:]:
        assemble("figS13_2", [panel / "t1_0.pdf", panel / "t1_1.pdf"])

    # Count each patient once per state among records with depth-matched detection.
    state_patient_counts = (
        state.dropna(subset=[depth])
        .drop_duplicates(["program_state", "dataset", "patient_id"])
        .groupby("program_state").size().reindex(states)
    )
    print(f"State patient counts: {state_patient_counts.tolist()}")
    assert state_patient_counts.tolist() == [89, 7, 22, 102, 121]
    fig = plt.figure(figsize=(2.28, 3.20))
    ax = fig.add_axes([.47/2.28, 1.07/3.20, 1.74/2.28, 1.84/3.20])
    bars = ax.bar(np.arange(len(states)), state_patient_counts, width=.65, color=state_colors)
    ax.set_xlim(-.59, len(states)-.43)
    ax.set_ylim(0, 133)
    ax.set_ylabel("No. of patients")
    ax.set_xticks(range(len(states)), state_labels, rotation=60, ha="right",
                  rotation_mode="anchor", fontsize=6)
    ax.bar_label(bars, fmt="%d", padding=2, fontsize=7)
    save_panel(fig, ax, "a", panel / "state_0.pdf")

    rate_columns = ["gucy1a1_among_gucy1b1_positive_raw", "gucy1a1_among_gucy1b1_positive_depth"]
    for index, width in enumerate([2.60, 3.23], start=1):
        fig = plt.figure(figsize=(width, 3.20))
        left = .47 if index == 1 else .65
        ax = fig.add_axes([left/width, 1.07/3.20, (width-left-.10)/width, 1.84/3.20])
        sample_labels = []
        if index == 1:
            for position, (name, color) in enumerate(zip(states, state_colors)):
                samples = state.loc[state.program_state.eq(name)].dropna(subset=[depth])
                values = samples[depth]
                n = len(samples.drop_duplicates(["dataset", "patient_id"]))
                sample_labels.append(f"n={n}")
                box_points(ax, values, position, color, width=.53)
                print(f"{name}: detection n={len(values)}, unique patients={n}")
            ax.set_ylabel("Depth-matched $\\it{GUCY1B1}$ detection (%)")
        else:
            for position, (name, color) in enumerate(zip(states, state_colors)):
                samples = state.loc[state.program_state.eq(name)]
                patient_counts = [
                    len(samples.dropna(subset=[column]).drop_duplicates(["dataset", "patient_id"]))
                    for column in rate_columns
                ]
                sample_labels.append(f"n={patient_counts[0]}/{patient_counts[1]}")
                print(f"{name}: unique patients raw/depth={patient_counts}")
                for column, offset, hollow in zip(rate_columns, [-.19, .19], [True, False]):
                    values = samples[column].dropna()
                    box_points(ax, values, position+offset, color, width=.31, hollow=hollow)
                    print(f"{name}: {column} n={len(values)}")
            ax.legend(handles=[Patch(facecolor="white", edgecolor="#4C535B", label="Raw-depth layer"),
                               Patch(facecolor="#4C535B", edgecolor="#4C535B", label="Depth-matched layer")],
                      loc="lower right", bbox_to_anchor=(1,.995), ncols=2, frameon=False,
                      borderaxespad=0, fontsize=7, handlelength=1, columnspacing=1)
            ax.set_ylabel("Co-detection with $\\it{GUCY1A1}$ among\n$\\it{GUCY1B1}$+ pericytes (%)")
        ax.set_ylim(-1.8, 104)
        ax.set_yticks([0, 25, 50, 75, 100])
        ax.set_xlim(-.59, len(states)-.43)
        ax.set_xticks(range(len(states)),
                      [f"{label}\n{sample_label}" for label, sample_label in zip(state_labels, sample_labels)],
                      rotation=60, ha="right", rotation_mode="anchor", fontsize=6)
        for tick, color in zip(ax.get_xticklabels(), state_colors):
            tick.set_color(color if color != gray else "#555555")
        save_panel(fig, ax, "abc"[index], panel / f"state_{index}.pdf", left=.17)
    assemble("figS13_3", [panel / f"state_{i}.pdf" for i in range(3)])

    comparisons = [
        [
            "GSE256490 MET vs TL",
            "GSE223499 vs GSE188545 MTG", "GSE200218 vs GSE188545 MTG",
            "Combined vs GSE188545 MTG", "Combined vs GSE243292 DLPFC",
            "GSE131907 BrM vs primary", "GSE223499 BrM vs primary",
            "GSE328575 BrM vs primary", "GSE200218 BrM vs extracranial",
        ],
        [
            "GSE223499 vs GSE188545 MTG", "GSE200218 vs GSE188545 MTG",
            "GSE324453 vs GSE188545 MTG", "Combined69 vs GSE188545 MTG",
            "GSE223499 vs GSE243292 DLPFC", "GSE200218 vs GSE243292 DLPFC",
            "GSE324453 vs GSE243292 DLPFC", "Combined69 vs GSE243292 DLPFC",
        ],
    ]
    comparison_labels = {
        "GSE256490 MET vs TL": "Brain metastases vs epileptic temporal-lobe controls (same study, scRNA",
        "GSE223499 vs GSE188545 MTG": "Lung adenocarcinoma BrM vs normal cortex (MTG",
        "GSE200218 vs GSE188545 MTG": "Melanoma BrM vs normal cortex (MTG",
        "GSE324453 vs GSE188545 MTG": "Breast cancer BrM vs normal cortex (MTG",
        "Combined vs GSE188545 MTG": "All BrM vs normal cortex (MTG",
        "Combined vs GSE243292 DLPFC": "All BrM vs normal prefrontal cortex",
        "Combined69 vs GSE188545 MTG": "All BrM vs normal cortex (MTG",
        "Combined69 vs GSE243292 DLPFC": "All BrM vs normal prefrontal cortex",
        "GSE223499 vs GSE243292 DLPFC": "Lung adenocarcinoma BrM vs normal prefrontal cortex",
        "GSE200218 vs GSE243292 DLPFC": "Melanoma BrM vs normal prefrontal cortex",
        "GSE324453 vs GSE243292 DLPFC": "Breast cancer BrM vs normal prefrontal cortex",
        "GSE131907 BrM vs primary": "Lung adenocarcinoma BrM vs primary lung tumors (same study",
        "GSE223499 BrM vs primary": "NSCLC BrM vs primary lung tumors (same study, snRNA",
        "GSE328575 BrM vs primary": "Renal cell carcinoma BrM vs primary tumors (same study",
        "GSE200218 BrM vs extracranial": "Melanoma BrM vs extracranial metastases (same study, snRNA",
    }
    selections = []
    for table, names in zip([main, sensitivity], comparisons):
        rows = table.loc[table.endpoint.eq(depth) & table.contrast.isin(names)].copy()
        rows = rows.loc[~(rows.layer.eq("T4") & rows.modality.eq("scRNA-seq"))]
        assert not rows.contrast.duplicated().any() and set(rows.contrast) == set(names)
        selections.append(rows.set_index("contrast").loc[names])
    estimates = pd.concat(selections)[["CI_low", "CI_high"]] * 100
    xmin = 5 * np.floor(estimates.CI_low.min()/5)
    xmax = 5 * np.ceil(estimates.CI_high.max()/5)
    for index, (header, rows) in enumerate(zip(["Primary analysis (raw counts)", "Sensitivity (author-corrected counts)"], selections)):
        width = 7.04
        body = .185 * len(rows)
        height = body + .72
        fig = plt.figure(figsize=(width, height))
        ax = fig.add_axes([3.65/width, .42/height, 2.48/width, body/height])
        ax.axvline(0, color="#828282", lw=.7, linestyle=(0,(3,2)), zorder=0)
        for position, (contrast, row) in enumerate(rows.iterrows()):
            hl, lo, hi = row[["HL", "CI_low", "CI_high"]].astype(float) * 100
            assert np.isfinite([hl, lo, hi]).all() and lo <= hl <= hi
            ax.hlines(position, lo, hi, color=blue, lw=1.0)
            ax.plot(hl, position, "s", markersize=4, markeredgewidth=.9, markeredgecolor=blue,
                    markerfacecolor="white" if row.status == "DESCRIPTIVE_ONLY" else blue)
            ax.text(1.34, position, f"{hl:.1f} [{lo:.1f}, {hi:.1f}]", transform=ax.get_yaxis_transform(),
                    ha="right", va="center", fontsize=7)
            print(f"{header}: {row.layer} | {contrast} | {int(row.n_a)} vs {int(row.n_b)} | "
                  f"{hl:.4f}, {lo:.4f}, {hi:.4f} pp | {row.status}")
        ax.set_ylim(len(rows)-.46, -.54)
        tick_labels = []
        for name, row in rows.iterrows():
            description = comparison_labels[name]
            separator = "; " if "(" in description else " ("
            tick_labels.append(f"{description}{separator}{int(row.n_a)} vs {int(row.n_b)})")
        ax.set_yticks(range(len(rows)), tick_labels)
        ax.tick_params(axis="y", length=0, pad=5)
        ax.spines["left"].set_visible(False)
        ax.set_xlim(xmin, xmax)
        ax.set_xticks(np.arange(xmin+5, xmax, 5))
        ax.set_xlabel("Hodges–Lehmann difference (percentage points)")
        fig.text(.10, .957, header, weight="bold", va="top")
        ax.text(1.34, 1.02, "HL [95% CI]", transform=ax.transAxes, ha="right", weight="bold")
        save_panel(fig, ax, "ab"[index], panel / f"forest_{index}.pdf")
    assemble("figS13_4", [panel / "forest_0.pdf", panel / "forest_1.pdf"], vertical=True)
