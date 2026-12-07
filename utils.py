import seaborn as sns
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np
import pandas as pd

def plot_scatter(df, x_col, y_col, title, x_label, y_label,
                 output_path, order=None, median=False,
                 display=False, save=True):
    plt.figure(figsize=(8, 5))
    ax = sns.stripplot(
        data=df,
        x=x_col,
        y = y_col,
        hue = x_col,
        hue_order=order,
        jitter = False,
        alpha = 0.8,
        size = 6,
        order=order
        )

    if median:
        order = order or list(df[x_col].unique())  # if order not passed, use appearance order like seaborn does
        medians = df.groupby(x_col)[y_col].median().reindex(order)
        for i, m in enumerate(medians.values):
            if pd.notna(m):
                ax.annotate(f"{m:.2f}", (i, m),
                            xytext=(10, 0), textcoords="offset points",
                            ha="left", va="center", fontsize=9,
                            fontweight="bold")
        ax.scatter(range(len(order)), medians.values,
                   marker="X", s=150, color="black",
                   edgecolor="white", linewidth=1,
                   label="Median", zorder=3)
        ax.legend(loc="best")

    ax.set_title(title)
    ax.set_xlabel(x_label)
    ax.set_ylabel(y_label)
    plt.tight_layout()

    if save:
        output_path.parent.mkdir(parents=True, exist_ok=True)
        plt.savefig(output_path)

    if display:
        plt.show()

    plt.close()


def plot_bar(df, x_col, y_col, title, x_label, y_label,
             output_path, order=None, median=False, tick_col=None,
             color_col=None, palette="Paired",
             label_fmt="%.2f", gap=1, group_label_offset=-0.3,
             display=False, save=True):
    plt.figure(figsize=(11, 6))
    ax = plt.gca()

    order = order or list(df[x_col].unique())  # appearance order, like seaborn

    if color_col:
        levels = list(dict.fromkeys(df[color_col]))  # keeps df (sorted) order
        color_map = dict(zip(levels, sns.color_palette(palette, len(levels))))
    else:
        group_palette = sns.color_palette(n_colors=len(order))

    pos = 0
    centers, group_names = [], []
    bar_xs, bar_ticks = [], []
    for i, group in enumerate(order):
        sub = df[df[x_col] == group]
        if sub.empty:
            continue
        values = sub[y_col].to_numpy()
        xs = np.arange(pos, pos + len(values))
        colors = sub[color_col].map(color_map).tolist() if color_col else group_palette[i]
        bars = ax.bar(xs, values, color=colors, alpha=0.85, width=0.8)
        ax.bar_label(bars, fmt=label_fmt, padding=3, fontsize=8)

        if median:
            ax.hlines(np.median(values), xs[0] - 0.4, xs[-1] + 0.4,
                      color="black", linestyle="--", linewidth=1.5,
                      label="Median" if not centers else None, zorder=3)

        if tick_col:
            bar_xs.extend(xs)
            bar_ticks.extend(sub[tick_col].astype(str))

        centers.append((xs[0] + xs[-1]) / 2)
        group_names.append(group)
        pos += len(values) + gap

    if tick_col:
        ax.set_xticks(bar_xs)
        ax.set_xticklabels(bar_ticks, rotation=45, ha="right", fontsize=8)
        ax.set_xlabel("")
        sec = ax.secondary_xaxis(group_label_offset)
        sec.set_xticks(centers)
        sec.set_xticklabels(group_names, fontweight="bold")
        sec.tick_params(length=0)
        sec.spines["bottom"].set_visible(False)
        sec.set_xlabel(x_label)
    else:
        ax.set_xticks(centers)
        ax.set_xticklabels(group_names)
        ax.set_xlabel(x_label)

    # legend: color patches (+ median line if drawn)
    handles, labels = ax.get_legend_handles_labels()
    if color_col:
        handles = [Patch(color=color_map[l], alpha=0.85) for l in levels] + handles
        labels = [str(l) for l in levels] + labels
    if handles:
        ax.legend(handles, labels, loc="upper left", bbox_to_anchor=(1.01, 1),
                  fontsize=8, frameon=False)

    ax.margins(y=0.1)
    ax.set_title(title)
    ax.set_ylabel(y_label)
    plt.tight_layout()

    if save:
        output_path.parent.mkdir(parents=True, exist_ok=True)
        plt.savefig(output_path, bbox_inches="tight")

    if display:
        plt.show()
    plt.close()

def plot_bar_by_part(df, y_col, title, y_label, output_path, order,
                     gene_col="gene", site_col="binding_site_id", part_col="protein_part",
                     ascending=False):
    """One bar panel per protein part, each sorted by score."""
    parts = [p for p in order if p in set(df[part_col])]
    cmap = plt.get_cmap("tab10")

    counts = [df[df[part_col] == p][y_col].notna().sum() for p in parts]
    width = max(8, 0.3 * max(counts))
    fig, axes = plt.subplots(len(parts), 1, figsize=(width, 3.5 * len(parts)),
                             sharey=True, squeeze=False)

    for i, (ax, part) in enumerate(zip(axes[:, 0], parts)):
        part_df = (df[df[part_col] == part]
                   .dropna(subset=[y_col])
                   .sort_values(y_col, ascending=ascending))
        labels = part_df[gene_col].astype(str) + " | " + part_df[site_col].astype(str)

        ax.bar(range(len(part_df)), part_df[y_col], color=cmap(i % 10),
               edgecolor="black", linewidth=0.4)
        ax.set_xticks(range(len(part_df)))
        ax.set_xticklabels(labels, rotation=90, fontsize=8)
        ax.set_xlim(-0.6, max(counts) - 0.4)  # same bar width in every panel
        ax.set_title(part, loc="left", fontweight="bold")
        ax.set_ylabel(y_label)
        ax.spines[["top", "right"]].set_visible(False)

    axes[-1, 0].set_xlabel("Gene | Binding Site")
    fig.suptitle(title)
    fig.tight_layout()

    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path.parent / f"{output_path.name}.png", dpi=300, bbox_inches="tight")
    plt.close(fig)