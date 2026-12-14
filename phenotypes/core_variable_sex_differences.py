"""Sex differences in core autism variables of probands (Figure 2c, drawn by phenotypes/global_sex_differences.py).

Each variable from the core descriptive variables table is compared between
male and female probands: binary variables with Fisher's exact test (effect =
difference in proportion), the rest with the Mann-Whitney U test (effect =
rank-biserial r), with BH-FDR across all variables. The panel plots the
variables measured in probands only.
"""

import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle
from scipy.stats import fisher_exact, mannwhitneyu
from statsmodels.stats.multitest import multipletests

import config

ALPHA = 0.05
MIN_N_PER_SEX = 50
NOT_YET_REACHED = 888
MILESTONES = {"used_words_age_mos", "walked_age_mos"}
# checkboxes: blank, or na_survey_logic (the gating question was not checked), means "no"
CHECKBOXES = {"neuro_sz"}
LANGUAGE_LEVELS = {"0_no_words": 0, "1_single_words": 1, "2_short_sentences": 2, "3_long_sentences": 3}
TRUE_VALUES = {"1", "1.0", "true", "yes", "y", "t"}
FALSE_VALUES = {"0", "0.0", "false", "no", "n", "f"}

# variable -> type; all are tested, those with a display name are plotted
VARIABLES = {
    "scq_total_final_score": "continuous",
    "rbsr_total_final_score": "continuous",
    "fsiq": "continuous",
    "viq": "continuous",
    "nviq": "continuous",
    "vineland_abc_ss_latest": "continuous",
    "used_words_age_mos": "continuous",
    "walked_age_mos": "continuous",
    "age_onset_mos": "continuous",
    "diagnosis_age": "continuous",
    "language_level_latest": "ordinal",
    "cognitive_impairment_latest": "binary",
    "neuro_sz": "binary",
    "dcdq_dcd": "binary",
    "regress_lang_y_n": "binary",
    "regress_other_y_n": "binary",
    "motor_able": "binary",
}
PLOTTED = {
    "rbsr_total_final_score": "RBS-R total",
    "fsiq": "Full-scale IQ",
    "viq": "Verbal IQ",
    "nviq": "Nonverbal IQ",
    "vineland_abc_ss_latest": "Vineland ABC",
    "age_onset_mos": "Age at onset",
    "language_level_latest": "Language level",
    "cognitive_impairment_latest": "Cognitive impairment",
    "dcdq_dcd": "DCD risk (DCDQ)",
    "regress_lang_y_n": "Language regression",
    "regress_other_y_n": "Other regression",
    "motor_able": "Motor ability",
}


def to_binary(values):
    """Map yes/no-like values to 1/0 and anything else to NaN."""
    text = values.astype(str).str.strip().str.lower()
    return pd.Series(np.select([text.isin(TRUE_VALUES), text.isin(FALSE_VALUES)], [1.0, 0.0], np.nan),
                     index=values.index)


def coerce(values, col):
    """Numeric values of one variable, with its missing-value codes set to NaN."""
    if col in CHECKBOXES:
        return values.astype(str).str.strip().isin(["1", "1.0"]).astype(float)
    if VARIABLES[col] == "binary":
        return to_binary(values)
    if VARIABLES[col] == "ordinal":
        return values.map(LANGUAGE_LEVELS)
    numeric = pd.to_numeric(values, errors="coerce")
    return numeric.mask(numeric == NOT_YET_REACHED) if col in MILESTONES else numeric


def test_variables(probands):
    """Male vs female test for every variable with at least MIN_N_PER_SEX values per sex."""
    rows = []
    for col, kind in VARIABLES.items():
        values = coerce(probands[col], col)
        m = values[(probands["sex"] == "Male") & values.notna()]
        f = values[(probands["sex"] == "Female") & values.notna()]
        if min(len(m), len(f)) < MIN_N_PER_SEX or values.nunique() < 2:
            continue
        if kind == "binary":
            p = fisher_exact([[m.sum(), len(m) - m.sum()], [f.sum(), len(f) - f.sum()]])[1]
            effect, summary_male, summary_female = m.mean() - f.mean(), m.mean(), f.mean()
        else:
            u, p = mannwhitneyu(m, f, alternative="two-sided")
            effect, summary_male, summary_female = 2 * u / (len(m) * len(f)) - 1, m.median(), f.median()
        rows.append(dict(measure=col, kind=kind, n_male=len(m), n_female=len(f), summary_male=summary_male,
                         summary_female=summary_female, effect_male_minus_female=effect, p=p))
    stats = pd.DataFrame(rows)
    stats["q"] = multipletests(stats["p"], method="fdr_bh")[1]
    return stats


def repel_labels(ax, texts, xs, ys, obstacles=(), n_iter=500, pad=1.0, point_pad=3.0, min_line=6.0,
                 marker_gap=2.5):
    """Move text labels off each other, off all points and off obstacles.

    Labels start just right of their point and are pushed apart until nothing
    overlaps; a grey leader line joins a label to its point when it ends up
    more than min_line away. Distances are in points. Call once the axis
    limits and layout are final.
    """
    fig = ax.figure
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    px = fig.dpi / 72.0
    pad, point_pad, min_line, marker_gap = pad * px, point_pad * px, min_line * px, marker_gap * px
    inv = ax.transData.inverted()

    pts = ax.transData.transform(np.column_stack([xs, ys]))
    half = np.array([[bb.width, bb.height] for bb in (t.get_window_extent(renderer) for t in texts)]) / 2 + pad
    boxes = [t.get_window_extent(renderer) for t in obstacles]
    obs_c = np.array([[(b.x0 + b.x1) / 2, (b.y0 + b.y1) / 2] for b in boxes]).reshape(-1, 2)
    obs_h = np.array([[b.width / 2 + pad, b.height / 2 + pad] for b in boxes]).reshape(-1, 2)
    n = len(texts)
    pos = pts + np.column_stack([half[:, 0] + point_pad, np.zeros(n)])
    axbb = ax.get_window_extent(renderer)
    lo = np.array([axbb.x0, axbb.y0]) + half
    hi = np.array([axbb.x1, axbb.y1]) - half

    def push(ci, hi_, cj, hj):
        """Smallest move of box i out of box j, or None if they don't overlap."""
        d = ci - cj
        overlap = hi_ + hj - np.abs(d)
        if overlap[0] <= 0 or overlap[1] <= 0:
            return None
        k = 0 if overlap[0] < overlap[1] else 1
        out = np.zeros(2)
        out[k] = (np.sign(d[k]) or 1.0) * overlap[k]
        return out

    for _ in range(n_iter):
        disp = np.zeros_like(pos)
        moved = False
        for i in range(n):
            for j in range(i + 1, n):
                p = push(pos[i], half[i], pos[j], half[j])
                if p is not None:
                    disp[i] += p / 2
                    disp[j] -= p / 2
                    moved = True
            for k in range(n):
                p = push(pos[i], half[i], pts[k], np.array([point_pad, point_pad]))
                if p is not None:
                    disp[i] += p
                    moved = True
            for c, h in zip(obs_c, obs_h):
                p = push(pos[i], half[i], c, h)
                if p is not None:
                    disp[i] += p
                    moved = True
        if not moved:
            break
        pos = np.clip(pos + 0.5 * disp, lo, hi)

    for t, p, pt, h in zip(texts, pos, pts, half):
        t.set_position(inv.transform(p))
        t.set_ha("center")
        t.set_va("center")
        nearest = np.clip(pt, p - (h - pad), p + (h - pad))
        dist = np.linalg.norm(nearest - pt)
        if dist > min_line:
            start = pt + (nearest - pt) / dist * marker_gap
            (x0, y0), (x1, y1) = inv.transform(start), inv.transform(nearest)
            ax.plot([x0, x1], [y0, y1], color="grey", lw=0.4, zorder=2)


def plot_volcano(ax, stats):
    """-log10(q) against effect size on ax, with positive effects higher in females.

    Labels are placed around the points, so call once the figure layout is final.
    """
    d = stats[stats["measure"].isin(PLOTTED)]
    x, y = -d["effect_male_minus_female"], -np.log10(d["q"])
    threshold = -np.log10(ALPHA)
    xlim = max(x.abs().max() * 1.3, 0.05)

    ax.set_yscale("symlog", linthresh=threshold)
    # leave the top 10% of the (symlog) y range free for the corner labels
    yt = ax.yaxis.get_transform()
    s0, smax = yt.transform(np.array([0.0, max(y.max(), threshold)]))
    ytop = yt.inverted().transform(np.array([s0 + (smax - s0) / 0.9]))[0]
    ax.set_xlim(-xlim, xlim)
    ax.set_ylim(0, ytop)

    ax.add_patch(Rectangle((-xlim, threshold), xlim, ytop - threshold, color=config.SEX_COLORS["Male"],
                           alpha=0.1, lw=0, zorder=0))
    ax.add_patch(Rectangle((0, threshold), xlim, ytop - threshold, color=config.SEX_COLORS["Female"],
                           alpha=0.1, lw=0, zorder=0))
    ax.add_patch(Rectangle((-xlim, 0), 2 * xlim, threshold, color="lightgrey", alpha=0.3, lw=0, zorder=0))
    ax.axhline(threshold, color="grey", lw=0.6, ls="--", zorder=1)
    ax.axvline(0, color="grey", lw=0.6, zorder=1)
    ax.scatter(x, y, c="black", s=18, edgecolor="white", linewidth=0.4, zorder=3)

    male_label = ax.text(0.03, 0.98, "Higher in males", transform=ax.transAxes, ha="left", va="top",
                         fontsize=11, color=config.SEX_COLORS["Male"], fontweight="bold")
    female_label = ax.text(0.97, 0.98, "Higher in females", transform=ax.transAxes, ha="right", va="top",
                           fontsize=11, color=config.SEX_COLORS["Female"], fontweight="bold")
    ax.text(0.03, 0.45, "Not significant", transform=ax.transAxes, ha="left", va="center", fontsize=11,
            color="dimgrey", fontweight="bold", zorder=1)
    ax.set_xlabel("Effect size (rank-biserial r, or proportion difference for yes/no variables)", fontsize=12)
    ax.set_ylabel(r"$-\log_{10}$(FDR q)", fontsize=12)
    ax.tick_params(labelsize=10, width=0.6, length=2.5)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_linewidth(0.6)
    ax.set_title("Core autism variables")
    texts = [ax.text(xi, yi, PLOTTED[m], fontsize=11, zorder=4) for xi, yi, m in zip(x, y, d["measure"])]
    repel_labels(ax, texts, x.values, y.values, obstacles=[male_label, female_label])


def draw(ax):
    """Test every variable and draw the panel on ax; returns the statistics."""
    cdv = pd.read_csv(config.release_path("core_descriptive_variables"), low_memory=False)
    probands = cdv[cdv["subject_sp_id"].isin(pd.read_csv(config.SUBTYPE_LABELS_PATH)["spid"])].copy()
    probands["sex"] = probands["sex"].astype(str).str.strip().str.capitalize()
    stats = test_variables(probands)
    plot_volcano(ax, stats)
    return stats
