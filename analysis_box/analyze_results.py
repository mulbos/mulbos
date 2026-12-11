#!/usr/bin/env python3
"""
Aggregate MulBos cross sections and differential distributions from a results
directory (e.g. results_10) containing subdirectories formatted as:
    run_{IDp}_{IDc}_pol{X}_seed{Y}_scale{muf}_{mur}

Statistical logic:
    - Multiple seeds for the same (pol, IDp, IDc) are combined via Inverse-Variance Weighted Average.
    - Independent sub-contributions (IDc) and processes (IDp) are summed directly (unweighted sum).

Usage:
process directory A, sum all IDc, combine all seeds using weighted method (default): 
    python3 analyze_results.py --dir /path/to/A/
or combine all seeds using unweighted method: 
    python3 analyze_results.py --dir /path/to/A/ --mode unweighted

Note: this code is created by Gemini Neon (December 2026, Van Cuong LE) 
"""

import os
import re
import sys
import math
import glob
import shutil
import argparse
import subprocess
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

# ==============================================================================
# CONFIGURATION
# ==============================================================================
BASE_POL_MAP = {
    # Diboson / 2-vector polarization codes
    "44": ("Unpol", "red"),
    "55": ("TT", "blue"),
    "52": ("TL", "green"),
    "25": ("LT", "orange"),
    "22": ("LL", "cyan"),
    # Triboson / 3-vector polarization codes
    "444": ("Unpol", "black"),
    "555": ("TTT", "blue"),
    "666": ("LLL", "red"),
    "667": ("LLT", "magenta"),
    "222": ("TTT_alt", "green"),
}

# Optional filters (set None to include all detected seeds/scales/idp)
SEED_FILTER = None
SCALE_FILTER = ("1.0", "1.0")
IDP_LIST = None  # e.g. [1, 2] or None for all detected

# Output unit: "pb" (scale=1.0) or "fb" (scale=1000.0)
UNIT = "fb"
UNIT_SCALE = 1.0 if UNIT == "pb" else 1000.0

# STIX math font configuration
mpl.rcParams["mathtext.fontset"] = "stix"
mpl.rcParams["font.family"] = "STIXGeneral"
mpl.rcParams["mathtext.rm"] = "STIXGeneral"
mpl.rcParams["mathtext.it"] = "STIXGeneral:italic"
mpl.rcParams["mathtext.bf"] = "STIXGeneral:bold"


def get_pol_meta(pol, index, total):
    """Return display label and distinct color for any detected polarization."""
    if pol in BASE_POL_MAP:
        return BASE_POL_MAP[pol]
    cmap = mpl.colormaps.get_cmap("tab10") if hasattr(mpl, "colormaps") else plt.cm.get_cmap("tab10")
    color = cmap(index % 10)
    return f"pol{pol}", color


# ==============================================================================
# STATISTICAL UTILITIES: WEIGHTED COMBINATION & FORMATTING
# ==============================================================================
def combine_seeds_scalar(values_errors, mode="weighted"):
    """
    Combine multiple seeds of the same physical channel.
    mode:
      - 'weighted': inverse-variance weighted average
      - 'unweighted': equal-weight (normal) average, err = sqrt(sum(e_i^2)) / N
    """
    valid = [(v, e) for v, e in values_errors if v is not None and e is not None and np.isfinite(v) and np.isfinite(e) and e > 0]
    if not valid:
        finite_only = [v for v, _ in values_errors if v is not None and np.isfinite(v)]
        if finite_only:
            return float(np.mean(finite_only)), 0.0
        return None, None
    if len(valid) == 1:
        return valid[0]

    if mode == "unweighted":
        n = len(valid)
        mean_val = sum(v for v, _ in valid) / n
        comb_err = math.sqrt(sum(e ** 2 for _, e in valid)) / n
        return mean_val, comb_err

    weights = [1.0 / (e ** 2) for _, e in valid]
    sum_w = sum(weights)
    weighted_mean = sum(w * v for (v, _), w in zip(valid, weights)) / sum_w
    combined_err = math.sqrt(1.0 / sum_w)
    return weighted_mean, combined_err


def combine_seeds_distributions(dist_list, mode="weighted"):
    """
    Combine distribution curves across seeds for each bin.
    mode: 'weighted' (inverse-variance) or 'unweighted' (equal-weight average).
    """
    if not dist_list:
        return None, None, None
    if len(dist_list) == 1:
        return dist_list[0]

    common_x = dist_list[0][0]
    n_bins = len(common_x)

    y_comb = np.zeros(n_bins)
    err_combined = np.zeros(n_bins)

    for i in range(n_bins):
        vals = []
        errs = []
        for x, y, e in dist_list:
            if len(y) > i and np.isfinite(y[i]) and np.isfinite(e[i]):
                vals.append(y[i])
                errs.append(e[i])

        if mode == "unweighted":
            if vals:
                n = len(vals)
                y_comb[i] = sum(vals) / n
                err_combined[i] = math.sqrt(sum(ei ** 2 for ei in errs)) / n
            else:
                y_comb[i] = 0.0
                err_combined[i] = 0.0
        else:
            valid_pairs = [(v, e) for v, e in zip(vals, errs) if e > 0]
            if valid_pairs:
                w = [1.0 / (e ** 2) for _, e in valid_pairs]
                sw = sum(w)
                y_comb[i] = sum(wi * vi for (vi, _), wi in zip(valid_pairs, w)) / sw
                err_combined[i] = math.sqrt(1.0 / sw)
            else:
                y_comb[i] = np.mean(vals) if vals else 0.0
                err_combined[i] = 0.0

    return common_x, y_comb, err_combined


def format_ab(val, err):
    """Format value and uncertainty in LaTeX A(B) notation."""
    if val is None or not np.isfinite(val):
        return "--"
    if err is None or err <= 0 or not np.isfinite(err):
        return f"${val:.4g}(0)$"

    val = float(val)
    err = float(err)
    ref = max(abs(val), abs(err))
    if ref > 0 and (ref < 1e-3 or ref >= 1e4):
        exp = int(math.floor(math.log10(ref)))
        v_s = val / (10.0 ** exp)
        e_s = err / (10.0 ** exp)
        core = _format_ab_fixed(v_s, e_s)
        return rf"${core} \times 10^{{{exp}}}$"
    return f"${_format_ab_fixed(val, err)}$"


def _format_ab_fixed(val, err):
    order = int(math.floor(math.log10(err)))
    decimals = -order
    if decimals > 0:
        digit = int(round(err * (10.0 ** decimals)))
        if digit >= 10:
            digit = 1
            decimals -= 1
        return f"{val:.{decimals}f}({digit})"
    else:
        step = 10.0 ** order
        digit = int(round(err / step))
        if digit >= 10:
            digit = 1
            order += 1
            step = 10.0 ** order
        v_round = round(val / step) * step
        return f"{v_round:.0f}({int(round(digit * step))})"


# ==============================================================================
# FILE PARSING UTILITIES
# ==============================================================================
def parse_xs_from_text(text):
    """Parse energy, cross section, and error from text."""
    m = re.search(
        r"Energ,\s*Xsect\[pb\],\s*error\s*:\s*([+-]?\S+)\s+([+-]?\S+)\s+([+-]?\S+)",
        text,
    )
    if m:
        try:
            energy = float(m.group(1).replace("D", "E").replace("d", "E"))
            mean = float(m.group(2).replace("D", "E").replace("d", "E"))
            err = float(m.group(3).replace("D", "E").replace("d", "E"))
            return mean * UNIT_SCALE, err * UNIT_SCALE, energy
        except ValueError:
            pass

    m1 = re.search(r"Cross_section_value:\s*([+-]?\S+)", text)
    m2 = re.search(r"Cross_section_error:\s*([+-]?\S+)", text)
    if m1 and m2:
        try:
            mean = float(m1.group(1).replace("D", "E").replace("d", "E"))
            err = float(m2.group(1).replace("D", "E").replace("d", "E"))
            return mean * UNIT_SCALE, err * UNIT_SCALE, 13000.0
        except ValueError:
            pass
    return None, None, None


def resolve_output_file(run_dir):
    """Prioritize Mulbos.o* over xs.txt."""
    mulbos_outs = glob.glob(os.path.join(run_dir, "Mulbos.o*"))
    if mulbos_outs:
        mulbos_outs.sort(key=os.path.getmtime, reverse=True)
        return mulbos_outs[0]

    xs_file = os.path.join(run_dir, "xs.txt")
    if os.path.isfile(xs_file):
        return xs_file

    return None


def parse_xs_file(run_dir):
    target_file = resolve_output_file(run_dir)
    if not target_file or not os.path.isfile(target_file):
        return None, None, None, None

    with open(target_file, "r", encoding="utf-8", errors="ignore") as f:
        text = f.read()

    v, e, energy = parse_xs_from_text(text)
    return v, e, energy, os.path.basename(target_file)


def read_dist_file(dist_path):
    """Read a distribution file: optional '# Title' header + 3 columns (x, y, err)."""
    title = None
    xs, ys, es = [], [], []
    with open(dist_path, "r", encoding="utf-8", errors="ignore") as f:
        for idx, line in enumerate(f):
            s = line.strip()
            if not s:
                continue
            if idx == 0 and s.startswith("#"):
                title = s.lstrip("#").strip()
                continue
            if s.startswith("#"):
                continue
            parts = s.split()
            if len(parts) >= 3:
                try:
                    xs.append(float(parts[0]))
                    ys.append(float(parts[1]) * UNIT_SCALE)
                    es.append(float(parts[2]) * UNIT_SCALE)
                except ValueError:
                    continue
    return title, np.array(xs), np.array(ys), np.array(es)


def extract_var_name(title, fallback_name):
    if not title:
        return fallback_name
    t = title.strip()
    t = re.sub(r"^Distribution\s+", "", t, flags=re.IGNORECASE).strip()
    return t if t else fallback_name


def scan_results_dir(results_dir):
    """
    Dynamically scan run directories and collect all paths per (pol, idp, idc) across seeds.
    found: (pol, idp, idc) -> list of run_directory_paths
    """
    pat = re.compile(
        r"^run_(\d+)_(\d+)_pol([^_]+)_seed([^_]+)_scale([^_]+)_([^_]+?)$"
    )
    found = {}
    pols = set()
    idps = set()
    idcs_by_pol_idp = {}

    for entry in sorted(os.listdir(results_dir)):
        full = os.path.join(results_dir, entry)
        if not os.path.isdir(full):
            continue
        m = pat.match(entry)
        if not m:
            continue
        idp = int(m.group(1))
        idc = int(m.group(2))
        pol, seed, muf, mur = m.group(3), m.group(4), m.group(5), m.group(6)

        if idc == 0:
            continue
        if SEED_FILTER is not None and seed != str(SEED_FILTER):
            continue
        if SCALE_FILTER is not None and (muf, mur) != (str(SCALE_FILTER[0]), str(SCALE_FILTER[1])):
            continue
        if IDP_LIST is not None and idp not in IDP_LIST:
            continue

        pols.add(pol)
        idps.add(idp)
        idcs_by_pol_idp.setdefault((pol, idp), set()).add(idc)
        found.setdefault((pol, idp, idc), []).append(full)

    def pol_sort_key(p):
        return (0, int(p)) if p.isdigit() else (1, p)

    ordered_pols = sorted(list(pols), key=pol_sort_key)
    return found, ordered_pols, sorted(idps), idcs_by_pol_idp


# ==============================================================================
# PHYSICAL UNWEIGHTED SUMMATION (OVER IDc AND IDp)
# ==============================================================================
def sum_xs_unweighted(xs_map, pol, idp_list, idc_list):
    """Sum physical sub-contributions and combine uncertainties in quadrature."""
    total_v = 0.0
    total_e2 = 0.0
    count = 0
    for idp in idp_list:
        for idc in idc_list:
            v, e = xs_map.get((pol, idp, idc), (None, None))
            if v is not None and np.isfinite(v):
                total_v += v
                total_e2 += (e * e) if (e is not None and np.isfinite(e)) else 0.0
                count += 1
    if count == 0:
        return None, None
    return total_v, math.sqrt(total_e2)


# ==============================================================================
# LATEX TABLE GENERATION
# ==============================================================================
def write_latex_tables(out_tex, pol_list, idp_list, all_idcs, xs_map, mode="weighted"):
    mode_desc = "inverse-variance weighted average" if mode == "weighted" else "unweighted (equal-weight) average"
    header = [
        r"\documentclass[11pt]{article}",
        r"\usepackage[margin=1.5cm]{geometry}",
        r"\usepackage{booktabs}",
        r"\begin{document}",
        "",
    ]
    blocks = []
    for idx, pol in enumerate(pol_list):
        pol_label, _ = get_pol_meta(pol, idx, len(pol_list))
        cols = [f"IDp={idp}" for idp in idp_list]
        if len(idp_list) > 1:
            cols.append("Total")
        col_spec = "c|" + "c" * len(idp_list) + ("|c" if len(idp_list) > 1 else "")

        lines = [
            r"\begin{table}[htbp]",
            r"\centering",
            rf"\caption{{Cross sections [{UNIT}] for {pol_label} (pol={pol}) in $A(B)$ format. Seeds combined via {mode_desc}, contributions summed.}}",
            rf"\begin{{tabular}}{{{col_spec}}}",
            r"\toprule",
            "IDc & " + " & ".join(cols) + r" \\",
            r"\midrule",
        ]

        for idc in all_idcs:
            row = [str(idc)]
            for idp in idp_list:
                v, e = xs_map.get((pol, idp, idc), (None, None))
                row.append(format_ab(v, e))
            if len(idp_list) > 1:
                v, e = sum_xs_unweighted(xs_map, pol, idp_list, [idc])
                row.append(format_ab(v, e))
            lines.append(" & ".join(row) + r" \\")

        lines.append(r"\midrule")
        row_tot = [r"\textbf{Total}"]
        for idp in idp_list:
            v, e = sum_xs_unweighted(xs_map, pol, [idp], all_idcs)
            row_tot.append(format_ab(v, e))
        if len(idp_list) > 1:
            v, e = sum_xs_unweighted(xs_map, pol, idp_list, all_idcs)
            row_tot.append(format_ab(v, e))
        lines.append(" & ".join(row_tot) + r" \\")

        lines += [
            r"\bottomrule",
            r"\end{tabular}",
            r"\end{table}",
            "",
        ]
        blocks.append("\n".join(lines))

    footer = [r"\end{document}", ""]
    with open(out_tex, "w", encoding="utf-8") as f:
        f.write("\n".join(header) + "\n".join(blocks) + "\n".join(footer))


def compile_latex_to_pdf(out_tex):
    """Compile a standalone .tex file directly to .pdf using pdflatex."""
    pdflatex = shutil.which("pdflatex")
    if not pdflatex:
        print("[WARNING] 'pdflatex' not found in PATH; skipping PDF compilation.")
        return None
    out_dir = os.path.dirname(os.path.abspath(out_tex))
    res = subprocess.run(
        [pdflatex, "-interaction=nonstopmode", "-output-directory", out_dir, out_tex],
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
    )
    pdf_path = os.path.splitext(out_tex)[0] + ".pdf"
    if res.returncode == 0 and os.path.isfile(pdf_path):
        # Clean auxiliary files
        for ext in (".aux", ".log"):
            aux = os.path.splitext(out_tex)[0] + ext
            if os.path.isfile(aux):
                try:
                    os.remove(aux)
                except OSError:
                    pass
        print(f"[OK] Compiled PDF table: {pdf_path}")
        return pdf_path
    print(f"[WARNING] pdflatex failed (code {res.returncode}). Check LaTeX output.")
    return None


# ==============================================================================
# DISTRIBUTION PROCESSING (WEIGHTED SEEDS -> UNWEIGHTED IDc SUM)
# ==============================================================================
def sum_and_plot_distributions(found, pol_list, idp_list, all_idcs, out_dist_dir, out_plot_dir, log_lines, mode="weighted"):
    os.makedirs(out_dist_dir, exist_ok=True)
    os.makedirs(out_plot_dir, exist_ok=True)

    # Discover all distribution file names
    dist_names = set()
    for dir_list in found.values():
        for run_dir in dir_list:
            dpath = os.path.join(run_dir, "dist")
            if os.path.isdir(dpath):
                for fn in os.listdir(dpath):
                    if fn.startswith("dist"):
                        dist_names.add(fn)
    dist_names = sorted(dist_names)
    print(f"Found {len(dist_names)} distribution files to combine and plot.")

    for dname in dist_names:
        pol_curves = {}
        common_title = None
        common_x = None

        for idx, pol in enumerate(pol_list):
            # Accumulators across physical channels (IDp, IDc)
            y_sum_channels = None
            e2_sum_channels = None

            for idp in idp_list:
                for idc in all_idcs:
                    run_dirs = found.get((pol, idp, idc), [])
                    if not run_dirs:
                        continue

                    # 1. Collect all seeds for this specific (pol, idp, idc) channel
                    channel_seed_dists = []
                    for r_dir in run_dirs:
                        fpath = os.path.join(r_dir, "dist", dname)
                        if not os.path.isfile(fpath):
                            log_lines.append(f"[MISSING DIST] {fpath}")
                            continue
                        title, x, y, e = read_dist_file(fpath)
                        if len(x) == 0:
                            continue
                        if common_title is None and title:
                            common_title = title
                        if common_x is None:
                            common_x = x
                        channel_seed_dists.append((x, y, e))

                    if not channel_seed_dists:
                        continue

                    # 2. Combine seeds using selected mode (weighted or unweighted)
                    _, y_channel_weighted, e_channel_weighted = combine_seeds_distributions(channel_seed_dists, mode=mode)

                    # 3. Add to overall physical sum (Unweighted direct sum)
                    if y_sum_channels is None:
                        y_sum_channels = np.zeros_like(y_channel_weighted)
                        e2_sum_channels = np.zeros_like(e_channel_weighted)

                    if len(y_sum_channels) == len(y_channel_weighted):
                        y_sum_channels += y_channel_weighted
                        e2_sum_channels += (e_channel_weighted ** 2)

            if y_sum_channels is not None:
                e_sum_channels = np.sqrt(e2_sum_channels)
                pol_curves[pol] = (common_x, y_sum_channels, e_sum_channels)
                pol_label, _ = get_pol_meta(pol, idx, len(pol_list))
                out_file = os.path.join(out_dist_dir, f"{pol_label}_{dname}")
                with open(out_file, "w", encoding="utf-8") as f:
                    if common_title:
                        f.write(f"# {common_title} ({pol_label})\n")
                    for xi, yi, ei in zip(common_x, y_sum_channels, e_sum_channels):
                        f.write(f"{xi:16.8E}  {yi:16.8E}  {ei:16.8E}\n")

        if not pol_curves or common_x is None or len(common_x) < 2:
            continue

        var_name = extract_var_name(common_title, dname)
        step = common_x[1] - common_x[0]
        edges = np.append(common_x - 0.5 * step, common_x[-1] + 0.5 * step)

        fig, ax1 = plt.subplots(figsize=(7.5, 5.2), dpi=150)
        legend_handles = []
        has_positive = False

        for idx, pol in enumerate(pol_list):
            if pol not in pol_curves:
                continue
            x, y, _ = pol_curves[pol]
            label, color = get_pol_meta(pol, idx, len(pol_list))
            if np.any(y > 0):
                has_positive = True
            ax1.hist(
                x,
                bins=edges,
                weights=y,
                histtype="step",
                color=color,
                linestyle="-",
                linewidth=1.5,
            )
            legend_handles.append(Line2D([0], [0], color=color, linestyle="-", linewidth=1.8, label=label))

        ax1.set_xlabel(f"{var_name}", fontsize=15)
        ax1.set_ylabel(rf"$d\sigma / d$ {var_name} [$\mathrm{{{UNIT}}}$]", fontsize=15)
        if has_positive:
            ax1.set_yscale("log")
        ax1.set_xlim(edges[0], edges[-1])
        ax1.grid(True, which="major", linestyle="-", alpha=0.45)
        ax1.tick_params(direction="in", which="both", top=True, right=True, labelsize=13)
        ax1.legend(
            handles=legend_handles,
            loc="upper right",
            frameon=False,
            ncol=min(3, len(legend_handles)),
            fontsize=13,
            handlelength=2.0,
            columnspacing=1.0,
            handletextpad=0.4,
        )

        fig.tight_layout()
        fig.savefig(os.path.join(out_plot_dir, f"{dname}.png"))
        plt.close(fig)


# ==============================================================================
# MAIN PIPELINE
# ==============================================================================
def main():
    parser = argparse.ArgumentParser(
        description="Aggregate MulBos cross sections and distributions with multi-seed inverse-variance weighting."
    )
    parser.add_argument(
        "--dir",
        required=True,
        help="Path to the MulBos results directory (e.g. results_10/)",
    )
    parser.add_argument(
        "--out",
        default=None,
        help="Optional output directory (defaults to <dir>_summary)",
    )
    parser.add_argument(
        "--mode",
        choices=["weighted", "unweighted"],
        default="weighted",
        help="Seed combination mode per IDc: 'weighted' (default, inverse-variance) or 'unweighted' (equal-weight average)",
    )
    args = parser.parse_args()

    results_dir = os.path.abspath(args.dir)
    if not os.path.isdir(results_dir):
        print(f"[ERROR] Results directory not found: {results_dir}")
        sys.exit(1)

    output_dir = os.path.abspath(args.out) if args.out else (results_dir.rstrip("/\\") + "_summary")
    out_dist_dir = os.path.join(output_dir, "dist")
    out_plot_dir = os.path.join(output_dir, "plots")
    out_tex = os.path.join(output_dir, "cross_section_table.tex")
    out_log = os.path.join(output_dir, "missing_and_summary.log")
    os.makedirs(output_dir, exist_ok=True)

    found, pol_list, idp_list, idcs_by_pol_idp = scan_results_dir(results_dir)
    if not found:
        print(f"[ERROR] No matching run_* directories found in {results_dir}")
        sys.exit(1)

    max_idc = max(max(s) for s in idcs_by_pol_idp.values())
    all_idcs = list(range(1, max_idc + 1))

    pol_meta_display = [
        f"{p} ({get_pol_meta(p, i, len(pol_list))[0]})"
        for i, p in enumerate(pol_list)
    ]

    log_lines = [
        f"Results dir   : {results_dir}",
        f"Output dir    : {output_dir}",
        f"Polarizations : {pol_meta_display}",
        f"IDp list      : {idp_list}",
        f"IDc range     : 1..{max_idc}",
        f"Seed mode     : {args.mode}",
        f"Filters       : seed={SEED_FILTER}, scale={SCALE_FILTER}",
        "",
    ]

    # Map (pol, idp, idc) to combined cross section after weighted averaging seeds
    xs_map = {}
    missing_count = 0
    detected_energy = 13000.0

    for pol in pol_list:
        for idp in idp_list:
            for idc in all_idcs:
                run_dirs = found.get((pol, idp, idc), [])
                if not run_dirs:
                    msg = f"[WARNING] Missing channel for pol={pol}, IDp={idp}, IDc={idc}"
                    print(msg)
                    log_lines.append(msg)
                    missing_count += 1
                    continue

                seed_xs_list = []
                for r_dir in run_dirs:
                    v, e, energy, src_file = parse_xs_file(r_dir)
                    if v is not None:
                        seed_xs_list.append((v, e))
                        if energy is not None:
                            detected_energy = energy

                if not seed_xs_list:
                    msg = f"[WARNING] No valid xs output found for pol={pol}, IDp={idp}, IDc={idc} in {len(run_dirs)} seed dir(s)"
                    print(msg)
                    log_lines.append(msg)
                    missing_count += 1
                else:
                    # Combine multiple seeds for this IDc using selected mode
                    v_comb, e_comb = combine_seeds_scalar(seed_xs_list, mode=args.mode)
                    xs_map[(pol, idp, idc)] = (v_comb, e_comb)

    if missing_count == 0:
        msg = f"[OK] All subprocesses IDc = 1..{max_idc} are present for all IDp and polarizations."
        print(msg)
        log_lines.append(msg)

    # 1. Output LaTeX tables & compile directly to PDF
    write_latex_tables(out_tex, pol_list, idp_list, all_idcs, xs_map, mode=args.mode)
    print(f"[OK] Saved LaTeX table: {out_tex}")
    compile_latex_to_pdf(out_tex)

    # 2. Process distributions (Combine seeds per channel -> Unweighted sum over channels -> Plot)
    sum_and_plot_distributions(found, pol_list, idp_list, all_idcs, out_dist_dir, out_plot_dir, log_lines, mode=args.mode)

    # 3. Export plain-text total cross-section files (<pol_label>_xs) into dist/
    unit_full = "femtobarn" if UNIT == "fb" else "picobarn"
    for idx, pol in enumerate(pol_list):
        pol_label, _ = get_pol_meta(pol, idx, len(pol_list))
        v_tot, e_tot = sum_xs_unweighted(xs_map, pol, idp_list, all_idcs)
        if v_tot is not None:
            xs_out_path = os.path.join(out_dist_dir, f"{pol_label}_xs")
            with open(xs_out_path, "w", encoding="utf-8") as f:
                f.write(f"# total cross section in {unit_full} ({pol_label})\n")
                f.write(f"{'# Energy_collision (GeV)':<25} {'mean':<20} {'error':<20}\n")
                f.write(f"{f'{detected_energy:.6E}':<25} {f'{v_tot:.8E}':<20} {f'{e_tot:.8E}':<20}\n")

    print(f"[OK] Saved summed distributions & *_xs files: {out_dist_dir}")
    print(f"[OK] Saved plots: {out_plot_dir}")

    with open(out_log, "w", encoding="utf-8") as f:
        f.write("\n".join(log_lines) + "\n")
    print(f"[OK] Saved log: {out_log}")


if __name__ == "__main__":
    main()
