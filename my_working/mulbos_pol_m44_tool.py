#!/usr/bin/env python3
"""
Unified MulBos Polarization Interference (pol = -44) Runner & Report Generator.

Supports:
1. Reading an existing indirect dataset directory A (44, 22, 25, 52, 55) —
     automatically handles both multi-seed (A/seed1..seedN/run_*) and flat (A/run_*) layouts.
2. Optionally running direct pol = -44 jobs into directory B (--run) on up to N cores,
     copying and synchronizing input.dat & cuts.dat from A.
3. Reading directory A and directory B and generating a unified Markdown comparison report
     in the standard A(B) [fb] format (Summary by IDp + Total, and Detailed per (IDp, IDc)).
4. Filtering by specific seed(s) (--seeds 1 or --seeds 1,2) or combining all seeds (--seeds all).

Examples:
  # Report combining all seeds (default):
  python3 mulbos_pol_m44_tool.py \
      --dir-a /home/cuonglevan/data/MulBos_complex/results_backup/data_WW_bottom_YesVeto/scale1 \
      --dir-b /home/cuonglevan/mulbos/my_working/WW_cometa_m44 \
      --out /mnt/c/Users/Cuong/OneDrive/Desktop/Cuongworking/ww_cometa_pol_m44_comparison.md

  # Report using ONLY seed 1:
  python3 mulbos_pol_m44_tool.py \
      --dir-a /path/to/A --dir-b /path/to/B --out /path/to/report_seed1.md --seeds 1

  # Run pol=-44 into B (6 cores, n_stat=16) and generate report:
  python3 mulbos_pol_m44_tool.py \
      --dir-a /path/to/A --dir-b /path/to/B --out /path/to/report.md \
      --run --cores 6 --nstat 16 --sync-old-cuts --dis false
"""
import argparse
import glob
import math
import os
import re
import shutil
import subprocess
import sys
import time
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed

HOME_MULBOS = "/home/cuonglevan/mulbos"
LHAPDF = "/home/cuonglevan/LHAPDF"

POLS = [44, 22, 25, 52, 55]
DIR_RE = re.compile(r"^run_(\d+)_(\d+)_pol(-?\d+)_seed(\d+)_scale(\d+)$")
XS_RE = re.compile(r"Energ,\s*Xsect\[pb\],\s*error\s*:\s*([0-9.eEdD+-]+)\s+([0-9.eEdD+-]+)\s+([0-9.eEdD+-]+)")
NPTS_RE = re.compile(r"RANDOM_POINTS\s*=\s*(\d+)")


def parse_xs_dir(run_dir):
    """Return (val_fb, err_fb) from xs.txt or Mulbos.o* inside run_dir."""
    candidates = sorted(glob.glob(os.path.join(run_dir, "Mulbos.o*")), key=os.path.getmtime, reverse=True)
    xs_file = os.path.join(run_dir, "xs.txt")
    if os.path.isfile(xs_file):
        candidates.insert(0, xs_file)
    for fp in candidates:
        txt = open(fp, errors="ignore").read()
        mv = re.search(r"Cross_section_value:\s*([+-]?\S+)", txt)
        me = re.search(r"Cross_section_error:\s*([+-]?\S+)", txt)
        if mv and me:
            return float(mv.group(1)) * 1000.0, float(me.group(1)) * 1000.0
        m = XS_RE.search(txt)
        if m:
            v = float(m.group(2).replace("D", "E").replace("d", "e")) * 1000.0
            e = float(m.group(3).replace("D", "E").replace("d", "e")) * 1000.0
            return v, e
    return None


def parse_nstat(run_dir):
    inp = os.path.join(run_dir, "input.dat")
    if not os.path.isfile(inp):
        return None
    for line in open(inp, errors="ignore"):
        m = NPTS_RE.search(line)
        if m:
            return int(m.group(1))
    return None


def inv_var_combine(pairs):
    """Inverse-variance weighted average of [(val, err), ...]."""
    valid = [(v, e) for v, e in pairs if e > 0]
    if not valid:
        return pairs[0] if pairs else None
    w = sum(1.0 / (e * e) for _, e in valid)
    return sum(v / (e * e) for v, e in valid) / w, math.sqrt(1.0 / w)


def fmt_ab(val, err):
    """Format A(B) with 1 significant digit on error, using scientific notation for very small values."""
    if err == 0.0:
        return f"{val:.4g}(0)"
    if math.isnan(val) or math.isnan(err):
        return "NaN"
    abs_e = abs(err)
    exp_e = math.floor(math.log10(abs_e))
    e_digit = int(round(abs_e / (10 ** exp_e)))
    if e_digit == 10:
        exp_e += 1
        e_digit = 1
    if max(abs(val), abs_e) < 1e-3 and max(abs(val), abs_e) > 0:
        exp_v = math.floor(math.log10(max(abs(val), abs_e)))
        prec = max(0, exp_v - exp_e)
        return f"{val / (10 ** exp_v):.{prec}f}({e_digit})e{exp_v}"
    if exp_e < 0:
        return f"{val:.{-exp_e}f}({e_digit})"
    scale = 10 ** exp_e
    return f"{round(val / scale) * scale:.0f}({e_digit * scale:.0f})"


def scan_run_dirs(base_dir, filter_seeds=None):
    """
    Scan base_dir for run_{IDp}_{IDc}_pol{P}_seed{S}_scale{Sc} directories.
    Supports both multi-seed (base_dir/seed*/run_*) and flat (base_dir/run_*) layouts.
    If filter_seeds is provided (set of ints), only matching seeds are returned.
    Returns (records_list, detected_seed_numbers_sorted).
    Each record: (idp, idc, pol, seed, scale, full_path).
    """
    records = []
    if not os.path.isdir(base_dir):
        return records, []
    entries = os.listdir(base_dir)
    seed_dirs = sorted([d for d in entries if re.match(r"^seed\d+$", d)], key=lambda x: int(x[4:]))
    if filter_seeds is not None and seed_dirs:
        seed_dirs = [d for d in seed_dirs if int(d[4:]) in filter_seeds]

    search_roots = [os.path.join(base_dir, sd) for sd in seed_dirs] if seed_dirs else [base_dir]
    detected_seeds = set()
    for root in search_roots:
        for entry in os.listdir(root):
            m = DIR_RE.match(entry)
            if not m:
                continue
            idp, idc, pol, seed, scale = map(int, m.groups())
            if filter_seeds is not None and seed not in filter_seeds:
                continue
            detected_seeds.add(seed)
            records.append((idp, idc, pol, seed, scale, os.path.join(root, entry)))
    return records, sorted(detected_seeds)


def sync_cuts_text(cuts_txt):
    """Synchronize legacy cuts.dat keys to current MulBos defaults without altering physics."""
    m_z = re.search(r"^MINV_Z_SHIFT\s*=\s*(\S+)", cuts_txt, flags=re.MULTILINE)
    z_shift = m_z.group(1) if m_z else "13D10"
    m_mt = re.search(r"^MT_W_MIN\s*=\s*(\S+)", cuts_txt, flags=re.MULTILINE)
    mt_w = m_mt.group(1) if m_mt else "0D0"
    has_veto = bool(re.search(r"^VETO_PT_J_MIN\s*=", cuts_txt, flags=re.MULTILINE))
    veto_case = "1" if has_veto else "0"

    additions = [
        ("VETO_CASE", veto_case),
        ("MINV_LL12_SHIFT", "13D10"),
        ("MINV_LL34_SHIFT", z_shift),
        ("MT_LL12_MIN", mt_w),
        ("MT_LL34_MIN", "0D0"),
        ("PT_LLEAD_MIN", "0D0"),
        ("PT_LLEAD2_MIN", "0D0"),
    ]
    for key, val in additions:
        if not re.search(rf"^{key}\s*=", cuts_txt, flags=re.MULTILINE):
            cuts_txt = cuts_txt.rstrip() + f"\n{key} = {val}\n"
    return cuts_txt


def sync_input_text(inp_txt, nstat, dis_flag, pol=-44, idp=None, idc=None):
    """Set PROC_ID, PROC_CONT, POLARIZATION, RANDOM_POINTS, and explicit legacy defaults."""
    if idp is not None:
        inp_txt = re.sub(r"^PROC_ID\s*=\s*\S+", f"PROC_ID = {idp}", inp_txt, flags=re.MULTILINE)
    if idc is not None:
        inp_txt = re.sub(r"^PROC_CONT\s*=\s*\S+", f"PROC_CONT = {idc}", inp_txt, flags=re.MULTILINE)
    inp_txt = re.sub(r"^POLARIZATION\s*=\s*\S+", f"POLARIZATION = {pol}", inp_txt, flags=re.MULTILINE)
    if nstat is not None:
        inp_txt = re.sub(r"^RANDOM_POINTS\s*=\s*\S+", f"RANDOM_POINTS = {nstat}", inp_txt, flags=re.MULTILINE)
    dis_val = ".true." if dis_flag else ".false."
    if re.search(r"^PDF_SCHEME_EW_DIS\s*=", inp_txt, flags=re.MULTILINE):
        inp_txt = re.sub(r"^PDF_SCHEME_EW_DIS\s*=\s*\S+", f"PDF_SCHEME_EW_DIS = {dis_val}", inp_txt, flags=re.MULTILINE)
    else:
        inp_txt = inp_txt.rstrip() + f"\nPDF_SCHEME_EW_DIS = {dis_val}\n"
    for key, val in [("BOTMASS", "0D0"), ("TOPWIDTH", "1.42D0")]:
        if not re.search(rf"^{key}\s*=", inp_txt, flags=re.MULTILINE):
            inp_txt = inp_txt.rstrip() + f"\n{key} = {val}\n"
    return inp_txt


def run_missing_indirect(dir_a, cores, nstat, dis_flag, sync_old_cuts, target_idps, target_idcs, target_seed=1):
    """Run missing indirect channels (44,22,25,52,55) into dir_a using template input/cuts from dir_a."""
    sys.path.insert(0, os.path.join(HOME_MULBOS, "processes"))
    import processes_list
    proce = processes_list.process

    records_a, _ = scan_run_dirs(dir_a)
    if not records_a:
        print("No template run found in --dir-a.")
        return
    template_dir = records_a[0][5]
    existing = set()
    for idp, idc, pol, seed, scale, path in records_a:
        if seed == target_seed and parse_xs_dir(path) is not None:
            existing.add((idp, idc, pol))

    jobs = []
    for idp in sorted(target_idps):
        for idc in sorted(target_idcs):
            for pol in POLS:
                if (idp, idc, pol) not in existing:
                    jobs.append((idp, idc, pol))

    if not jobs:
        print(f"All requested indirect channels (seed={target_seed}) already exist in --dir-a.")
        return

    print(f"Running {len(jobs)} missing indirect jobs (seed={target_seed}) into {dir_a} on max {cores} cores...", flush=True)
    tpl_inp = open(os.path.join(template_dir, "input.dat")).read()
    tpl_cuts = open(os.path.join(template_dir, "cuts.dat")).read()
    if sync_old_cuts:
        tpl_cuts = sync_cuts_text(tpl_cuts)

    def run_one(job):
        idp, idc, pol = job
        proc = proce[idp][idc]
        run_dir = os.path.join(dir_a, f"run_{idp}_{idc}_pol{pol}_seed{target_seed}_scale1")
        os.makedirs(os.path.join(run_dir, "dist"), exist_ok=True)
        mk = open(os.path.join(HOME_MULBOS, "driver", "makefile.in")).read()
        mk = (
            mk.replace("PROC_INPUT", proc)
            .replace("HOME2_INPUT", HOME_MULBOS)
            .replace("LHAPDF_INPUT", LHAPDF)
            .replace("LoopQ_INPUT", "1")
        )
        open(os.path.join(run_dir, "makefile"), "w").write(mk)
        shutil.copy2(os.path.join(HOME_MULBOS, "driver", "main.F"), os.path.join(run_dir, "main.F"))
        open(os.path.join(run_dir, "input.dat"), "w").write(sync_input_text(tpl_inp, nstat, dis_flag, pol=pol, idp=idp, idc=idc))
        open(os.path.join(run_dir, "cuts.dat"), "w").write(tpl_cuts)
        t0 = time.time()
        r_mk = subprocess.run(["bash", "-c", "rm -f mulbos && make"], cwd=run_dir, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        if r_mk.returncode != 0:
            return idp, idc, pol, None, time.time() - t0, f"make failed ({r_mk.returncode})"
        subprocess.run(["bash", "-c", "rm -rf dist && mkdir -p dist && OMP_NUM_THREADS=1 ./mulbos > xs.txt 2>&1"], cwd=run_dir)
        return idp, idc, pol, parse_xs_dir(run_dir), time.time() - t0, None

    done = 0
    with ThreadPoolExecutor(max_workers=cores) as ex:
        futs = [ex.submit(run_one, j) for j in jobs]
        for f in as_completed(futs):
            idp, idc, pol, res, dt, err = f.result()
            done += 1
            if err or res is None:
                print(f"  [IND {done:3d}/{len(jobs)}] ({idp},{idc:2d}) pol={pol} ERROR: {err or 'no xs'} [{dt:.1f}s]", flush=True)
            else:
                print(f"  [IND {done:3d}/{len(jobs)}] ({idp},{idc:2d}) pol={pol} {res[0]:+.4e} +- {res[1]:.2e} fb [{dt:.1f}s]", flush=True)


def run_pol_m44(dir_a, dir_b, cores, nstat, dis_flag, sync_old_cuts, filter_idps, filter_idcs, filter_seeds=None, skip_existing=False):
    """Run pol = -44 jobs into dir_b using input.dat & cuts.dat from dir_a (pol=44)."""
    sys.path.insert(0, os.path.join(HOME_MULBOS, "processes"))
    import processes_list
    proce = processes_list.process

    records_a, _ = scan_run_dirs(dir_a, filter_seeds=filter_seeds)
    existing_b = set()
    if skip_existing:
        for idp, idc, pol, seed, scale, path in scan_run_dirs(dir_b, filter_seeds=filter_seeds)[0]:
            if pol == -44 and parse_xs_dir(path) is not None:
                existing_b.add((idp, idc))

    # Pick reference pol=44 directory (prefer lowest matching seed) for each (idp, idc)
    ref_map = {}
    for idp, idc, pol, seed, scale, path in sorted(records_a, key=lambda x: x[3]):
        if pol != 44:
            continue
        if filter_idps and idp not in filter_idps:
            continue
        if filter_idcs and idc not in filter_idcs:
            continue
        if skip_existing and (idp, idc) in existing_b:
            continue
        if (idp, idc) not in ref_map:
            ref_map[(idp, idc)] = (seed, scale, path)

    tasks = sorted(ref_map.keys())
    if not tasks:
        print("No matching pol=44 channels found in --dir-a to run.")
        return

    os.makedirs(dir_b, exist_ok=True)
    print(f"Running {len(tasks)} pol=-44 jobs into {dir_b} on max {cores} cores...", flush=True)

    def run_one(key):
        idp, idc = key
        seed, scale, ref_dir = ref_map[key]
        proc = proce[idp][idc]
        run_dir = os.path.join(dir_b, f"run_{idp}_{idc}_pol-44_seed{seed}_scale{scale}")
        os.makedirs(os.path.join(run_dir, "dist"), exist_ok=True)

        mk = open(os.path.join(HOME_MULBOS, "driver", "makefile.in")).read()
        mk = (
            mk.replace("PROC_INPUT", proc)
            .replace("HOME2_INPUT", HOME_MULBOS)
            .replace("LHAPDF_INPUT", LHAPDF)
            .replace("LoopQ_INPUT", "1")
        )
        open(os.path.join(run_dir, "makefile"), "w").write(mk)
        shutil.copy2(os.path.join(HOME_MULBOS, "driver", "main.F"), os.path.join(run_dir, "main.F"))

        inp = open(os.path.join(ref_dir, "input.dat")).read()
        inp = sync_input_text(inp, nstat, dis_flag)
        open(os.path.join(run_dir, "input.dat"), "w").write(inp)

        cuts = open(os.path.join(ref_dir, "cuts.dat")).read()
        if sync_old_cuts:
            cuts = sync_cuts_text(cuts)
        open(os.path.join(run_dir, "cuts.dat"), "w").write(cuts)

        t0 = time.time()
        r_mk = subprocess.run(["bash", "-c", "rm -f mulbos && make"], cwd=run_dir, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        if r_mk.returncode != 0:
            return idp, idc, None, time.time() - t0, f"make failed ({r_mk.returncode})"
        subprocess.run(["bash", "-c", "rm -rf dist && mkdir -p dist && OMP_NUM_THREADS=1 ./mulbos > xs.txt 2>&1"], cwd=run_dir)
        res = parse_xs_dir(run_dir)
        return idp, idc, res, time.time() - t0, None

    done = 0
    with ThreadPoolExecutor(max_workers=cores) as ex:
        futs = [ex.submit(run_one, k) for k in tasks]
        for f in as_completed(futs):
            idp, idc, res, dt, err = f.result()
            done += 1
            if err or res is None:
                print(f"  [{done:2d}/{len(tasks)}] ({idp},{idc:2d}) ERROR: {err or 'no xs parsed'} [{dt:.1f}s]", flush=True)
            else:
                print(f"  [{done:2d}/{len(tasks)}] ({idp},{idc:2d}) {res[0]:+.4e} +- {res[1]:.2e} fb [{dt:.1f}s]", flush=True)


def format_seed_desc(seeds_found, filter_seeds):
    if not seeds_found:
        return "không tìm thấy seed"
    if len(seeds_found) == 1:
        return f"1 seed (`seed{seeds_found[0]}`)"
    seed_list_str = ", ".join(map(str, seeds_found))
    mode_tag = "filtered" if filter_seeds is not None else "all"
    return f"{len(seeds_found)} seeds (`[{seed_list_str}]`, {mode_tag}, inverse-variance weighted)"


def generate_report(dir_a, dir_b, out_md, title, filter_idps, filter_idcs, filter_seeds=None):
    """Read A (indirect) and B (direct pol=-44) and write unified Markdown report."""
    records_a, seeds_a = scan_run_dirs(dir_a, filter_seeds=filter_seeds)
    records_b, seeds_b = scan_run_dirs(dir_b, filter_seeds=filter_seeds)

    # Group A: data_a[(idp, idc)][pol] = [(v, e), ...]
    data_a = defaultdict(lambda: defaultdict(list))
    for idp, idc, pol, seed, scale, path in records_a:
        if pol not in POLS:
            continue
        if filter_idps and idp not in filter_idps:
            continue
        if filter_idcs and idc not in filter_idcs:
            continue
        res = parse_xs_dir(path)
        if res is not None:
            data_a[(idp, idc)][pol].append(res)

    # Group B: data_b[(idp, idc)] = [(v, e, nstat), ...]
    data_b = defaultdict(list)
    for idp, idc, pol, seed, scale, path in records_b:
        if pol != -44:
            continue
        if filter_idps and idp not in filter_idps:
            continue
        if filter_idcs and idc not in filter_idcs:
            continue
        res = parse_xs_dir(path)
        ns = parse_nstat(path)
        if res is not None:
            data_b[(idp, idc)].append((res[0], res[1], ns))

    sorted_keys = sorted(k for k in data_a.keys() if all(p in data_a[k] for p in POLS))
    idps = sorted(set(k[0] for k in sorted_keys))

    comb_pols = {}
    comb_sub = {}
    direct = {}
    for k in sorted_keys:
        cpols = {p: inv_var_combine(data_a[k][p]) for p in POLS}
        comb_pols[k] = cpols
        sv = cpols[44][0] - sum(cpols[p][0] for p in [22, 25, 52, 55])
        se = math.sqrt(sum(cpols[p][1] ** 2 for p in POLS))
        comb_sub[k] = (sv, se)
        if k in data_b:
            dv, de = inv_var_combine([(x[0], x[1]) for x in data_b[k]])
            ns_vals = sorted(set(x[2] for x in data_b[k] if x[2] is not None))
            ns_str = str(ns_vals[0]) if len(ns_vals) == 1 else "/".join(map(str, ns_vals)) if ns_vals else "-"
            direct[k] = (dv, de, ns_str)

    def agg(keys):
        ps = {}
        for p in POLS:
            v = sum(comb_pols[k][p][0] for k in keys)
            e = math.sqrt(sum(comb_pols[k][p][1] ** 2 for k in keys))
            ps[p] = (v, e)
        sv = ps[44][0] - sum(ps[p][0] for p in [22, 25, 52, 55])
        se = math.sqrt(sum(ps[p][1] ** 2 for p in POLS))
        dkeys = [k for k in keys if k in direct]
        if dkeys:
            dv = sum(direct[k][0] for k in dkeys)
            de = math.sqrt(sum(direct[k][1] ** 2 for k in dkeys))
            pull = abs(dv - sv) / math.sqrt(se * se + de * de) if (se > 0 or de > 0) else 0.0
            pct = abs(dv - sv) / abs(sv) * 100.0 if sv != 0 else float("inf")
            d_str = f"`{fmt_ab(dv, de)}`"
            pct_str = f"{pct:.2f}%" if pct < 1e4 else ">10000%"
            p_str = f"{pull:.2f} σ"
        else:
            d_str = "N/A"
            pct_str = "N/A"
            p_str = "N/A"
        return ps, (sv, se), d_str, pct_str, p_str

    seed_desc_a = format_seed_desc(seeds_a, filter_seeds)
    seed_desc_b = format_seed_desc(seeds_b, filter_seeds)
    hdr = title or f"So sánh Giao thoa Phân cực `pol = -44` (`IDp = {', '.join(map(str, idps))}`)"

    lines = []
    lines.append(f"# {hdr}\n")
    lines.append(f"- **Thư mục A (gián tiếp `44, 22, 25, 52, 55`)**: `{dir_a}` ({seed_desc_a}).")
    lines.append(f"- **Thư mục B (trực tiếp `pol = -44`)**: `{dir_b}` ({seed_desc_b}).\n")

    lines.append("## 1. Tổng hợp theo từng `IDp` và Toàn kênh [đơn vị: fb]")
    lines.append("| IDp | `pol=44` (UU) | `pol=22` (LL) | `pol=25` (LT) | `pol=52` (TL) | `pol=55` (TT) | `44-(22+25+52+55)` | `pol=-44` | Độ lệch (%) | Độ lệch (σ) |")
    lines.append("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|")

    for idp in idps:
        keys = [k for k in sorted_keys if k[0] == idp]
        ps, sub, d_str, pct_str, p_str = agg(keys)
        lines.append(
            f"| IDp={idp} | `{fmt_ab(*ps[44])}` | `{fmt_ab(*ps[22])}` | `{fmt_ab(*ps[25])}` | `{fmt_ab(*ps[52])}` | `{fmt_ab(*ps[55])}` | "
            f"`{fmt_ab(*sub)}` | {d_str} | {pct_str} | {p_str} |"
        )
    if len(idps) > 1:
        ps_t, sub_t, d_str_t, pct_str_t, p_str_t = agg(sorted_keys)
        lines.append(
            f"| **Total** | `{fmt_ab(*ps_t[44])}` | `{fmt_ab(*ps_t[22])}` | `{fmt_ab(*ps_t[25])}` | `{fmt_ab(*ps_t[52])}` | `{fmt_ab(*ps_t[55])}` | "
            f"`{fmt_ab(*sub_t)}` | {d_str_t} | {pct_str_t} | {p_str_t} |"
        )
    lines.append("")

    lines.append(f"## 2. Chi tiết toàn bộ {len(sorted_keys)} quá trình con `(IDp, IDc)` [đơn vị: fb]")
    lines.append("| IDp | IDc | `n_stat` (-44) | `pol=44` | `pol=22` | `pol=25` | `pol=52` | `pol=55` | `44-(22+25+52+55)` | `pol=-44` | Độ lệch (%) | Độ lệch (σ) |")
    lines.append("|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|")

    for k in sorted_keys:
        idp, idc = k
        ps = comb_pols[k]
        sv, se = comb_sub[k]
        if k in direct:
            dv, de, ns_str = direct[k]
            pull = abs(dv - sv) / math.sqrt(se * se + de * de) if (se > 0 or de > 0) else 0.0
            pct = abs(dv - sv) / abs(sv) * 100.0 if sv != 0 else float("inf")
            d_str = f"`{fmt_ab(dv, de)}`"
            pct_str = f"{pct:.2f}%" if pct < 1e4 else ">10000%"
            p_str = f"{pull:.2f} σ"
        else:
            ns_str, d_str, pct_str, p_str = "-", "N/A", "N/A", "N/A"
        lines.append(
            f"| {idp} | {idc} | {ns_str} | `{fmt_ab(*ps[44])}` | `{fmt_ab(*ps[22])}` | `{fmt_ab(*ps[25])}` | `{fmt_ab(*ps[52])}` | `{fmt_ab(*ps[55])}` | "
            f"`{fmt_ab(sv, se)}` | {d_str} | {pct_str} | {p_str} |"
        )

    os.makedirs(os.path.dirname(os.path.abspath(out_md)), exist_ok=True)
    with open(out_md, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print(f"Report written to {out_md} ({len(sorted_keys)} channels across IDp={idps})")


def parse_int_list(s):
    return set(int(x.strip()) for x in s.split(",") if x.strip()) if s else None


def parse_seed_filter(s):
    if not s or s.strip().lower() == "all":
        return None
    return set(int(x.strip()) for x in s.split(",") if x.strip())


def main():
    ap = argparse.ArgumentParser(description="Unified MulBos pol=-44 runner & comparison report generator.")
    ap.add_argument("--dir-a", required=True, help="Directory A with indirect data (44, 22, 25, 52, 55).")
    ap.add_argument("--dir-b", required=True, help="Directory B with direct pol=-44 data (existing or target for --run).")
    ap.add_argument("--out", required=True, help="Output Markdown report path.")
    ap.add_argument("--title", default=None, help="Custom report title.")
    ap.add_argument("--seeds", default="all", help="Seed filter: 'all' (default, combine all seeds), single seed (e.g. '1'), or comma-separated list (e.g. '1,2').")
    ap.add_argument("--run", action="store_true", help="Run pol=-44 jobs into --dir-b before generating report.")
    ap.add_argument("--run-missing-indirect", action="store_true", help="Run missing indirect (44,22,25,52,55) jobs into --dir-a for --idps/--idcs.")
    ap.add_argument("--skip-existing", action="store_true", help="Skip channels that already have valid xs.txt in --dir-b.")
    ap.add_argument("--cores", type=int, default=6, help="Max parallel cores when --run is enabled (default: 6).")
    ap.add_argument("--nstat", type=int, default=None, help="Override RANDOM_POINTS when --run is enabled.")
    ap.add_argument("--dis", choices=["true", "false"], default="false", help="PDF_SCHEME_EW_DIS when --run is enabled (default: false).")
    ap.add_argument("--sync-old-cuts", action="store_true", help="Auto-sync legacy cuts.dat keys (VETO_CASE, MINV_LL*_SHIFT, etc.).")
    ap.add_argument("--idps", default=None, help="Comma-separated IDp filter (e.g. 3,4,6).")
    ap.add_argument("--idcs", default=None, help="Comma-separated IDc filter (e.g. 1,2,3).")
    args = ap.parse_args()

    filter_idps = parse_int_list(args.idps)
    filter_idcs = parse_int_list(args.idcs)
    filter_seeds = parse_seed_filter(args.seeds)

    if args.run_missing_indirect:
        if not filter_idps or not filter_idcs:
            ap.error("--run-missing-indirect requires --idps and --idcs")
        target_seed = min(filter_seeds) if filter_seeds else 1
        run_missing_indirect(args.dir_a, args.cores, args.nstat, args.dis == "true", args.sync_old_cuts, filter_idps, filter_idcs, target_seed=target_seed)

    if args.run:
        run_pol_m44(args.dir_a, args.dir_b, args.cores, args.nstat, args.dis == "true", args.sync_old_cuts, filter_idps, filter_idcs, filter_seeds=filter_seeds, skip_existing=args.skip_existing)

    generate_report(args.dir_a, args.dir_b, args.out, args.title, filter_idps, filter_idcs, filter_seeds=filter_seeds)


if __name__ == "__main__":
    main()
