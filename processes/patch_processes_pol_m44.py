#!/usr/bin/env python3
"""
Patch ONLY processes/{ppWZ, ppWW, ppZZ}/*/squaredme*/SquaredME.F in MulBos
to support direct polarization interference (POLARIZATION = -44, lPOLAR_INTERF = .true.)
using get_amp2_hel_VV(), get_amp2_hel_VV_gen2(), and get_amp2_hel_VV_cmplx().

Covers:
  - squaredme/SquaredME.F  (tree-level, 1-loop virtual, loop-induced gluglu)
  - squaredme0/SquaredME.F (dipole Born reduced amplitudes, with or without MatSUN)
  - squaredme1/SquaredME.F (spin-correlated complex gamma-gamma -> W+W- in ppWW)

Usage:
    python3 patch_processes_pol_m44.py --root /path/to/mulbos/processes [--dry-run]
"""

import os
import re
import glob
import argparse

DEFAULT_PROC_ROOT = "/home/cuonglevan/mulbos/processes"
CHANNELS = ["ppWZ", "ppWW", "ppZZ"]


def patch_squaredme(filepath, dry_run=False):
    with open(filepath, "r", encoding="utf-8", errors="ignore") as f:
        txt = f.read()

    if "lPOLAR_INTERF" in txt:
        return "already_patched"
    if "4lfull" in filepath:
        return "skip_4lfull"
    if len(txt.splitlines()) < 30:
        return "skip_empty_stub"

    hel_loops = re.findall(r"^\s*do\s+(Hel\d+)\s*=\s*hel_", txt, flags=re.MULTILINE)
    if len(hel_loops) < 2:
        return "unmatched_no_hel_loops"
    h1, h2 = hel_loops[0], hel_loops[1]

    has_ct1 = "Ctree1(1) = Ctree1(1) + temp" in txt
    has_cl1 = "Cloop1(1) = Cloop1(1) + temp" in txt
    has_matsun = bool(re.search(r"^\s*data\s+MatSUN", txt, flags=re.MULTILINE))
    color_fac = "*DBLE(MatSUN(1,1))" if has_matsun else ""

    m_sum_tree = re.search(
        r"[ \t]*result\(1\)\s*=\s*result\(1\)\s*\+\s*(P\d+)?sumup\(Ctree1,\s*Ctree1\)",
        txt,
    )
    m_sum_virt = re.search(
        r"([ \t]*)result\(1\)\s*=\s*result\(1\)\s*\+\s*(P\d+)?sumup\(Ctree1,\s*Ctree1\)\s*\n"
        r"[ \t]*result\(2\)\s*=\s*result\(2\)\s*\+\s*2\*(P\d+)?sumup\(Cloop1,\s*Ctree1\)",
        txt,
    )
    m_sum_loop2 = re.search(
        r"[ \t]*result\(2\)\s*=\s*result\(2\)\s*\+\s*(P\d+)?sumup\(Cloop1,\s*Cloop1\)",
        txt,
    )

    m_decl = re.search(r"^\s*data\s+MatSUN.*$", txt, flags=re.MULTILINE)
    if not m_decl:
        m_decl = re.search(r"^\s*parameter\s*\(\s*nSUN.*$", txt, flags=re.MULTILINE)
    if not m_decl:
        m_decl = re.search(r"^\s*double\s+complex\s+Ctree1.*$", txt, flags=re.MULTILINE)
    if not m_decl:
        return "unmatched_no_anchor"

    new_txt = txt

    if has_ct1 and has_cl1 and m_sum_virt:
        p_pref = m_sum_virt.group(2) or ""
        decl = (
            "\n        double complex amp_VV(-1:1,-1:1,2)"
            "\n        double precision amp2_qqll(2)"
        )
        new_txt = new_txt[:m_decl.end()] + decl + new_txt[m_decl.end():]
        new_txt = new_txt.replace(
            "Ctree1(1) = Ctree1(1) + temp",
            f"Ctree1(1) = Ctree1(1) + temp\n        if (lPOLAR_INTERF) amp_VV({h1},{h2},1) = temp",
            1,
        )
        new_txt = new_txt.replace(
            "Cloop1(1) = Cloop1(1) + temp",
            f"Cloop1(1) = Cloop1(1) + temp\n        if (lPOLAR_INTERF) amp_VV({h1},{h2},2) = temp",
            1,
        )
        old_sum_pat = re.compile(
            r"([ \t]*)result\(1\)\s*=\s*result\(1\)\s*\+\s*(?:P\d+)?sumup\(Ctree1,\s*Ctree1\)\s*\n"
            r"[ \t]*result\(2\)\s*=\s*result\(2\)\s*\+\s*2\*(?:P\d+)?sumup\(Cloop1,\s*Ctree1\)"
        )
        repl_sum = (
            "        if (lPOLAR_INTERF) then\n"
            "          call get_amp2_hel_VV_gen2(amp_VV(-1,-1,1), amp2_qqll)\n"
            f"          result(1) = result(1) + amp2_qqll(1){color_fac}\n"
            f"          result(2) = result(2) + 2*amp2_qqll(2){color_fac}\n"
            "        else\n"
            f"          result(1) = result(1) + {p_pref}sumup(Ctree1, Ctree1)\n"
            f"          result(2) = result(2) + 2*{p_pref}sumup(Cloop1, Ctree1)\n"
            "        endif"
        )
        new_txt, nsub = old_sum_pat.subn(repl_sum, new_txt, count=1)
        if nsub != 1:
            return "unmatched_virt_sum"
        kind = "patched_virt"

    elif has_ct1 and m_sum_tree and not has_cl1:
        p_pref = m_sum_tree.group(1) or ""
        decl = (
            "\n        double complex amp_VV(-1:1,-1:1)"
            "\n        double precision amp2_qqll"
        )
        new_txt = new_txt[:m_decl.end()] + decl + new_txt[m_decl.end():]
        new_txt = new_txt.replace(
            "Ctree1(1) = Ctree1(1) + temp",
            f"Ctree1(1) = Ctree1(1) + temp\n        if (lPOLAR_INTERF) amp_VV({h1},{h2}) = temp",
            1,
        )
        old_sum_pat = re.compile(
            r"[ \t]*result\(1\)\s*=\s*result\(1\)\s*\+\s*(?:P\d+)?sumup\(Ctree1,\s*Ctree1\)"
        )
        repl_sum = (
            "        if (lPOLAR_INTERF) then\n"
            "          call get_amp2_hel_VV(amp_VV(-1,-1), amp2_qqll)\n"
            f"          result(1) = result(1) + amp2_qqll{color_fac}\n"
            "        else\n"
            f"          result(1) = result(1) + {p_pref}sumup(Ctree1, Ctree1)\n"
            "        endif"
        )
        new_txt, nsub = old_sum_pat.subn(repl_sum, new_txt, count=1)
        if nsub != 1:
            return "unmatched_tree_sum"
        kind = "patched_tree"

    elif has_cl1 and m_sum_loop2 and not has_ct1:
        p_pref = m_sum_loop2.group(1) or ""
        decl = (
            "\n        double complex amp_VV(-1:1,-1:1)"
            "\n        double precision amp2_qqll"
        )
        new_txt = new_txt[:m_decl.end()] + decl + new_txt[m_decl.end():]
        new_txt = new_txt.replace(
            "Cloop1(1) = Cloop1(1) + temp",
            f"Cloop1(1) = Cloop1(1) + temp\n        if (lPOLAR_INTERF) amp_VV({h1},{h2}) = temp",
            1,
        )
        old_sum_pat = re.compile(
            r"[ \t]*result\(2\)\s*=\s*result\(2\)\s*\+\s*(?:P\d+)?sumup\(Cloop1,\s*Cloop1\)"
        )
        repl_sum = (
            "        if (lPOLAR_INTERF) then\n"
            "          call get_amp2_hel_VV(amp_VV(-1,-1), amp2_qqll)\n"
            f"          result(2) = result(2) + amp2_qqll{color_fac}\n"
            "        else\n"
            f"          result(2) = result(2) + {p_pref}sumup(Cloop1, Cloop1)\n"
            "        endif"
        )
        new_txt, nsub = old_sum_pat.subn(repl_sum, new_txt, count=1)
        if nsub != 1:
            return "unmatched_loop2_sum"
        kind = "patched_loop_induced"

    elif "P1sumup(amp1(1), Ctree1)" in txt:
        decl = (
            "\n        double complex amp_VV1(-1:1,-1:1), amp_VV2(-1:1,-1:1)"
            "\n        double complex amp2_qqll_c"
        )
        new_txt = new_txt[:m_decl.end()] + decl + new_txt[m_decl.end():]
        new_txt = new_txt.replace(
            "Ctree1(1) = Ctree1(1) + temp",
            f"Ctree1(1) = Ctree1(1) + temp\n        if (lPOLAR_INTERF) amp_VV1({h1},{h2}) = temp",
            1,
        )
        new_txt = new_txt.replace(
            "amp1(1) = Ctree1(1)",
            "amp1(1) = Ctree1(1)\n        if (lPOLAR_INTERF) amp_VV2 = amp_VV1",
            1,
        )
        new_txt = new_txt.replace(
            "Ctree1(1) = Ctree1(1) + temp",
            f"Ctree1(1) = Ctree1(1) + temp\n        if (lPOLAR_INTERF) amp_VV2({h1},{h2}) = temp",
            1,
        )
        new_txt = new_txt.replace(
            "result(1) = result(1) + P1sumup(amp1(1), Ctree1)",
            "if (lPOLAR_INTERF) then\n"
            "          call get_amp2_hel_VV_cmplx(amp_VV1(-1,-1), amp_VV2(-1,-1), amp2_qqll_c)\n"
            "          result(1) = result(1) + amp2_qqll_c\n"
            "        else\n"
            "          result(1) = result(1) + P1sumup(amp1(1), Ctree1)\n"
            "        endif",
            1,
        )
        kind = "patched_squaredme1"
    else:
        return "unmatched_other"

    if not dry_run:
        with open(filepath, "w", encoding="utf-8") as f:
            f.write(new_txt)
    return kind


def main():
    parser = argparse.ArgumentParser(
        description="Patch ONLY processes/{ppWZ,ppWW,ppZZ} SquaredME.F files for pol=-44 interference."
    )
    parser.add_argument("--root", default=DEFAULT_PROC_ROOT, help="Path to mulbos/processes")
    parser.add_argument("--dry-run", action="store_true", help="Inspect without modifying files")
    args = parser.parse_args()

    stats = {}
    unmatched = []
    for ch in CHANNELS:
        pattern = os.path.join(args.root, ch, "*", "squaredme*", "SquaredME.F")
        for fp in sorted(glob.glob(pattern)):
            st = patch_squaredme(fp, dry_run=args.dry_run)
            stats[st] = stats.get(st, 0) + 1
            if st.startswith("unmatched"):
                unmatched.append((st, os.path.relpath(fp, args.root)))

    print(f"Processes root: {args.root}")
    print("=== SquaredME.F Patch Summary ===")
    for k, v in sorted(stats.items()):
        print(f"  {k:22s}: {v}")
    if unmatched:
        print(f"\nUnmatched ({len(unmatched)}):")
        for st, rel in unmatched:
            print(f"  [{st}] {rel}")


if __name__ == "__main__":
    main()
