import os
import re
import sys
import math
import time
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed

HOME_MULBOS = "/home/cuonglevan/mulbos"
sys.path.insert(0, os.path.join(HOME_MULBOS, "processes"))
import processes_list
proce = processes_list.process

IDP = 1
IDCS = list(range(1, 18))
N_STAT = 12
MAX_WORKERS = 6

def compile_proc(idc):
    proc = proce[IDP][idc]
    pdir = os.path.join(HOME_MULBOS, "processes", proc)
    res = subprocess.run(
        ["bash", "-c", "make clean >/dev/null 2>&1 && make >/dev/null 2>&1"],
        cwd=pdir,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
    )
    return idc, proc, res.returncode

def test_idc(idc):
    proc = proce[IDP][idc]
    d = f"{HOME_MULBOS}/my_working/WZ/results_10/run_{IDP}_{idc}_pol44_seed1_scale1.0_1.0"
    mk = subprocess.run(
        ["bash", "-c", "make clean >/dev/null 2>&1 && make >/dev/null 2>&1"],
        cwd=d,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
    )
    if mk.returncode != 0:
        return {"idc": idc, "proc": proc, "error": f"make failed ({mk.returncode})"}

    orig_input = open(os.path.join(d, "input.dat")).read()
    vals = {}
    try:
        for pol in [44, 22, 25, 52, 55, -44]:
            txt = re.sub(r"^POLARIZATION\s*=\s*\S+", f"POLARIZATION = {pol}", orig_input, flags=re.MULTILINE)
            txt = re.sub(r"^RANDOM_POINTS\s*=\s*\S+", f"RANDOM_POINTS = {N_STAT}", txt, flags=re.MULTILINE)
            with open(os.path.join(d, "input.dat"), "w") as f:
                f.write(txt)
            r = subprocess.run(
                ["bash", "-c", "rm -rf dist && mkdir -p dist && OMP_NUM_THREADS=1 ./mulbos > xs_interf.txt 2>&1"],
                cwd=d,
            )
            out = open(os.path.join(d, "xs_interf.txt")).read()
            mv = re.search(r"Cross_section_value:\s*(\S+)", out)
            me = re.search(r"Cross_section_error:\s*(\S+)", out)
            if not mv or not me:
                return {"idc": idc, "proc": proc, "error": f"missing xs for pol={pol} (rc={r.returncode})"}
            vals[pol] = (float(mv.group(1)), float(me.group(1)))
    finally:
        with open(os.path.join(d, "input.dat"), "w") as f:
            f.write(orig_input)

    sub_v = vals[44][0] - (vals[22][0] + vals[25][0] + vals[52][0] + vals[55][0])
    sub_e = math.sqrt(sum(vals[p][1] ** 2 for p in [44, 22, 25, 52, 55]))
    m44_v, m44_e = vals[-44]
    diff = abs(m44_v - sub_v)
    comb_e = math.sqrt(sub_e ** 2 + m44_e ** 2)
    nsig = diff / comb_e if comb_e > 0 else 0.0
    return {
        "idc": idc,
        "proc": proc,
        "sub_v": sub_v,
        "sub_e": sub_e,
        "m44_v": m44_v,
        "m44_e": m44_e,
        "nsig": nsig,
        "error": None,
    }

def main():
    t0 = time.time()
    print(f"Phase 1: Recompiling {len(IDCS)} WpZ process libs (max {MAX_WORKERS} cores)...")
    with ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
        for idc, proc, rc in ex.map(compile_proc, IDCS):
            if rc != 0:
                print(f"  [COMPILE ERROR] IDc={idc} ({proc}) rc={rc}")
    print(f"Phase 1 done in {time.time()-t0:.1f}s\n")

    t1 = time.time()
    print(f"Phase 2: Testing pol=-44 vs 44-(22+25+52+55) for IDc=1..17 (n_stat={N_STAT}, max {MAX_WORKERS} cores)...")
    results = []
    with ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
        futs = {ex.submit(test_idc, idc): idc for idc in IDCS}
        for fut in as_completed(futs):
            results.append(fut.result())

    results.sort(key=lambda x: x["idc"])
    print(f"\n{'IDc':>3} | {'Process':30s} | {'44-(22+25+52+55)':>22s} | {'pol = -44':>22s} | {'Diff (sigma)':>12s}")
    print("-" * 102)
    for r in results:
        if r["error"]:
            print(f"{r['idc']:3d} | {r['proc']:30s} | ERROR: {r['error']}")
        else:
            s_sub = f"{r['sub_v']: .3E} +- {r['sub_e']:.2E}"
            s_m44 = f"{r['m44_v']: .3E} +- {r['m44_e']:.2E}"
            print(f"{r['idc']:3d} | {r['proc']:30s} | {s_sub:>22s} | {s_m44:>22s} | {r['nsig']:9.2f} σ")
    print(f"\nTotal Phase 2 time: {time.time()-t1:.1f}s")

if __name__ == "__main__":
    main()
