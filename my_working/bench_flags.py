import os
import re
import time
import shutil
import subprocess

HOME_MULBOS = "/home/cuonglevan/mulbos"
MY_WORK = os.path.join(HOME_MULBOS, "my_working")
LOG_OUT = "/mnt/c/Users/Cuong/OneDrive/Desktop/Cuongworking/mulbos_flags_benchmark.log"

TESTS = [
    ("ZZ", 11, 8, 44, "ppZZ/BbarBZZ-virtEW"),
    ("ZZ", 10, 1, 44, "ppZZ/glugluZZ-loop"),
    ("WZ", 1, 2, 44, "ppWZ/UDbarWpZ-virtQCD"),
]

def run_cmd(cmd, cwd):
    res = subprocess.run(
        ["bash", "-c", f"source /opt/intel/oneapi/setvars.sh >/dev/null 2>&1 && {cmd}"],
        cwd=cwd,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
    )
    if res.returncode != 0:
        raise RuntimeError(f"Command failed ({res.returncode}) in {cwd}: {cmd}\n{res.stdout[-1500:]}")
    return res.stdout

def parse_xs(xs_path):
    with open(xs_path) as f:
        txt = f.read()
    def get_pat(pat, default="NOT_FOUND"):
        m = re.search(pat, txt)
        return m.group(1) if m else default
    return {
        "val": float(get_pat(r"Cross_section_value:\s*([+-]?\S+)", "nan")),
        "err": float(get_pat(r"Cross_section_error:\s*([+-]?\S+)", "nan")),
        "val_str": get_pat(r"Cross_section_value:\s*([+-]?\S+)"),
        "err_str": get_pat(r"Cross_section_error:\s*([+-]?\S+)"),
        "nan": int(get_pat(r"Number of NaN points:\s*(\d+)", "-1")),
        "bad": int(get_pat(r"Number of bad points:\s*(\d+)", "-1")),
        "gram": int(get_pat(r"Number of bad gram det\. points \(boxes\):\s*(\d+)", "-1")),
    }

def parse_dist(dist_path):
    vals = []
    with open(dist_path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            parts = s.split()
            if len(parts) >= 3:
                try:
                    x = float(parts[0])
                    y = float(parts[1])
                    e = float(parts[2])
                    vals.append((x, y, e))
                except ValueError:
                    pass
    return vals

def compare_dists(dir_base, dir_opt):
    files = sorted(f for f in os.listdir(dir_base) if f.startswith("dist4"))[:5]
    report = []
    for fn in files:
        p1 = os.path.join(dir_base, fn)
        p2 = os.path.join(dir_opt, fn)
        if not os.path.isfile(p2):
            continue
        b1 = parse_dist(p1)
        b2 = parse_dist(p2)
        n_nonzero = 0
        max_abs = 0.0
        max_rel = 0.0
        for (x1, y1, _), (x2, y2, _) in zip(b1, b2):
            diff = abs(y2 - y1)
            if diff > max_abs:
                max_abs = diff
            if abs(y1) > 1e-30:
                n_nonzero += 1
                rel = diff / abs(y1)
                if rel > max_rel:
                    max_rel = rel
        report.append((fn, len(b1), n_nonzero, max_abs, max_rel))
    return report

def run_suite(tag, opt_flags=False):
    # Reset repo makefiles first
    run_cmd("git checkout -- tools/ processes/", HOME_MULBOS)

    if opt_flags:
        # Patch LoopInts makefile: -O3 -xHost -fp-model precise (remove -g -fpe0)
        lp_mk = os.path.join(HOME_MULBOS, "tools/loops/LoopInts/makefile")
        with open(lp_mk) as f:
            s = f.read()
        s = s.replace(
            "FFLAGS = -O2 -g -extend-source -warn truncated_source -assume bscc -fpe0",
            "FFLAGS = -O3 -xHost -fp-model precise -extend-source -warn truncated_source -assume bscc",
        )
        with open(lp_mk, "w") as f:
            f.write(s)

        # Patch utilities, FormCalc_Tools, basesv5.1 makefiles
        for rel in [
            "tools/utilities/makefile",
            "tools/FormCalc_Tools/makefile",
            "tools/integrators/basesv5.1/makefile",
        ]:
            p = os.path.join(HOME_MULBOS, rel)
            with open(p) as f:
                s = f.read()
            s = s.replace("FFLAGS1 = ", "FFLAGS1 = -O3 -xHost -fp-model precise ")
            s = s.replace("FFLAGS2 = -extend-source", "FFLAGS2 = -O3 -xHost -fp-model precise -extend-source")
            s = s.replace("FFLAGS = -extend-source", "FFLAGS = -O3 -xHost -fp-model precise -extend-source")
            with open(p, "w") as f:
                f.write(s)

    # Rebuild LoopInts cleanly + setup.py
    run_cmd("rm -rf build && make -j6", os.path.join(HOME_MULBOS, "tools/loops/LoopInts"))
    run_cmd("python3 setup.py", HOME_MULBOS)

    results = {}
    for ch, idp, idc, idh, proc in TESTS:
        proc_dir = os.path.join(HOME_MULBOS, "processes", proc)
        if opt_flags:
            pmk = os.path.join(proc_dir, "makefile")
            with open(pmk) as f:
                s = f.read()
            s = s.replace("FFLAGS = -O2 -g -extend-source", "FFLAGS = -O3 -xHost -fp-model precise -extend-source")
            s = s.replace("FFLAGS = -extend-source", "FFLAGS = -O3 -xHost -fp-model precise -extend-source")
            with open(pmk, "w") as f:
                f.write(s)
        run_cmd("make clean && make", proc_dir)

        run_dir = os.path.join(MY_WORK, ch, "results_10", f"run_{idp}_{idc}_pol{idh}_seed1_scale1.0_1.0")
        if opt_flags:
            rmk = os.path.join(run_dir, "makefile")
            with open(rmk) as f:
                s = f.read()
            s = s.replace("FFLAGS = -extend-source", "FFLAGS = -O3 -xHost -fp-model precise -extend-source")
            with open(rmk, "w") as f:
                f.write(s)

        run_cmd("make clean && make", run_dir)
        run_cmd("rm -rf dist && mkdir -p dist", run_dir)
        t0 = time.time()
        run_cmd("OMP_NUM_THREADS=1 ./mulbos > xs_bench.txt 2>&1", run_dir)
        dt = time.time() - t0

        snap_dir = os.path.join(MY_WORK, f"bench_{tag}", f"{idp}_{idc}")
        if os.path.exists(snap_dir):
            shutil.rmtree(snap_dir)
        os.makedirs(snap_dir, exist_ok=True)
        shutil.copy2(os.path.join(run_dir, "xs_bench.txt"), os.path.join(snap_dir, "xs.txt"))
        shutil.copytree(os.path.join(run_dir, "dist"), os.path.join(snap_dir, "dist"))

        xs = parse_xs(os.path.join(snap_dir, "xs.txt"))
        xs["time_s"] = dt
        results[(idp, idc)] = xs
        print(f"[{tag}] {proc}: time={dt:.2f}s, xs={xs['val_str']} +- {xs['err_str']}, gram={xs['gram']}")
    return results

def main():
    print("Running BASELINE...")
    base = run_suite("base", opt_flags=False)
    print("Running OPTIMIZED (-O3 -xHost -fp-model precise, no -g -fpe0)...")
    opt = run_suite("opt", opt_flags=True)
    # Restore clean repo state
    run_cmd("git checkout -- tools/ processes/", HOME_MULBOS)

    lines = []
    lines.append("================================================================================")
    lines.append("MULBOS COMPILER FLAGS A/B BENCHMARK & PRECISION VERIFICATION LOG")
    lines.append("================================================================================")
    lines.append("Baseline  : Default upstream flags (LoopInts: -O2 -g -fpe0; others: -extend-source / -O2 -g)")
    lines.append("Optimized : -O3 -xHost -fp-model precise (no -g, no -fpe0 in LoopInts)")
    lines.append("Settings  : n_stat = 10 (2^10 = 1024 pts/iter), RANDOM_SEED = 1, IDh = 44, single-core")
    lines.append("Unweighted: OFF (reverted to clean upstream)")
    lines.append("")

    for ch, idp, idc, idh, proc in TESTS:
        b = base[(idp, idc)]
        o = opt[(idp, idc)]
        speedup = b["time_s"] / o["time_s"] if o["time_s"] > 0 else 0.0
        rel_xs = abs(o["val"] - b["val"]) / abs(b["val"]) if b["val"] != 0 else 0.0
        rel_err = abs(o["err"] - b["err"]) / abs(b["err"]) if b["err"] != 0 else 0.0

        lines.append(f"--------------------------------------------------------------------------------")
        lines.append(f"Process: {proc} (IDp={idp}, IDc={idc}, IDh={idh})")
        lines.append(f"  Runtime (s)     : Base = {b['time_s']:.3f}s | Opt = {o['time_s']:.3f}s | Speedup = {speedup:.2f}x")
        lines.append(f"  Cross section   : Base = {b['val_str']}")
        lines.append(f"                    Opt  = {o['val_str']}")
        lines.append(f"                    Rel diff = {rel_xs:.3e}")
        lines.append(f"  MC Error        : Base = {b['err_str']}")
        lines.append(f"                    Opt  = {o['err_str']}")
        lines.append(f"                    Rel diff = {rel_err:.3e}")
        lines.append(f"  Stability (NaN/bad/gram): Base = {b['nan']}/{b['bad']}/{b['gram']} | Opt = {o['nan']}/{o['bad']}/{o['gram']}")

        drep = compare_dists(
            os.path.join(MY_WORK, "bench_base", f"{idp}_{idc}", "dist"),
            os.path.join(MY_WORK, "bench_opt", f"{idp}_{idc}", "dist"),
        )
        lines.append("  Distributions (bin-by-bin comparison, dist401..dist405):")
        for fn, nbins, nnz, mabs, mrel in drep:
            lines.append(f"    {fn}: bins={nbins}, nonzero={nnz}, max_abs_diff={mabs:.3e}, max_rel_diff={mrel:.3e}")
        lines.append("")

    with open(LOG_OUT, "w", encoding="utf-8") as f:
        f.write("\n".join(lines))
    print(f"Saved benchmark log to {LOG_OUT}")

if __name__ == "__main__":
    main()
