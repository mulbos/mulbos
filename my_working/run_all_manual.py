import os
import sys
import time
import json
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed

HOME_MULBOS = "/home/cuonglevan/mulbos"
LHAPDF = "/home/cuonglevan/LHAPDF"
MY_WORKING = os.path.join(HOME_MULBOS, "my_working")

sys.path.insert(0, os.path.join(HOME_MULBOS, "processes"))
import processes_list
proce = processes_list.process

N_STAT = 10
I_SEED = 1
I_SCALE_F = 1.0
I_SCALE_R = 1.0
ENERGY = 13000
MAX_WORKERS = 6

# All subprocesses listed in Manual.pdf (Appendix A)
# (channel_dir, IDp, IDc_list)
MANUAL_TASKS = [
    # W+Z and W-Z (Tables 2, 3)
    ("WZ", 1, list(range(0, 18))),
    ("WZ", 2, list(range(0, 18))),
    # W+W- (Tables 4, 5, 6, 7)
    ("WpWm", 3, list(range(0, 18))),
    ("WpWm", 4, list(range(0, 18))),
    ("WpWm", 5, [1]),
    ("WpWm", 6, list(range(0, 22))),
    ("WpWm", 7, [1]),
    # ZZ (Tables 8, 9, 10, 11)
    ("ZZ", 8, list(range(0, 18))),
    ("ZZ", 9, list(range(0, 18))),
    ("ZZ", 10, [1]),
    ("ZZ", 11, list(range(0, 18))),
    ("ZZ", 12, [0]),
]

def compile_process_lib(proc):
    proc_dir = os.path.join(HOME_MULBOS, "processes", proc)
    t0 = time.time()
    if not os.path.isdir(proc_dir):
        return {
            "proc": proc,
            "status": "missing_dir",
            "returncode": -1,
            "elapsed": 0.0,
            "output": f"Directory not found: {proc_dir}",
        }
    # Clean and build to observe all compiler warnings/errors
    cmd = "make clean >/dev/null 2>&1; make"
    res = subprocess.run(
        ["bash", "-c", cmd],
        cwd=proc_dir,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
    )
    elapsed = time.time() - t0
    lib_exists = os.path.isfile(os.path.join(proc_dir, "libsquaredme.a"))
    return {
        "proc": proc,
        "status": "ok" if (res.returncode == 0 and lib_exists) else "error",
        "returncode": res.returncode,
        "lib_exists": lib_exists,
        "elapsed": round(elapsed, 2),
        "output": res.stdout[-4000:] if res.stdout else "",
    }

def run_single_job(channel, IDp, IDc, IDh):
    proc = proce[IDp][IDc]
    work_channel_dir = os.path.join(MY_WORKING, channel)
    output_dir = os.path.join(work_channel_dir, f"results_{N_STAT}")
    postfix = f"_{IDp}_{IDc}_pol{IDh}_seed{I_SEED}_scale{I_SCALE_F}_{I_SCALE_R}"
    output_run = os.path.join(output_dir, f"run{postfix}")
    output_dist1 = "dist"
    output_dist2 = os.path.join(output_run, output_dist1)
    os.makedirs(output_dist2, exist_ok=True)

    # makefile
    with open(os.path.join(HOME_MULBOS, "driver", "makefile.in"), "r") as f:
        data = f.read()
    data = data.replace("PROC_INPUT", proc)
    data = data.replace("HOME2_INPUT", HOME_MULBOS)
    data = data.replace("LHAPDF_INPUT", LHAPDF)
    data = data.replace("LoopQ_INPUT", "1")
    with open(os.path.join(output_run, "makefile"), "w") as f:
        f.write(data)

    # input.dat
    with open(os.path.join(work_channel_dir, "cards", "input.dat.in"), "r") as f:
        data = f.read()
    data = data.replace("PROC_ID_INPUT", str(IDp))
    data = data.replace("PROC_CONT_INPUT", str(IDc))
    data = data.replace("RES_INPUT", output_dist1)
    data = data.replace("ECM_INPUT", f"{ENERGY}d0")
    data = data.replace("STAT_INPUT", str(N_STAT))
    data = data.replace("POLAR_INPUT", str(IDh))
    data = data.replace("SEED_INPUT", str(I_SEED))
    data = data.replace("MUF_FAC_INPUT", f"{I_SCALE_F}d0")
    data = data.replace("MUR_FAC_INPUT", f"{I_SCALE_R}d0")
    with open(os.path.join(output_run, "input.dat"), "w") as f:
        f.write(data)

    # cuts.dat
    shutil.copy2(
        os.path.join(work_channel_dir, "cards", "cuts.dat.in"),
        os.path.join(output_run, "cuts.dat"),
    )
    # main.F
    shutil.copy2(
        os.path.join(HOME_MULBOS, "driver", "main.F"),
        os.path.join(output_run, "main.F"),
    )

    t0 = time.time()
    # Compile driver
    mk = subprocess.run(
        ["make"],
        cwd=output_run,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
    )
    compile_time = time.time() - t0
    if mk.returncode != 0 or not os.path.isfile(os.path.join(output_run, "mulbos")):
        return {
            "channel": channel,
            "IDp": IDp,
            "IDc": IDc,
            "IDh": IDh,
            "proc": proc,
            "stage": "compile_driver",
            "status": "error",
            "returncode": mk.returncode,
            "compile_time": round(compile_time, 2),
            "run_time": 0.0,
            "output": mk.stdout[-3000:],
        }

    # Execute ./mulbos
    t1 = time.time()
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"
    run_res = subprocess.run(
        ["./mulbos"],
        cwd=output_run,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        env=env,
        timeout=600,
    )
    run_time = time.time() - t1

    xs_path = os.path.join(output_run, "xs.txt")
    with open(xs_path, "w") as f:
        f.write(run_res.stdout)

    dist_files = sorted(os.listdir(output_dist2)) if os.path.isdir(output_dist2) else []
    has_dist = "dist401" in dist_files

    # Extract cross section line if present
    xs_line = ""
    for line in run_res.stdout.splitlines():
        if "Total" in line or "+-" in line or "cross section" in line.lower() or "nan" in line.lower():
            xs_line += line.strip() + " | "

    return {
        "channel": channel,
        "IDp": IDp,
        "IDc": IDc,
        "IDh": IDh,
        "proc": proc,
        "stage": "run",
        "status": "ok" if (run_res.returncode == 0 and has_dist) else "error",
        "returncode": run_res.returncode,
        "has_dist401": has_dist,
        "num_dist_files": len(dist_files),
        "compile_time": round(compile_time, 2),
        "run_time": round(run_time, 2),
        "xs_summary": xs_line[:500],
        "tail": run_res.stdout[-1500:] if run_res.returncode != 0 or not has_dist else "",
    }

def main():
    # Collect unique proc directories in order
    unique_procs = []
    seen = set()
    jobs = []
    for channel, IDp, idc_list in MANUAL_TASKS:
        for IDc in idc_list:
            proc = proce[IDp][IDc]
            if proc not in seen:
                seen.add(proc)
                unique_procs.append(proc)
            IDh = 44
            jobs.append((channel, IDp, IDc, IDh))

    print(f"Total jobs: {len(jobs)}, Unique proc libs: {len(unique_procs)}, Max workers: {MAX_WORKERS}")

    t_start = time.time()
    lib_results = []
    with ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
        futs = {ex.submit(compile_process_lib, p): p for p in unique_procs}
        for i, fut in enumerate(as_completed(futs), 1):
            r = fut.result()
            lib_results.append(r)
            if r["status"] != "ok":
                print(f"[LIB ERROR] {r['proc']}: rc={r['returncode']}")
            elif i % 20 == 0 or i == len(unique_procs):
                print(f"[LIB] {i}/{len(unique_procs)} compiled")

    t_libs = time.time() - t_start
    print(f"Phase 1 (libs) done in {t_libs:.1f}s")

    job_results = []
    t_run_start = time.time()
    with ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
        futs = {ex.submit(run_single_job, ch, idp, idc, idh): (ch, idp, idc, idh) for ch, idp, idc, idh in jobs}
        for i, fut in enumerate(as_completed(futs), 1):
            r = fut.result()
            job_results.append(r)
            if r["status"] != "ok":
                print(f"[RUN ERROR] {r['channel']} IDp={r['IDp']} IDc={r['IDc']} ({r['proc']}): stage={r['stage']} rc={r['returncode']}")
            elif i % 20 == 0 or i == len(jobs):
                print(f"[RUN] {i}/{len(jobs)} completed")

    t_runs = time.time() - t_run_start
    print(f"Phase 2 (runs) done in {t_runs:.1f}s")

    summary = {
        "n_stat": N_STAT,
        "max_workers": MAX_WORKERS,
        "lib_compile_time_s": round(t_libs, 2),
        "run_time_s": round(t_runs, 2),
        "lib_results": lib_results,
        "job_results": sorted(job_results, key=lambda x: (x["IDp"], x["IDc"])),
    }
    out_json = os.path.join(MY_WORKING, "summary_v2.json")
    with open(out_json, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"Saved summary to {out_json}")

if __name__ == "__main__":
    main()
