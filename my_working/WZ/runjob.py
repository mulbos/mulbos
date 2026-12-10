import os
import sys
import shutil
import re
import subprocess
from glob import glob
from multiprocessing import Pool

# ==============================================================
# CONFIGURATION & ENVIRONMENT PATHS
# ==============================================================
MAX_WORKERS = 6  # Maximum concurrent local processes (isubmit=0)

home_mulbos = '/home/cuonglevan/mulbos'
LHAPDF = "/home/cuonglevan/LHAPDF"
home = os.getcwd()

mulbos_version_file = os.path.join(home_mulbos, 'mulbos_version.txt')
lhapdf_lib_file = os.path.join(LHAPDF, 'lib', 'libLHAPDF.a')

if os.path.isfile(mulbos_version_file):
    print(f"MulBos path OK: {home_mulbos}")
else:
    print(f"MulBos path NOT OK: {home_mulbos}")
    sys.exit(1)

if os.path.isfile(lhapdf_lib_file):
    print(f"LHAPDF path OK: {LHAPDF}")
else:
    print(f"LHAPDF path NOT OK: {LHAPDF}")
    sys.exit(1)

# Append MulBos process registry to python module search path
sys.path.append(os.path.join(home_mulbos, "processes"))
import processes_list
proce = processes_list.process

LoopInts_old = "LT = $(HOME1)/tools/loops/LoopInts/include"
LoopInts_new = LoopInts_old
LoopQ = "1"

Compiler_old = "FC = ifx"
Compiler_new = "FC = ifx"

PID_TRACKER_FILE = os.path.join(home, "mulbos_pids.txt")
KILL_SCRIPT_FILE = os.path.join(home, "kill_local_jobs.sh")


def replace_text(file_in, file_out, old_text, new_text):
    """Replaces text patterns inside makefiles and card templates."""
    os.system(f"sed 's|{old_text}|{new_text}|g' {file_in} > {file_out}")


def record_pid(pid):
    """Appends running PID to the central tracking registry."""
    with open(PID_TRACKER_FILE, "a") as f:
        f.write(f"{pid}\n")


def setup_kill_utility():
    """Generates an executable bash script to safely terminate active jobs."""
    # Reset PID registry for fresh run
    with open(PID_TRACKER_FILE, "w") as f:
        pass

    kill_content = f"""#!/bin/bash
# Emergency termination script for MulBos runner
echo "Terminating Python orchestrator and active worker processes..."

if [ -f "{PID_TRACKER_FILE}" ]; then
    while IFS= read -r pid; do
        if [ -n "$pid" ] && kill -0 "$pid" 2>/dev/null; then
            echo "Killing tracked process PID: $pid"
            kill -15 "$pid" 2>/dev/null
        fi
    done < "{PID_TRACKER_FILE}"
fi

# Fallback cleanup targeting matching binary signatures
echo "Sending SIGTERM to all running mulbos processes..."
killall -15 mulbos 2>/dev/null
sleep 2

# Force kill residual instances
killall -9 mulbos 2>/dev/null

echo "All matching MulBos processes terminated."
"""
    with open(KILL_SCRIPT_FILE, "w") as f:
        f.write(kill_content)
    os.chmod(KILL_SCRIPT_FILE, 0o755)
    print(f"Emergency termination script initialized: {KILL_SCRIPT_FILE}")


# ==============================================================
# SUBMISSION & COMPUTATION WORKER
# ==============================================================
def submit(args):
    """
    Worker task to compile, configure, and execute a single phase-space job.
    args = (output_dir, recompile_proc, isubmit, IDp, IDc, IDh, 
            i_seed, i_scale_F, i_scale_R, n_stat, energy)
    """
    (output_dir, recompile_proc, isubmit, IDp, IDc, IDh, 
     i_seed, i_scale_F, i_scale_R, n_stat, energy) = args

    i_proc = IDp
    i_comp = IDc

    if IDc == 0:  # Full off-shell mode
        IDh = 444

    polar = str(IDh)
    j_proc_text = str(IDp)
    i_comp_text = str(i_comp)
    postfix = f"_{j_proc_text}_{i_comp_text}_pol{polar}_seed{i_seed}_scale{i_scale_F}_{i_scale_R}"
    N_comps = len(proce[i_proc])

    if i_comp in range(N_comps):
        proc = proce[i_proc][i_comp]
    else:
        print(f"[ERROR] Invalid process/contribution ID: IDp={IDp}, IDc={IDc}")
        return

    process = os.path.join(home_mulbos, 'processes', proc)

    if recompile_proc == 2:
        subprocess.run(["make", "clean"], cwd=process, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        return

    process_lib_file = os.path.join(process, 'libsquaredme.a')
    if not os.path.isfile(process_lib_file) or (recompile_proc == 1):
        replace_text(os.path.join(process, "makefile"), os.path.join(process, "makefile.tmp"), Compiler_old, Compiler_new)
        if LoopQ == "2":
            replace_text(os.path.join(process, "makefile.tmp"), os.path.join(process, "makefile.tmp"), LoopInts_old, LoopInts_new)
        subprocess.run(["make", "-f", "makefile.tmp"], cwd=process, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        temp_makefile = os.path.join(process, "makefile.tmp")
        if os.path.isfile(temp_makefile):
            os.remove(temp_makefile)

    n_stat_in = n_stat
    output_run = os.path.join(output_dir, f"run{postfix}")
    output_dist1 = 'dist'
    output_dist2 = os.path.join(output_run, output_dist1)
    output_print = 'xs.txt'

    # Skip previously finalized tasks
    if os.path.isfile(os.path.join(output_dist2, "dist401")):
        print(f"[SKIP] Completed job found: {output_run}")
        return

    os.makedirs(output_dist2, exist_ok=True)

    # 1. Prepare run-level Makefile
    with open(os.path.join(home_mulbos, 'driver', 'makefile.in'), 'r') as f:
        data = f.read()
        data = data.replace("PROC_INPUT", proc)
        data = data.replace("HOME2_INPUT", home_mulbos)
        data = data.replace("LHAPDF_INPUT", LHAPDF)
        data = data.replace("LoopQ_INPUT", LoopQ)
        data = data.replace(Compiler_old, Compiler_new)
    with open(os.path.join(output_run, 'makefile'), 'w') as f:
        f.write(data)

    # 2. Populate calculation parameters into input.dat
    with open('cards/input.dat.in', 'r') as f:
        data = f.read()
        data = data.replace('PROC_ID_INPUT', j_proc_text)
        data = data.replace('PROC_CONT_INPUT', i_comp_text)
        data = data.replace('RES_INPUT', output_dist1)
        data = data.replace('ECM_INPUT', f"{energy}d0")
        data = data.replace('STAT_INPUT', str(n_stat_in))
        data = data.replace('POLAR_INPUT', polar)
        data = data.replace('SEED_INPUT', str(i_seed))
        data = data.replace('MUF_FAC_INPUT', f"{i_scale_F}d0")
        data = data.replace('MUR_FAC_INPUT', f"{i_scale_R}d0")
    with open(os.path.join(output_run, 'input.dat'), 'w') as f:
        f.write(data)

    # 3. Transfer cuts file and driver Fortran source
    shutil.copy('cards/cuts.dat.in', os.path.join(output_run, 'cuts.dat'))
    shutil.copy(os.path.join(home_mulbos, 'driver', 'main.F'), output_run)

    # 4. Build binary target
    subprocess.run(["make"], cwd=output_run, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

    # 5. Execute binary
    if isubmit == 0:
        print(f"[START] Running: {output_run}")
        log_path = os.path.join(output_run, output_print)
        with open(log_path, "w") as out_file:
            # Spawn executable and register PID for monitoring and emergency kills
            proc_exec = subprocess.Popen(["./mulbos"], cwd=output_run, stdout=out_file, stderr=subprocess.STDOUT)
            record_pid(proc_exec.pid)
            proc_exec.wait()
        print(f"[DONE] Finished: {output_run}")

    elif isubmit == 1:
        if shutil.which("qsub") is None:
            raise RuntimeError("SGE binary 'qsub' was not found in environment PATH.")
        subprocess.run(["qsub", os.path.join(home_mulbos, 'driver', 'sge_submit.sh')], cwd=output_run)

    else:
        print(f"[ERROR] Unsupported submission flag 'isubmit': {isubmit}")


# ==============================================================
# MAIN PIPELINE CONTROLLER
# ==============================================================
def run():
    n_stat = 15
    i_seed = 1

    i_scale_F = 1.0
    i_scale_R = 1.0

    isubmit = 0  # 0: Local execution via multiprocessing; 1: Dispatch to SGE cluster
    CALCULATION = "POLAR_NLOQCDEW"
    recompile_proc = 0

    postfix = ''
    output_dir = f"results_{n_stat}{postfix}"
    energy = 13000

    IDp_range = [1, 2]

    IDc_range_OffShell = [0]
    IDc_range_LO = [1]
    IDc_range_NLOQCD = [1, 2, 3, 4, 5, 6, 7]
    IDc_range_NLOQCDEW = IDc_range_NLOQCD + [8, 9, 10, 11, 12, 13, 14, 15, 16, 17]

    if CALCULATION == "POLAR_NLOQCDEW":
        IDc_range = IDc_range_NLOQCDEW
    elif CALCULATION == "POLAR_NLOQCD":
        IDc_range = IDc_range_NLOQCD
    elif CALCULATION == "POLAR_LO":
        IDc_range = IDc_range_LO
    elif CALCULATION == "off_shell":
        IDc_range = IDc_range_OffShell

    #IDh_range = [22, 55, 52, 25, 44]
    IDh_range = [-44]
    if IDc_range == IDc_range_OffShell:
        IDh_range = [44]

    # Assemble parameter tuples for all tasks
    job_list = []
    for IDp in IDp_range:
        for IDc in IDc_range:
            for IDh in IDh_range:
                job_list.append((output_dir, recompile_proc, isubmit, IDp, IDc, IDh, 
                                 i_seed, i_scale_F, i_scale_R, n_stat, energy))

    print(f"Total jobs scheduled: {len(job_list)}")

    if isubmit == 0:
        setup_kill_utility()
        print(f"Launching execution pool with {MAX_WORKERS} workers...")
        try:
            with Pool(processes=MAX_WORKERS) as pool:
                pool.map(submit, job_list)
        except KeyboardInterrupt:
            print("\n[WARNING] KeyboardInterrupt intercepted. Terminating running worker pool...")
            subprocess.run([KILL_SCRIPT_FILE])
            sys.exit(1)
    else:
        print("Submitting jobs to SGE queue...")
        for job in job_list:
            submit(job)


if __name__ == "__main__":
    run()
