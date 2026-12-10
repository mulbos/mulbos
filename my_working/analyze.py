import json
import os
import re

with open("/home/cuonglevan/mulbos/my_working/summary.json") as f:
    s = json.load(f)

print("=== LIBS ===")
print("Total:", len(s["lib_results"]), "OK:", sum(1 for x in s["lib_results"] if x["status"] == "ok"))
lib_issues = []
for x in s["lib_results"]:
    for line in x["output"].splitlines():
        ll = line.lower()
        if any(k in ll for k in ["warning", "error", "remark", "fatal"]):
            lib_issues.append((x["proc"], line))
print("Lib warnings/remarks/errors:", len(lib_issues))
for p, l in lib_issues[:20]:
    print(f"  [{p}] {l}")

print("\n=== JOBS ===")
print("Total:", len(s["job_results"]), "OK:", sum(1 for x in s["job_results"] if x["status"] == "ok"))

base = "/home/cuonglevan/mulbos/my_working"
parsed_jobs = []
issues = []

for j in s["job_results"]:
    xs_path = os.path.join(
        base, j["channel"], "results_10",
        f"run_{j['IDp']}_{j['IDc']}_pol{j['IDh']}_seed1_scale1.0_1.0",
        "xs.txt"
    )
    with open(xs_path) as xf:
        txt = xf.read()

    m_val = re.search(r"Cross_section_value:\s*([+-]?\S+)", txt)
    m_err = re.search(r"Cross_section_error:\s*([+-]?\S+)", txt)
    m_nan = re.search(r"Number of NaN points:\s*(\d+)", txt)
    m_bad = re.search(r"Number of bad points:\s*(\d+)", txt)
    m_gram = re.search(r"Number of bad gram det\. points \(boxes\):\s*(\d+)", txt)
    m_bef = re.search(r"Number of before-cut points:\s*(\d+)", txt)
    m_aft = re.search(r"Number of after-cut points:\s*(\d+)", txt)

    val = m_val.group(1) if m_val else "NOT_FOUND"
    err = m_err.group(1) if m_err else "NOT_FOUND"
    n_nan = int(m_nan.group(1)) if m_nan else -1
    n_bad = int(m_bad.group(1)) if m_bad else -1
    n_gram = int(m_gram.group(1)) if m_gram else -1
    n_bef = int(m_bef.group(1)) if m_bef else -1
    n_aft = int(m_aft.group(1)) if m_aft else -1

    real_err = []
    for line in txt.splitlines():
        ll = line.lower()
        if "cross_section_error" in ll or "number of nan points" in ll:
            continue
        if any(k in ll for k in ["forrtl", "severe", "fatal", "abort", "segfault", "nan", "inf", "****"]):
            real_err.append(line.strip())

    entry = {
        "channel": j["channel"],
        "IDp": j["IDp"],
        "IDc": j["IDc"],
        "IDh": j["IDh"],
        "proc": j["proc"],
        "status": j["status"],
        "compile_time": j["compile_time"],
        "run_time": j["run_time"],
        "xs_val": val,
        "xs_err": err,
        "n_bef": n_bef,
        "n_aft": n_aft,
        "n_nan": n_nan,
        "n_bad": n_bad,
        "n_gram": n_gram,
        "num_dist_files": j["num_dist_files"],
        "real_err": real_err,
    }
    parsed_jobs.append(entry)

    if (
        j["status"] != "ok"
        or val == "NOT_FOUND"
        or n_nan > 0
        or n_bad > 0
        or n_gram > 0
        or real_err
        or "nan" in val.lower()
    ):
        issues.append(entry)

print(f"Jobs with issues (NaN > 0, bad > 0, gram > 0, missing xs, runtime err): {len(issues)}")
for e in issues:
    print(f"  {e['channel']} IDp={e['IDp']} IDc={e['IDc']} ({e['proc']}): xs={e['xs_val']} +- {e['xs_err']} nan={e['n_nan']} bad={e['n_bad']} gram={e['n_gram']} errs={e['real_err'][:2]}")

with open("/home/cuonglevan/mulbos/my_working/parsed_summary.json", "w") as f:
    json.dump({"lib_results": s["lib_results"], "jobs": parsed_jobs}, f, indent=2)
