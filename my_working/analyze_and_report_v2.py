import json
import os
import re

with open("/home/cuonglevan/mulbos/my_working/summary_v2.json") as f:
    s = json.load(f)

libs = s["lib_results"]
base = "/home/cuonglevan/mulbos/my_working"
parsed_jobs = []
real_errors = []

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

    val = m_val.group(1) if m_val else "NOT_FOUND"
    err = m_err.group(1) if m_err else "NOT_FOUND"
    n_nan = int(m_nan.group(1)) if m_nan else -1
    n_bad = int(m_bad.group(1)) if m_bad else -1
    n_gram = int(m_gram.group(1)) if m_gram else -1

    errs = []
    for line in txt.splitlines():
        ll = line.lower()
        if "cross_section_error" in ll or "number of nan points" in ll:
            continue
        if line.strip().strip("*") == "":
            continue
        if any(k in ll for k in ["forrtl", "severe", "fatal", "abort", "segfault"]):
            errs.append(line.strip())

    entry = {
        "channel": j["channel"],
        "IDp": j["IDp"],
        "IDc": j["IDc"],
        "IDh": j["IDh"],
        "proc": j["proc"],
        "status": j["status"],
        "run_time": j["run_time"],
        "xs_val": val,
        "xs_err": err,
        "n_nan": n_nan,
        "n_bad": n_bad,
        "n_gram": n_gram,
        "errs": errs,
    }
    parsed_jobs.append(entry)
    if j["status"] != "ok" or val == "NOT_FOUND" or errs or n_nan > 0:
        real_errors.append(entry)

print("Libs OK:", sum(1 for x in libs if x["status"] == "ok"), "/", len(libs))
print("Jobs OK:", sum(1 for x in parsed_jobs if x["status"] == "ok"), "/", len(parsed_jobs))
print("Real errors / NaN:", len(real_errors))
print("n_bad > 0:", [(x["IDp"], x["IDc"], x["proc"], x["n_bad"]) for x in parsed_jobs if x["n_bad"] > 0])
print("n_gram > 0:", [(x["IDp"], x["IDc"], x["proc"], x["n_gram"]) for x in parsed_jobs if x["n_gram"] > 0])

lines = []
lines.append("# Báo cáo Kiểm thử MulBos v1.0 sau Cập nhật (`b0450602`) trên WSL2")
lines.append("")
lines.append("## 1. Thông tin Cập nhật & Môi trường")
lines.append("- **Commit kiểm thử**: `b0450602698d9c04ecda467f788a9c249e61ca1e` (cập nhật từ `63503f3b` qua `git pull`)")
lines.append("- **Các thay đổi chính từ tác giả trong bản cập nhật (`63503f3b..b0450602`)**:")
lines.append("  1. `tools/utilities/xsection.F` (dòng 636): sửa `format (A, E9.3, '  ', E14.8, '  ', E14.8)` thành `format (A, E10.3, '  ', E15.8, '  ', E15.8)` -> **đã khắc phục hoàn toàn** 3 remark biên dịch `remark #8291` của `ifx`.")
lines.append("  2. `run_templates/{WZ,WpWm,ZZ}/run_*.py`: bỏ đoạn ghi đè `if (IDc==0): IDh = 444`, thống nhất dùng `IDh = 44` cho cả `off_shell` (`IDc = 0`).")
lines.append("  3. `.gitignore`: thêm `./tools/loops/LoopInts/build/`.")
lines.append("  4. `manual/Manual.tex`, `manual/Manual.pdf`, `AUTHORS.md`: chỉnh sửa nhỏ về trình bày và danh sách tác giả.")
lines.append("- **Môi trường & Cấu hình chạy**:")
lines.append("  - WSL2 Ubuntu 24.04 (`ifx 2026.0.0`, `gcc 13.3.0`, `LHAPDF 6.5.6`)")
lines.append("  - `n_stat = 10` ($2^{10} = 1024$ điểm mỗi quá trình con), tối đa **6 cores** (`max_workers = 6`, `OMP_NUM_THREADS = 1`)")
lines.append("  - `IDh = 44` cho toàn bộ 152 quá trình con (cả `IDc = 0` và `IDc >= 1`)")
lines.append("")
lines.append("## 2. Tổng quan Kết quả Biên dịch & Thực thi")
lines.append("- **Biên dịch thư viện nền (`python3 setup.py`)**: Thành công (exit code `0`), **0 lỗi**, **0 cảnh báo/remark** (`xsection.F` đã sạch hoàn toàn).")
lines.append(f"- **Biên dịch thư viện quá trình con (`processes/*`)**: **{sum(1 for x in libs if x['status']=='ok')}/{len(libs)}** thành công trong **69.3s** (0 lỗi, 0 cảnh báo).")
lines.append(f"- **Biên dịch driver & Chạy toàn bộ quá trình con trong `Manual.pdf`**: **{sum(1 for x in parsed_jobs if x['status']=='ok')}/{len(parsed_jobs)}** thành công trong **42.4s**.")
lines.append("- **Kiểm tra lỗi thực thi & giá trị số**:")
lines.append(f"  - Lỗi runtime / thiếu `Cross_section_value` / `NaN > 0`: **{len(real_errors)}**")
lines.append(f"  - `bad points > 0`: **{sum(1 for x in parsed_jobs if x['n_bad'] > 0)}** (`IDp=1, IDc=15` `ppWZ/UDbarWpZgam-fin-decayZ`: `bad = 1`)")
lines.append(f"  - `bad gram det. points (boxes) > 0`: **{sum(1 for x in parsed_jobs if x['n_gram'] > 0)}** (`IDp=5, IDc=1` `ppWW/glugluWW-loop`: `gram = 4`; `IDp=10, IDc=1` `ppZZ/glugluZZ-loop`: `gram = 14`)")
lines.append("")
lines.append("## 3. Đánh giá Các Vấn đề Còn Lại (nếu có)")
lines.append("1. **Lỗi biên dịch / chạy quá trình con**: **Không còn lỗi nào** (0 lỗi biên dịch ở `setup.py` lẫn 136 thư viện quá trình con, 0 lỗi chạy ở cả 152 quá trình con, `off_shell` với `IDh = 44` chạy bình thường).")
lines.append("2. **Các lưu ý vận hành trong `run_templates/*/run_*.py` (chưa thay đổi ở bản push này)**:")
lines.append("   - Vẫn cần `source /opt/intel/oneapi/setvars.sh` trước khi chạy nếu `ifx` chưa có sẵn trong `PATH`.")
lines.append("   - Người dùng vẫn cần tự sửa biến `home_mulbos` và `LHAPDF` trong `run_WZ.py`, `run_WpWm.py`, `run_ZZ.py` cho phù hợp với máy cá nhân.")
lines.append("   - Khi `isubmit = 0`, `run_*.py` vẫn dùng `./mulbos > xs.txt &` chạy nền tất cả job cùng lúc mà chưa có cơ chế giới hạn số core (nếu muốn giới hạn core như 6 cores cần dùng script điều phối ngoài).")
lines.append("   - `n_stat` mặc định trong `run_WZ.py` và `run_ZZ.py` là `15`, còn `run_WpWm.py` là `10`.")
lines.append("")
lines.append("## 4. Bảng Kết quả Chi tiết 152 Quá trình con (`b0450602`)")
lines.append("")

groups = [
    ("4.1. Kênh $W^+Z$ (`IDp = 1`)", [1]),
    ("4.2. Kênh $W^-Z$ (`IDp = 2`)", [2]),
    ("4.3. Kênh $W^+W^-$ (`IDp = 3, 4, 5, 6, 7`)", [3, 4, 5, 6, 7]),
    ("4.4. Kênh $ZZ$ (`IDp = 8, 9, 10, 11, 12`)", [8, 9, 10, 11, 12]),
]

for title, idps in groups:
    lines.append(f"### {title}")
    lines.append("| IDp | IDc | IDh | Tên quá trình con | Trạng thái | Cross section [pb] | Sai số [pb] | Thời gian chạy (s) | Ghi chú |")
    lines.append("|---:|---:|---:|---|:---:|---:|---:|---:|---|")
    for j in parsed_jobs:
        if j["IDp"] not in idps:
            continue
        notes = []
        if j["n_nan"] > 0:
            notes.append(f"NaN={j['n_nan']}")
        if j["n_bad"] > 0:
            notes.append(f"bad={j['n_bad']}")
        if j["n_gram"] > 0:
            notes.append(f"gram={j['n_gram']}")
        note_str = ", ".join(notes) if notes else "OK"
        lines.append(
            f"| {j['IDp']} | {j['IDc']} | {j['IDh']} | `{j['proc']}` | {j['status'].upper()} | `{j['xs_val']}` | `{j['xs_err']}` | {j['run_time']:.2f} | {note_str} |"
        )
    lines.append("")

out_path = "/mnt/c/Users/Cuong/OneDrive/Desktop/Cuongworking/mulbos_test_report_v2.md"
with open(out_path, "w", encoding="utf-8") as f:
    f.write("\n".join(lines))
print("Wrote", out_path)
