import json

with open("/home/cuonglevan/mulbos/my_working/parsed_summary.json") as f:
    d = json.load(f)

jobs = d["jobs"]
libs = d["lib_results"]

lines = []
lines.append("# Báo cáo Cài đặt và Kiểm thử Chương trình MulBos v1.0 trên WSL2")
lines.append("")
lines.append("## 1. Thông tin Môi trường & Cấu hình")
lines.append("- **Repository**: `https://github.com/mulbos/mulbos` (clone tại `~/mulbos` trên WSL2 Ubuntu)")
lines.append("- **Hệ điều hành**: Linux `6.6.114.1-microsoft-standard-WSL2` (Ubuntu 24.04 trên WSL2, x86_64, 12 logical cores)")
lines.append("- **Trình biên dịch**:")
lines.append("  - Fortran: Intel `ifx (IFX) 2026.0.0 20260331` (từ `/opt/intel/oneapi/setvars.sh`)")
lines.append("  - C: `gcc 13.3.0`")
lines.append("  - Python: `python3`")
lines.append("- **Thư viện ngoài**: `LHAPDF 6.5.6` tại `/home/cuonglevan/LHAPDF` (có sẵn các bộ PDF `LUXqed17_plus_PDF4LHC15_nnlo_30` và `NNPDF31_nnlo_as_0118_luxqed`)")
lines.append("- **Cấu hình chạy kiểm thử**:")
lines.append("  - Số điểm Monte Carlo: `n_stat = 10` ($2^{10} = 1024$ điểm cho mỗi quá trình con)")
lines.append("  - Số lõi sử dụng tối đa: **6 cores** (`ThreadPoolExecutor(max_workers=6)`, `OMP_NUM_THREADS=1`)")
lines.append("  - Năng lượng va chạm: $\\sqrt{s} = 13000\\text{ GeV}$, `i_seed = 1`, `i_scale_F = 1.0`, `i_scale_R = 1.0`")
lines.append("  - Trạng thái phân cực kiểm thử: `IDh = 444` cho off-shell (`IDc = 0`) và `IDh = 44` (Unpolarized DPA) cho tất cả các đóng góp phân cực (`IDc >= 1`)")
lines.append("")
lines.append("## 2. Tổng quan Kết quả Biên dịch & Thực thi")
lines.append(f"- **Biên dịch thư viện nền (`python3 setup.py`)**: Thành công (exit code `0`). Cả 4 thư viện (`FormCalc_Tools/libutil.a`, `basesv5.1/libbases.a`, `LoopInts/build/liboopints.a`, `utilities/libutilities.a`) đều biên dịch thành công.")
lines.append(f"- **Biên dịch thư viện quá trình con (`processes/*`)**: **{sum(1 for x in libs if x['status']=='ok')}/{len(libs)}** thư viện duy nhất thành công (thời gian wall-clock: **66.3s** trên tối đa 6 cores, **0 lỗi**, **0 cảnh báo**).")
lines.append(f"- **Biên dịch driver & Chạy toàn bộ quá trình con trong `Manual.pdf`**: **{sum(1 for j in jobs if j['status']=='ok')}/{len(jobs)}** quá trình con hoàn thành thành công với file kết quả `xs.txt` và các histogram `dist/dist401+` (thời gian wall-clock chạy Phase 2: **45.3s** trên tối đa 6 cores).")
lines.append("- **Kiểm tra giá trị số**:")
lines.append(f"  - Số quá trình con có `NaN` (`Number of NaN points > 0`): **{sum(1 for j in jobs if j['n_nan'] > 0)}**")
lines.append(f"  - Số quá trình con có `bad points > 0`: **{sum(1 for j in jobs if j['n_bad'] > 0)}** (`IDp=1, IDc=15` `ppWZ/UDbarWpZgam-fin-decayZ`: 1 điểm)")
lines.append(f"  - Số quá trình con có `bad gram det. points (boxes) > 0`: **{sum(1 for j in jobs if j['n_gram'] > 0)}** (`IDp=5, IDc=1` `ppWW/glugluWW-loop`: 4 điểm; `IDp=10, IDc=1` `ppZZ/glugluZZ-loop`: 14 điểm)")
lines.append("")
lines.append("## 3. Các Vấn đề Phát sinh & Lưu ý Khi Cài đặt / Chạy")
lines.append("### 3.1. Các vấn đề cần xử lý để biên dịch và chạy được")
lines.append("1. **Môi trường Intel `ifx` không tự nạp trong shell mặc định**:")
lines.append("   - `setup.py`, `driver/makefile.in`, và `run_templates/*/run_*.py` mặc định dùng `FC = ifx`. Trên WSL mặc định `ifx` chưa nằm trong `PATH`. Cần chạy `source /opt/intel/oneapi/setvars.sh` trước khi gọi `setup.py` hoặc biên dịch/chạy các quá trình con (hoặc đổi `Compiler_new = \"FC = gfortran\"` nếu không dùng `ifx`).")
lines.append("2. **Đường dẫn hardcode trong `run_templates/*/run_*.py`**:")
lines.append("   - Các file `run_WZ.py`, `run_WpWm.py`, `run_ZZ.py` đang hardcode `home_mulbos` và `LHAPDF` theo máy của tác giả (`/hdd1/...` hoặc `/home/ldninh/...`). Cần cập nhật lại thành `/home/cuonglevan/mulbos` và `/home/cuonglevan/LHAPDF`.")
lines.append("3. **Cơ chế chạy song song khi `isubmit = 0` trong `run_*.py` không giới hạn số core & có nguy cơ race condition**:")
lines.append("   - Trong `run_WZ.py`, `run_WpWm.py`, `run_ZZ.py`, khi `isubmit = 0`, script dùng `os.system(\"./mulbos > xs.txt &\")` để đẩy **toàn bộ** các job vào chạy nền cùng lúc (không giới hạn số tiến trình đồng thời), dễ làm quá tải CPU/RAM nếu chạy toàn bộ quá trình con.")
lines.append("   - Nếu `recompile_proc = 1` hoặc `libsquaredme.a` chưa tồn tại, việc chạy nhiều phân cực (`IDh`) hoặc nhiều job song song có thể gây xung đột ghi đè `makefile.tmp` trong cùng thư mục `processes/<proc>`. Giải pháp đã áp dụng: tách riêng Phase 1 (biên dịch 136 thư viện `processes/*` duy nhất trước) và Phase 2 (chạy các job), cả hai đều giới hạn `max_workers = 6` và `OMP_NUM_THREADS=1`.")
lines.append("4. **Cấu hình mặc định `n_stat` và `IDh_range` khác nhau giữa các template**:")
lines.append("   - `run_WZ.py` và `run_ZZ.py` đặt mặc định `n_stat = 15`, trong khi `run_WpWm.py` đặt `n_stat = 10`. Khi kiểm thử theo yêu cầu ($2^{10}$ điểm), cần đặt thống nhất `n_stat = 10` cho cả 3 kênh.")
lines.append("   - `run_*.py` mặc định chỉ chạy hoặc `off_shell` (`IDc = 0`) hoặc `POLAR_NLOQCDEW` (`IDc >= 1`), không chạy gộp cả `0` và `>= 1` trong một lần gọi `run()`, nên cần chạy cả hai chế độ để bao phủ toàn bộ bảng trong `Manual.pdf`.")
lines.append("")
lines.append("### 3.2. Cảnh báo biên dịch & Ghi nhận trong source code")
lines.append("1. **Cảnh báo biên dịch `xsection.F` trong `setup.py`**:")
lines.append("   - `xsection.F(636): remark #8291: Recommended relationship between field width 'W' and the number of fractional digits 'D' in this edit descriptor is 'W>=D+7'.` (3 lần cho `E9.3`, `E14.8`, `E14.8`). Đây chỉ là remark của `ifx`, không ảnh hưởng đến việc biên dịch hay chạy.")
lines.append("2. **Điểm bất ổn định số học nhỏ (bình thường trong Monte Carlo NLO/loop)**:")
lines.append("   - `IDp=1, IDc=15` (`ppWZ/UDbarWpZgam-fin-decayZ`): 1/10240 điểm bị đánh dấu `bad point` (`0.0098%`).")
lines.append("   - `IDp=5, IDc=1` (`ppWW/glugluWW-loop`): 4 điểm có `bad gram det. (boxes)`.")
lines.append("   - `IDp=10, IDc=1` (`ppZZ/glugluZZ-loop`): 14 điểm có `bad gram det. (boxes)`.")
lines.append("   - Không có bất kỳ điểm `NaN` nào ở toàn bộ 152 quá trình con.")
lines.append("3. **Ghi nhận trong `processes/processes_list.py` so với `Manual.pdf`**:")
lines.append("   - Trong `process[11]` ($b\\bar{b} \\to ZZ$), các mục `IDc = 1..7, 9..17` trỏ tới thư mục `ppZZ/DbarDZZ-*` (dùng chung biên độ quark down-type), chỉ riêng `IDc = 0` (`BbarBZZ4lfull-born`) và `IDc = 8` (`BbarBZZ-virtEW`) dùng thư mục riêng `ppZZ/BbarBZZ-*`.")
lines.append("   - `processes_list.py` có thêm `process[13..16]` (`4FS` cho `WWbb`) và `process[51..52]` (`ppWWW`), nhưng các quá trình này chưa được đưa vào bảng hướng dẫn trong `Manual.pdf` v1.0.")
lines.append("")
lines.append("## 4. Bảng Kết quả Chi tiết Toàn bộ 152 Quá trình con trong `Manual.pdf`")
lines.append("")

groups = [
    ("4.1. Kênh $W^+Z$ (`IDp = 1`)", [1]),
    ("4.2. Kênh $W^-Z$ (`IDp = 2`)", [2]),
    ("4.3. Kênh $W^+W^-$ (`IDp = 3, 4, 5, 6, 7`)", [3, 4, 5, 6, 7]),
    ("4.4. Kênh $ZZ$ (`IDp = 8, 9, 10, 11, 12`)", [8, 9, 10, 11, 12]),
]

for title, idps in groups:
    lines.append(f"### {title}")
    lines.append("| IDp | IDc | IDh | Tên quá trình con | Trạng thái | Cross section [pb] | Sai số [pb] | Thời gian chạy (s) | Ghi chú (NaN/bad/gram) |")
    lines.append("|---:|---:|---:|---|:---:|---:|---:|---:|---|")
    for j in jobs:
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

out_path = "/mnt/c/Users/Cuong/OneDrive/Desktop/Cuongworking/mulbos_test_report.md"
with open(out_path, "w", encoding="utf-8") as f:
    f.write("\n".join(lines))
print("Wrote report to", out_path, "with", len(lines), "lines")
