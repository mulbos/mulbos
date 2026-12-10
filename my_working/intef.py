import os
import re
import sys
import math
import glob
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
BASE_RUN_DIR = f"{HOME_MULBOS}/my_working/WZ/results_15"

def parse_xs_from_file(file_path):
    """Trích xuất cross section và error từ file kết quả."""
    if not os.path.isfile(file_path):
        return None, None
    try:
        with open(file_path, "r", encoding="utf-8", errors="ignore") as f:
            text = f.read()

        # Format 1: Cross_section_value
        m1 = re.search(r"Cross_section_value:\s*([+-]?\S+)", text)
        m2 = re.search(r"Cross_section_error:\s*([+-]?\S+)", text)
        if m1 and m2:
            v = float(m1.group(1).replace("D", "E").replace("d", "E"))
            e = float(m2.group(1).replace("D", "E").replace("d", "E"))
            return v, e

        # Format 2: Energ, Xsect[pb], error :
        m = re.search(r"Energ,\s*Xsect\[pb\],\s*error\s*:\s*[+-]?\S+\s+([+-]?\S+)\s+([+-]?\S+)", text)
        if m:
            v = float(m.group(1).replace("D", "E").replace("d", "E"))
            e = float(m.group(2).replace("D", "E").replace("d", "E"))
            return v, e
    except Exception:
        pass
    return None, None

def get_existing_xs(dir_path):
    """Tìm và đọc file kết quả theo thứ tự ưu tiên: xs_interf.txt -> Mulbos.o* -> xs.txt."""
    if not os.path.isdir(dir_path):
        return None, None

    # 1. Kiểm tra xs_interf.txt nếu có
    f_interf = os.path.join(dir_path, "xs_interf.txt")
    v, e = parse_xs_from_file(f_interf)
    if v is not None:
        return v, e

    # 2. Kiểm tra Mulbos.o* (job SGE)
    sge_outs = glob.glob(os.path.join(dir_path, "Mulbos.o*"))
    if sge_outs:
        sge_outs.sort(key=os.path.getmtime, reverse=True)
        v, e = parse_xs_from_file(sge_outs[0])
        if v is not None:
            return v, e

    # 3. Kiểm tra xs.txt thông thường
    f_xs = os.path.join(dir_path, "xs.txt")
    v, e = parse_xs_from_file(f_xs)
    if v is not None:
        return v, e

    return None, None

def test_idc(idc):
    proc = proce[IDP][idc]
    vals = {}

    # 1. Kiểm chứng trực tiếp từ các thư mục phân cực đã tồn tại
    for pol in [44, 22, 25, 52, 55]:
        pol_dir = os.path.join(BASE_RUN_DIR, f"run_{IDP}_{idc}_pol{pol}_seed1_scale1.0_1.0")
        v, e = get_existing_xs(pol_dir)
        if v is None:
            return {"idc": idc, "proc": proc, "error": f"Không tìm thấy kết quả hợp lệ tại thư mục pol={pol}: {pol_dir}"}
        vals[pol] = (v, e)

    # 2. Lấy giá trị cho pol = -44 (Giao thoa trực tiếp)
    m44_dir = os.path.join(BASE_RUN_DIR, f"run_{IDP}_{idc}_pol-44_seed1_scale1.0_1.0")
    m44_v, m44_e = get_existing_xs(m44_dir)

    # Nếu chưa có sẵn thư mục riêng cho pol=-44, kiểm tra tại thư mục pol44 xem đã chạy xs_interf.txt chưa
    base_dir = os.path.join(BASE_RUN_DIR, f"run_{IDP}_{idc}_pol44_seed1_scale1.0_1.0")
    if m44_v is None and os.path.isdir(base_dir):
        m44_v, m44_e = parse_xs_from_file(os.path.join(base_dir, "xs_interf.txt"))

    # Nếu hoàn toàn chưa tính pol = -44, chạy nhanh 1 lần tại base_dir với n_stat chỉ định
    if m44_v is None:
        input_file = os.path.join(base_dir, "input.dat")
        if not os.path.isfile(input_file):
            return {"idc": idc, "proc": proc, "error": f"Thiếu input.dat tại {base_dir}"}

        orig_input = open(input_file).read()
        try:
            txt = re.sub(r"^POLARIZATION\s*=\s*\S+", "POLARIZATION = -44", orig_input, flags=re.MULTILINE)
            txt = re.sub(r"^RANDOM_POINTS\s*=\s*\S+", f"RANDOM_POINTS = {N_STAT}", txt, flags=re.MULTILINE)
            with open(input_file, "w") as f:
                f.write(txt)

            subprocess.run(
                ["bash", "-c", "OMP_NUM_THREADS=1 ./mulbos > xs_interf.txt 2>&1"],
                cwd=base_dir,
            )
            m44_v, m44_e = parse_xs_from_file(os.path.join(base_dir, "xs_interf.txt"))
            if m44_v is None:
                return {"idc": idc, "proc": proc, "error": "Chạy pol=-44 thất bại"}
        finally:
            with open(input_file, "w") as f:
                f.write(orig_input)

    # 3. Tính toán độ lệch giao thoa: Unpol - (LL + LT + TL + TT)
    sub_v = vals[44][0] - (vals[22][0] + vals[25][0] + vals[52][0] + vals[55][0])
    sub_e = math.sqrt(sum(vals[p][1] ** 2 for p in [44, 22, 25, 52, 55]))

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
    print(f"Bắt đầu kiểm chứng giao thoa trên dữ liệu có sẵn tại:\n  {BASE_RUN_DIR}\n")
    print(f"{'IDc':>3} | {'Process':30s} | {'44-(22+25+52+55)':>22s} | {'pol = -44':>22s} | {'Diff (sigma)':>12s}")
    print("-" * 102)

    results = []
    with ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
        futs = {ex.submit(test_idc, idc): idc for idc in IDCS}
        for fut in as_completed(futs):
            results.append(fut.result())

    results.sort(key=lambda x: x["idc"])
    for r in results:
        if r["error"]:
            print(f"{r['idc']:3d} | {r['proc']:30s} | ERROR: {r['error']}")
        else:
            s_sub = f"{r['sub_v']: .3E} +- {r['sub_e']:.2E}"
            s_m44 = f"{r['m44_v']: .3E} +- {r['m44_e']:.2E}"
            print(f"{r['idc']:3d} | {r['proc']:30s} | {s_sub:>22s} | {s_m44:>22s} | {r['nsig']:9.2f} σ")

    print("-" * 102)
    print(f"Tổng thời gian kiểm chứng: {time.time()-t0:.1f}s")

if __name__ == "__main__":
    main()
