#!/usr/bin/env python3
import os
import re
import glob
import math

DIR_A = "/home/cuonglevan/MulBos_PIPC_proceeding/data_paper_2505.09686/data_ZZ_cometa/scale1/seed1"
DIR_B = "results_17"
OUTPUT_MD = "report.md"

CONVERT_PB_TO_FB = True  # True: đổi pb -> fb (nhân 1000); False: giữ nguyên pb
UNIT_LABEL = "fb" if CONVERT_PB_TO_FB else "pb"

LABEL_A = f"Gốc `ifx` [{UNIT_LABEL}]"
LABEL_B = f"`gfortran` (hiện tại) [{UNIT_LABEL}]"
SIGMA_THRESHOLD = 3.0


def parse_xs_file(xs_path):
    """
    Đọc dòng:
    Energ, Xsect[pb], error :  0.130E+05   0.52254392E-04   0.41021638E-07
    Trả về (Xsect, error) đã quy đổi đơn vị nếu bật CONVERT_PB_TO_FB.
    """
    with open(xs_path, "r", encoding="utf-8", errors="ignore") as f:
        lines = f.readlines()

    num_pat = r"[+-]?(?:\d+\.?\d*|\.\d+)(?:[eEdD][+-]?\d+)?"
    factor = 1000.0 if CONVERT_PB_TO_FB else 1.0

    for line in reversed(lines):
        if "Xsect" in line and ":" in line:
            after_colon = line.split(":", 1)[1]
            nums = re.findall(num_pat, after_colon)
            if len(nums) >= 3:
                # nums[0] = Energ, nums[1] = Xsect[pb], nums[2] = error
                val = float(nums[1].replace("D", "E").replace("d", "e")) * factor
                err = float(nums[2].replace("D", "E").replace("d", "e")) * factor
                return val, err

    return None


def parse_folder(base_dir):
    results = {}
    xs_files = sorted(glob.glob(os.path.join(base_dir, "**", "xs.txt"), recursive=True))
    dir_pattern = re.compile(r"run_(\d+)_(\d+)_pol([A-Za-z0-9+-]+)", re.IGNORECASE)

    for xs_path in xs_files:
        parent_name = os.path.basename(os.path.dirname(xs_path))
        m = dir_pattern.search(parent_name)
        if not m:
            continue

        idp = int(m.group(1))
        idc = int(m.group(2))
        pol = m.group(3)

        parsed = parse_xs_file(xs_path)
        if parsed is None:
            continue

        val, err = parsed
        results[(idp, idc, pol)] = {
            "dir_name": parent_name,
            "val": val,
            "err": err,
        }

    return results


def generate_markdown(data_a, data_b, output_file):
    common_keys = sorted(
        set(data_a.keys()) & set(data_b.keys()),
        key=lambda x: (x[2], x[0], x[1])
    )

    if not common_keys:
        print("Cảnh báo: Không tìm thấy cặp (IDp, IDc, pol) nào trùng khớp!")
        print("Mẫu key ở A:", list(data_a.keys())[:5])
        print("Mẫu key ở B:", list(data_b.keys())[:5])
        return

    lines = [
        f"| `(IDp, IDc)` | `pol` | Thư mục A | Thư mục B | {LABEL_A} | {LABEL_B} | Sai khác (%) | Độ lệch (σ) |",
        "| :---: | :---: | :--- | :--- | :---: | :---: | :---: | :---: |",
    ]

    for key in common_keys:
        idp, idc, pol = key
        item_a = data_a[key]
        item_b = data_b[key]

        val_a, err_a = item_a["val"], item_a["err"]
        val_b, err_b = item_b["val"], item_b["err"]

        rel_diff_pct = (abs(val_b - val_a) / abs(val_a) * 100.0) if abs(val_a) > 0 else 0.0
        comb_err = math.hypot(err_a, err_b)
        sigma_pull = abs(val_b - val_a) / comb_err if comb_err > 0 else 0.0
        star = " *" if sigma_pull >= SIGMA_THRESHOLD else ""

        lines.append(
            f"| `({idp}, {idc})` | `{pol}` | `{item_a['dir_name']}` | `{item_b['dir_name']}` | "
            f"`{val_a:+.6f} ± {err_a:.6f}` | `{val_b:+.6f} ± {err_b:.6f}` | "
            f"{rel_diff_pct:.4f}% | {sigma_pull:.2f} σ{star} |"
        )

    with open(output_file, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")

    print(f"Đã khớp {len(common_keys)} mục và xuất ra file: {output_file}")


if __name__ == "__main__":
    data_a = parse_folder(DIR_A)
    data_b = parse_folder(DIR_B)
    print(f"Tìm thấy {len(data_a)} mục hợp lệ ở A, {len(data_b)} mục hợp lệ ở B.")
    generate_markdown(data_a, data_b, OUTPUT_MD)
