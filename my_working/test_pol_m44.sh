#!/bin/bash
source /opt/intel/oneapi/setvars.sh >/dev/null 2>&1
for proc in ppWZ/UDbarWpZ-born ppWZ/UDbarWpZ-virtQCD; do
  (cd "$HOME/mulbos/processes/$proc" && make clean >/dev/null 2>&1 && make >/dev/null 2>&1)
done

python3 - << 'EOF'
import os, re, math, subprocess

for idc in [1, 2]:
    d = f"/home/cuonglevan/mulbos/my_working/WZ/results_10/run_1_{idc}_pol44_seed1_scale1.0_1.0"
    subprocess.run("make clean >/dev/null && make >/dev/null", shell=True, cwd=d, executable="/bin/bash", check=True)
    vals = {}
    for pol in [44, 22, 25, 52, 55, -44]:
        with open(os.path.join(d, "input.dat")) as f:
            txt = f.read()
        txt = re.sub(r"^POLARIZATION\s*=\s*\S+", f"POLARIZATION = {pol}", txt, flags=re.MULTILINE)
        txt = re.sub(r"^RANDOM_POINTS\s*=\s*\S+", "RANDOM_POINTS = 14", txt, flags=re.MULTILINE)
        with open(os.path.join(d, "input.dat"), "w") as f:
            f.write(txt)
        subprocess.run("rm -rf dist && mkdir -p dist && ./mulbos > xs_pol.txt 2>&1", shell=True, cwd=d, executable="/bin/bash", check=True)
        out = open(os.path.join(d, "xs_pol.txt")).read()
        v = float(re.search(r"Cross_section_value:\s*(\S+)", out).group(1))
        e = float(re.search(r"Cross_section_error:\s*(\S+)", out).group(1))
        vals[pol] = (v, e)
    # Restore POLARIZATION = 44
    with open(os.path.join(d, "input.dat")) as f:
        txt = f.read()
    txt = re.sub(r"^POLARIZATION\s*=\s*\S+", "POLARIZATION = 44", txt, flags=re.MULTILINE)
    txt = re.sub(r"^RANDOM_POINTS\s*=\s*\S+", "RANDOM_POINTS = 10", txt, flags=re.MULTILINE)
    with open(os.path.join(d, "input.dat"), "w") as f:
        f.write(txt)

    sub_v = vals[44][0] - (vals[22][0] + vals[25][0] + vals[52][0] + vals[55][0])
    sub_e = math.sqrt(sum(vals[p][1]**2 for p in [44, 22, 25, 52, 55]))
    m44_v, m44_e = vals[-44]
    diff = abs(m44_v - sub_v)
    comb_e = math.sqrt(sub_e**2 + m44_e**2)
    print(f"=== IDp=1 IDc={idc} ===")
    for p in [44, 22, 25, 52, 55, -44]:
        print(f"  pol={p:3d} : {vals[p][0]: .8E} +- {vals[p][1]:.4E}")
    print(f"  44 - (22+25+52+55) : {sub_v: .8E} +- {sub_e:.4E}")
    print(f"  pol = -44          : {m44_v: .8E} +- {m44_e:.4E}")
    print(f"  |diff|             : {diff:.4E} ({diff/comb_e:.2f} sigma)")
EOF
