import os
import re

# ================= 路径配置 =================
DIR_NEUTRAL_OUT = r'out_sol_opt'
DIR_ORIG_GJF = r'sol_gjf'
DIR_OX_INPUT = r'input_ox_opt_sol_gjf'
# ===========================================

# 元素周期表映射
PERIODIC_TABLE = {
    1: 'H', 2: 'He', 3: 'Li', 4: 'Be', 5: 'B', 6: 'C', 7: 'N', 8: 'O', 9: 'F', 10: 'Ne',
    11: 'Na', 12: 'Mg', 13: 'Al', 14: 'Si', 15: 'P', 16: 'S', 17: 'Cl', 18: 'Ar',
    19: 'K', 20: 'Ca', 21: 'Sc', 22: 'Ti', 23: 'V', 24: 'Cr', 25: 'Mn', 26: 'Fe', 27: 'Co', 28: 'Ni', 29: 'Cu',
    30: 'Zn',
    31: 'Ga', 32: 'Ge', 33: 'As', 34: 'Se', 35: 'Br', 36: 'Kr',
    37: 'Rb', 38: 'Sr', 39: 'Y', 40: 'Zr', 41: 'Nb', 42: 'Mo', 43: 'Tc', 44: 'Ru', 45: 'Rh', 46: 'Pd', 47: 'Ag',
    48: 'Cd',
    49: 'In', 50: 'Sn', 51: 'Sb', 52: 'Te', 53: 'I', 54: 'Xe',
    55: 'Cs', 56: 'Ba', 57: 'La', 72: 'Hf', 73: 'Ta', 74: 'W', 75: 'Re', 76: 'Os', 77: 'Ir', 78: 'Pt', 79: 'Au',
    80: 'Hg',
    81: 'Tl', 82: 'Pb', 83: 'Bi'
}


def check_heavy_atoms(coords_str):
    """
    检查坐标中是否包含重元素 (原子序数 > 36, 即 Kr 之后的元素)
    如果有，返回 True，表明需要用 Def2SVP
    """
    is_heavy = False
    lines = coords_str.strip().split('\n')
    for line in lines:
        parts = line.split()
        if not parts: continue
        # 我们的 get_final_coords 生成格式是: " Symbol  X  Y  Z"
        # 但我们需要反推原子序数，或者简单点，直接检查符号
        symbol = parts[0]

        # 简单的重元素列表 (第五周期及以后常见元素)
        # Rb(37) 到 Bi(83)
        heavy_symbols = [
            'Rb', 'Sr', 'Y', 'Zr', 'Nb', 'Mo', 'Tc', 'Ru', 'Rh', 'Pd', 'Ag', 'Cd',
            'In', 'Sn', 'Sb', 'Te', 'I', 'Xe',
            'Cs', 'Ba', 'La', 'Hf', 'Ta', 'W', 'Re', 'Os', 'Ir', 'Pt', 'Au', 'Hg',
            'Tl', 'Pb', 'Bi'
        ]

        if symbol in heavy_symbols:
            is_heavy = True
            break

    return is_heavy


def get_final_coords(content):
    """提取倒数第一帧坐标 (稳健版)"""
    lines = content.splitlines()
    start_line_idx = -1
    for i in range(len(lines) - 1, -1, -1):
        if "Standard orientation:" in lines[i] or "Input orientation:" in lines[i]:
            start_line_idx = i
            break

    if start_line_idx == -1: return None

    coord_lines = []
    dash_count = 0
    for i in range(start_line_idx + 1, len(lines)):
        line = lines[i]
        if "---------------------------------------" in line:
            dash_count += 1
            continue
        if dash_count == 2:
            parts = line.split()
            if len(parts) == 6:
                try:
                    atomic_num = int(parts[1])
                    symbol = PERIODIC_TABLE.get(atomic_num, f"X{atomic_num}")
                    coord_lines.append(f" {symbol:<4} {parts[3]:>14} {parts[4]:>14} {parts[5]:>14}")
                except:
                    continue
        if dash_count == 3: break
    return "\n".join(coord_lines) if coord_lines else None


def extract_solvent_params(gjf_path):
    if not os.path.exists(gjf_path): return ""
    with open(gjf_path, 'r', encoding='utf-8', errors='ignore') as f:
        lines = f.readlines()
    charge_mult_pattern = re.compile(r'^\s*-?\d+\s+\d+\s*$')
    params = []
    found_start = False
    in_coords = False
    for i, line in enumerate(lines):
        sline = line.strip()
        if not found_start:
            if charge_mult_pattern.match(sline):
                found_start = True
                in_coords = True
            continue
        if in_coords:
            if not sline:
                in_coords = False
                params = lines[i:]
                break
    return "".join(params) if params else ""


def main():
    if not os.path.exists(DIR_OX_INPUT):
        os.makedirs(DIR_OX_INPUT)

    files = [f for f in os.listdir(DIR_NEUTRAL_OUT) if f.endswith('.out')]
    print(f"处理中: {len(files)} 个文件...")

    count = 0
    heavy_count = 0

    for filename in files:
        base_name = os.path.splitext(filename)[0]

        # 1. 读取坐标
        out_path = os.path.join(DIR_NEUTRAL_OUT, filename)
        with open(out_path, 'r', encoding='utf-8', errors='ignore') as f:
            content = f.read()
        coords = get_final_coords(content)
        if not coords:
            print(f"[Skip] {filename}: 没找到坐标")
            continue

        # 2. 智能判断基组
        is_heavy = check_heavy_atoms(coords)
        if is_heavy:
            basis_set = "Def2SVP"
            heavy_count += 1
            print(f"   -> {base_name}: 检测到重元素，使用 Def2SVP")
        else:
            basis_set = "6-31G(d)"

        # 3. 读取溶剂参数
        orig_name = base_name.replace("_gas", "") + ".gjf"
        orig_path = os.path.join(DIR_ORIG_GJF, orig_name)
        if not os.path.exists(orig_path):
            orig_path = os.path.join(DIR_ORIG_GJF, base_name + ".gjf")
        solvent_params = extract_solvent_params(orig_path)
        if not solvent_params: solvent_params = "\n"

        # 4. 生成 GJF
        new_gjf_name = f"{base_name}_ox_opt.gjf"
        new_gjf_path = os.path.join(DIR_OX_INPUT, new_gjf_name)

        with open(new_gjf_path, 'w', encoding='utf-8') as f:
            f.write(f"%nprocshared=28\n")
            f.write(f"%mem=8GB\n")


            # === Route Section: 动态基组 ===
            f.write(f"#p B3LYP/{basis_set} opt=(calcfc,maxcycles=200,noeigen) freq Integral=Ultrafine scrf=(smd,solvent=Generic,Read) SCF=(XQC,MaxCycle=500)\n\n")

            f.write(f"Oxidation State Opt (Charge 1, Mult 2) for {base_name}\n\n")

            # === Charge / Mult ===
            # 必须是 1 2 (阳离子自由基)
            f.write("1 2\n")

            f.write(coords + "\n\n")
            f.write(solvent_params.strip() + "\n\n")

        count += 1

    print(f"\n完成！生成 {count} 个文件。")
    print(f"其中 {heavy_count} 个文件因含重元素使用了 Def2SVP 基组。")


if __name__ == "__main__":
    main()