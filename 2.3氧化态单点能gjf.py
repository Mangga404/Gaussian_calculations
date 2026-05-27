import os
import re
import pandas as pd

# ================= 路径配置区域 =================
DIR_OUT_OPT = r'out_ox_sol_opt'  # 氧化态优化成功的 .out 文件夹
DIR_ORIG_GJF = r'input_ox_opt_sol_gjf'  # 原始氧化态 .gjf 文件夹
DIR_NEW_INPUT = r'sp_input_sol_ox'  # 新生成的单点能任务文件夹
CSV_FILE = 'thermo_data_ox.csv'
# ===============================================

# 扩充元素周期表，确保涵盖所有可能出现的元素
PERIODIC_TABLE = {
    1: 'H', 2: 'He', 3: 'Li', 4: 'Be', 5: 'B', 6: 'C', 7: 'N', 8: 'O', 9: 'F', 10: 'Ne',
    11: 'Na', 12: 'Mg', 13: 'Al', 14: 'Si', 15: 'P', 16: 'S', 17: 'Cl', 18: 'Ar',
    19: 'K', 20: 'Ca', 21: 'Sc', 22: 'Ti', 23: 'V', 24: 'Cr', 25: 'Mn', 26: 'Fe', 27: 'Co', 28: 'Ni', 29: 'Cu', 30: 'Zn',
    31: 'Ga', 32: 'Ge', 33: 'As', 34: 'Se', 35: 'Br', 36: 'Kr',
    37: 'Rb', 38: 'Sr', 39: 'Y', 40: 'Zr', 41: 'Nb', 42: 'Mo', 43: 'Tc', 44: 'Ru', 45: 'Rh', 46: 'Pd', 47: 'Ag', 48: 'Cd',
    49: 'In', 50: 'Sn', 51: 'Sb', 52: 'Te', 53: 'I', 54: 'Xe',
    55: 'Cs', 56: 'Ba', 57: 'La', 72: 'Hf', 73: 'Ta', 74: 'W', 75: 'Re', 76: 'Os', 77: 'Ir', 78: 'Pt', 79: 'Au', 80: 'Hg',
    81: 'Tl', 82: 'Pb', 83: 'Bi'
}


def get_final_coords(content):
    lines = content.splitlines()
    start_line_idx = -1
    # 逆序找最后一次出现的坐标（优化后的结构）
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
                atomic_num = int(parts[1])
                symbol = PERIODIC_TABLE.get(atomic_num, f"X{atomic_num}")
                coord_lines.append(f" {symbol:<4} {parts[3]:>14} {parts[4]:>14} {parts[5]:>14}")
        if dash_count == 3: break
    return "\n".join(coord_lines) if coord_lines else None


def get_thermo(content):
    """精确提取最后确定的电荷多重度，防止 NO+ 等特例出错"""
    data = {'Charge': '1', 'Mult': '2', 'G_Corr': None}
    g_match = re.search(r'Thermal correction to Gibbs Free Energy=\s+([\d.-]+)', content)
    if g_match: data['G_Corr'] = float(g_match.group(1))

    # 提取最后一次出现的 Charge/Mult
    cm_matches = re.findall(r'Charge\s*=\s*(-?\d+)\s+Multiplicity\s*=\s*(\d+)', content)
    if cm_matches:
        data['Charge'], data['Mult'] = cm_matches[-1]
    return data


def extract_solvent_params(gjf_path):
    """提取原 GJF 中的溶剂参数，并确保格式干净"""
    if not os.path.exists(gjf_path): return None
    with open(gjf_path, 'r', encoding='utf-8', errors='ignore') as f:
        lines = f.readlines()

    charge_mult_pattern = re.compile(r'^\s*-?\d+\s+\d+\s*$')
    found_coords = False
    param_lines = []

    # 逻辑：跳过电荷行及之后的坐标块，直到遇到空行，之后全是参数
    for i, line in enumerate(lines):
        if not found_coords:
            if charge_mult_pattern.match(line.strip()):
                found_coords = True
            continue
        else:
            if not line.strip():  # 坐标结束后的第一个空行
                param_lines = lines[i + 1:]
                break
    return "".join(param_lines).strip()


def main():
    if not os.path.exists(DIR_NEW_INPUT): os.makedirs(DIR_NEW_INPUT)
    results = []
    files = [f for f in os.listdir(DIR_OUT_OPT) if f.endswith('.out')]
    print(f"Found {len(files)} optimized files. Generating SP inputs...")

    for filename in files:
        base_name = os.path.splitext(filename)[0]
        # 适配文件名：mol_0010_ox_opt -> mol_0010_ox.gjf
        orig_gjf_name = base_name + ".gjf"
        orig_gjf_path = os.path.join(DIR_ORIG_GJF, orig_gjf_name)

        with open(os.path.join(DIR_OUT_OPT, filename), 'r', encoding='utf-8', errors='ignore') as f:
            out_content = f.read()

        if "Normal termination" not in out_content:
            print("没收敛")
            continue

        coords = get_final_coords(out_content)
        # print(coords)
        thermo = get_thermo(out_content)
        # print(thermo)
        params = extract_solvent_params(orig_gjf_path)
        # print(params)

        if coords and params is not None:
            # 生成新 GJF
            new_gjf_name = f"{base_name}_sp.gjf"
            with open(os.path.join(DIR_NEW_INPUT, new_gjf_name), 'w', encoding='utf-8') as f:
                f.write(f"%nprocshared=28\n%mem=64GB\n")  # Def2TZVP 建议大内存
                f.write("#p M062X/def2TZVP scrf=(smd,solvent=Generic,Read) Integral=Ultrafine SCF=(XQC,MaxCycle=500)\n\n")
                f.write(f"Oxidation Single Point: {base_name}\n\n")
                f.write(f"{thermo['Charge']} {thermo['Mult']}\n")
                f.write(coords + "\n\n")
                f.write(params + "\n\n")  # 结尾必留空行

            results.append({
                'ID': base_name,
                'Charge': thermo['Charge'],
                'Mult': thermo['Mult'],
                'G_Corr': thermo['G_Corr']
            })
            print(f"  [OK] {new_gjf_name} (C:{thermo['Charge']} M:{thermo['Mult']})")

    pd.DataFrame(results).to_csv(CSV_FILE, index=False)
    print(f"\nDone! Inputs: {DIR_NEW_INPUT}/ | Data: {CSV_FILE}")


if __name__ == "__main__":
    main()