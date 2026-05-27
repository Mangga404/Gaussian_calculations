import os
import re
import pandas as pd

# ================= 路径配置 =================
DIR_NEUTRAL_OUT = r'out_sol_opt'
DIR_ORIG_GJF = r'sol_gjf'
DIR_RE_INPUT = r'input_red_opt_sol_gjf'
CSV_THERMO = 'thermo_data.csv'  # 中性态的热力学汇总表
# ===========================================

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


def get_final_coords(content):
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
                atomic_num = int(parts[1])
                symbol = PERIODIC_TABLE.get(atomic_num, f"X{atomic_num}")
                coord_lines.append(f" {symbol:<4} {parts[3]:>14} {parts[4]:>14} {parts[5]:>14}")
        if dash_count == 3: break
    return "\n".join(coord_lines) if coord_lines else None


def extract_solvent_params(gjf_path):
    if not os.path.exists(gjf_path): return ""
    with open(gjf_path, 'r', encoding='utf-8', errors='ignore') as f:
        lines = f.readlines()
    charge_mult_pattern = re.compile(r'^\s*-?\d+\s+\d+\s*$')
    found_start = False
    in_coords = False
    params = []
    for i, line in enumerate(lines):
        if not found_start:
            if charge_mult_pattern.match(line.strip()):
                found_start = True
                in_coords = True
            continue
        if in_coords:
            if not line.strip():
                in_coords = False
                params = lines[i:]
                break
    return "".join(params).strip()


def main():
    if not os.path.exists(DIR_RE_INPUT): os.makedirs(DIR_RE_INPUT)

    # 1. 加载中性态数据以获取 Charge/Mult 映射
    if not os.path.exists(CSV_THERMO):
        print(f"Error: {CSV_THERMO} 不存在，无法推导多重度！")
        return

    df_thermo = pd.read_csv(CSV_THERMO)
    # 建立查找字典 {文件名: (电荷, 多重度)}
    # 适配不同的列名 Filename 或 ID
    id_col = 'Filename' if 'Filename' in df_thermo.columns else 'ID'
    thermo_map = df_thermo.set_index(id_col)[['Charge', 'Mult']].to_dict('index')

    files = [f for f in os.listdir(DIR_NEUTRAL_OUT) if f.endswith('.out')]
    print(f"处理中: {len(files)} 个文件...")

    count = 0
    for filename in files:
        base_name = os.path.splitext(filename)[0]
        clean_id = base_name.replace("_opt", "").replace("_gas", "")

        # 2. 检查该分子是否存在于 CSV 中
        if clean_id not in thermo_map:
            print(f"[Skip] {clean_id}: 未在 CSV 中找到中性态信息")
            continue

        neutral_charge = thermo_map[clean_id]['Charge']
        neutral_mult = thermo_map[clean_id]['Mult']

        # 3. 核心推导逻辑
        # 目标：还原态 (Reduction) = 中性电荷 - 1
        re_charge = int(neutral_charge) - 1

        if int(neutral_mult) == 1:
            re_mult = 2  # (0,1) -> (-1,2)
        elif int(neutral_mult) == 2:
            re_mult = 1  # (0,2) -> (-1,1)
        else:
            re_mult = 2  # 默认降回 2 (对于三重态等特殊情况)

        # 4. 提取坐标
        with open(os.path.join(DIR_NEUTRAL_OUT, filename), 'r', encoding='utf-8', errors='ignore') as f:
            content = f.read()
        if "Normal termination" not in content: continue
        coords = get_final_coords(content)

        # 5. 提取参数
        orig_path = os.path.join(DIR_ORIG_GJF, clean_id + ".gjf")
        solvent_params = extract_solvent_params(orig_path)

        if coords:
            new_gjf_name = f"{clean_id}_red_opt.gjf"
            with open(os.path.join(DIR_RE_INPUT, new_gjf_name), 'w', encoding='utf-8') as f:
                f.write(f"%nprocshared=28\n%mem=56GB\n")
                f.write(
                    f"#p B3LYP/Def2SVP opt=(calcfc,maxcycles=200,noeigen) freq Integral=Ultrafine scrf=(smd,solvent=Generic,Read) SCF=(XQC,MaxCycle=500)\n\n")
                f.write(f"Reduction State Opt: {clean_id} (From Neutral {neutral_charge} {neutral_mult})\n\n")
                # 写入推导后的电荷和多重度
                f.write(f"{re_charge} {re_mult}\n")
                f.write(coords + "\n\n")
                f.write(solvent_params + "\n\n")
            count += 1

    print(f"\n完成！成功生成 {count} 个还原态输入文件。")


if __name__ == "__main__":
    main()