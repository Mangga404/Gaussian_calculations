import os
import re
import pandas as pd

# ================= 路径配置区域 =================
# 1. 优化结果文件夹 (提取坐标和热力学数据)
DIR_OUT_OPT = r'out_sol_opt'

# 2. 原始输入文件夹 (提取溶剂参数)
DIR_ORIG_GJF = r'sol_gjf'

# 3. 新生成的单点能任务文件夹
DIR_NEW_INPUT = r'单点能_input_sol_N'

# 4. CSV 保存路径
CSV_FILE = 'thermo_data.csv'

# ===============================================

# 元素周期表映射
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
    """
    针对标准 Gaussian Standard/Input orientation 格式重新设计的提取函数
    """
    lines = content.splitlines()

    # 1. 倒序搜索最后一次出现的坐标块起点
    start_line_idx = -1
    for i in range(len(lines) - 1, -1, -1):
        if "Standard orientation:" in lines[i] or "Input orientation:" in lines[i]:
            start_line_idx = i
            break

    if start_line_idx == -1:
        return None

    coord_lines = []
    dash_count = 0
    # 从发现关键词的地方开始向下扫描
    # Gaussian 坐标块逻辑：
    # 关键词行
    # ------------------ (dash_count = 1)
    # 表头行 (Center, Atomic...)
    # 表头行 (Number, Number...)
    # ------------------ (dash_count = 2)
    # 坐标数据行 <--- 我们要这一部分
    # ------------------ (dash_count = 3)

    for i in range(start_line_idx + 1, len(lines)):
        line = lines[i]

        # 识别横线（Gaussian 横线通常是连续的 '-'）
        if "---------------------------------------" in line:
            dash_count += 1
            continue

        # 当遇到第二根横线后，开始提取数据
        if dash_count == 2:
            parts = line.split()
            # 标准坐标行有 6 列数据
            if len(parts) == 6:
                try:
                    atomic_num = int(parts[1])
                    x_val = parts[3]
                    y_val = parts[4]
                    z_val = parts[5]

                    symbol = PERIODIC_TABLE.get(atomic_num, f"X{atomic_num}")
                    # 格式化输出：符号左对齐，坐标右对齐
                    coord_lines.append(f" {symbol:<4} {x_val:>14} {y_val:>14} {z_val:>14}")
                except (ValueError, IndexError):
                    continue

        # 遇到第三根横线，提取结束
        if dash_count == 3:
            break

    return "\n".join(coord_lines) if coord_lines else None


def get_thermo(content):
    """提取热力学校正量和电荷多重度"""
    data = {'Charge': '0', 'Mult': '1', 'G_Corr': None}

    # 找 G Correction
    g_match = re.search(r'Thermal correction to Gibbs Free Energy=\s+([\d.-]+)', content)
    if g_match:
        data['G_Corr'] = float(g_match.group(1))

    # 找 Charge/Mult
    cm_match = re.search(r'Charge\s*=\s*(-?\d+)\s+Multiplicity\s*=\s*(\d+)', content)
    if cm_match:
        data['Charge'] = cm_match.group(1)
        data['Mult'] = cm_match.group(2)

    return data


def extract_solvent_params_from_gjf(gjf_path):
    """
    从原始 gjf 中提取溶剂参数部分
    逻辑：找到电荷多重度行 -> 跳过坐标行 -> 剩下的所有内容（包含空行）就是参数
    """
    if not os.path.exists(gjf_path):
        return None

    with open(gjf_path, 'r', encoding='utf-8', errors='ignore') as f:
        lines = f.readlines()

    params = []
    in_coords = False
    found_coords_start = False

    # 正则匹配电荷多重度行 (如 "0 1" 或 "-1 2")
    charge_mult_pattern = re.compile(r'^\s*-?\d+\s+\d+\s*$')

    i = 0
    while i < len(lines):
        line = lines[i].strip()

        # 1. 寻找电荷多重度作为起点
        if not found_coords_start:
            if charge_mult_pattern.match(line):
                found_coords_start = True
                in_coords = True
            i += 1
            continue

        # 2. 在坐标块中，寻找第一个空行作为结束点
        if in_coords:
            if not line:  # 遇到空行，说明坐标结束
                in_coords = False
                # 从这一行开始，后面所有的内容都是参数（包括可能存在的空行）
                params = lines[i:]
                break
            i += 1
            continue

    return "".join(params) if params else ""


def main():
    if not os.path.exists(DIR_NEW_INPUT):
        os.makedirs(DIR_NEW_INPUT)

    results = []

    # 获取所有 out 文件
    files = [f for f in os.listdir(DIR_OUT_OPT) if f.endswith('.out')]
    print(f"正在处理 {len(files)} 个文件...")

    for filename in files:
        base_name = os.path.splitext(filename)[0]  # e.g., mol_1551_gas

        # === 核心逻辑：文件名匹配 ===
        # 你的 out 文件名可能带有 _gas 后缀，但原始 gjf 没有
        # 尝试匹配原始文件名：先试全名，再试去掉 _gas
        orig_gjf_name = base_name + ".gjf"
        orig_gjf_path = os.path.join(DIR_ORIG_GJF, orig_gjf_name)

        if not os.path.exists(orig_gjf_path):
            if "_gas" in base_name:
                short_name = base_name.replace("_gas", "")
                orig_gjf_name = short_name + ".gjf"
                orig_gjf_path = os.path.join(DIR_ORIG_GJF, orig_gjf_name)

        # 读取 out 内容
        out_path = os.path.join(DIR_OUT_OPT, filename)
        with open(out_path, 'r', encoding='utf-8', errors='ignore') as f:
            out_content = f.read()

        if "Normal termination" not in out_content:
            print(f"[跳过] {filename} 未正常结束")
            continue

        # 1. 提取数据
        coords = get_final_coords(out_content)
        thermo = get_thermo(out_content)
        if thermo is not None:
            print(thermo)

        # 2. 提取溶剂参数
        solvent_params = extract_solvent_params_from_gjf(orig_gjf_path)


        if coords and solvent_params is not None:
            # 记录数据
            results.append({
                'Filename': base_name,
                'Charge': thermo['Charge'],
                'Mult': thermo['Mult'],
                'G_Correction': thermo['G_Corr']
            })

            # 3. 生成新 GJF
            new_gjf_path = os.path.join(DIR_NEW_INPUT, f"{base_name}_sp.gjf")
            with open(new_gjf_path, 'w', encoding='utf-8') as f:
                # 写入头
                f.write(f"%nprocshared=28\n")  # 根据你的服务器配置调整
                f.write(f"%mem=8GB\n")
                #f.write(f"%chk={base_name}_sp.chk\n")
                # Route 行：去掉 opt freq，保留 scrf=read
                f.write("#p M062X/def2TZVP scrf=(smd,solvent=Generic,Read) Integral=Ultrafine\n\n")

                f.write(f"Single Point Energy for {base_name}\n\n")

                f.write(f"{thermo['Charge']} {thermo['Mult']}\n")
                f.write(coords + "\n")  # 坐标后必须有空行

                # 写入从原文件提取的参数（eps, radii 等）
                # 这里做个简单的处理，确保开头没有多余的空行堆积，但通常直接追加即可
                f.write(solvent_params)

            print(f"[成功] 生成: {base_name}_sp.gjf | 匹配原始文件: {orig_gjf_name}")

        else:
            print(f"[失败] 无法处理 {filename} (找不到原始GJF或提取坐标失败)")

    # 保存 CSV
    df = pd.DataFrame(results)
    df.to_csv(CSV_FILE, index=False)
    print(f"\n处理完成！数据已保存至 {CSV_FILE}")
    print(f"新生成的输入文件在 {DIR_NEW_INPUT}/")


if __name__ == "__main__":
    main()