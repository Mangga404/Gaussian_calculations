import os
import re

# 完整元素映射
PERIODIC_TABLE = {
    1: 'H', 2: 'He', 3: 'Li', 4: 'Be', 5: 'B', 6: 'C', 7: 'N', 8: 'O', 9: 'F', 10: 'Ne',
    11: 'Na', 12: 'Mg', 13: 'Al', 14: 'Si', 15: 'P', 16: 'S', 17: 'Cl', 18: 'Ar',
    35: 'Br', 53: 'I'
}


def extract_absolute_lowest_coords(out_path):
    with open(out_path, 'r', encoding='utf-8', errors='ignore') as f:
        lines = f.readlines()

    scf_energies = []
    # 1. 第一遍扫描：获取所有能量值
    for i, line in enumerate(lines):
        if "SCF Done:" in line:
            match = re.search(r"=\s+(-?\d+\.\d+)", line)
            if match:
                scf_energies.append((float(match.group(1)), i))

    if not scf_energies:
        print(f"   [Error] 没找到 SCF Done 能量。")
        return None

    # 2. 找到能量最低的那一次是第几个 Step
    # 注意：SCF Done 的次数通常和 Standard orientation 的出现次数是一一对应的
    lowest_energy = min(scf_energies, key=lambda x: x[0])
    # 找到它是第几次出现的 SCF Done (即第几个几何点)
    target_step_idx = scf_energies.index(lowest_energy) + 1

    print(f"   -> 最低能量 {lowest_energy[0]} 位于第 {target_step_idx} 个几何点。")

    # 3. 第二遍扫描：提取对应的坐标块
    current_step = 0
    coord_block = []

    for i, line in enumerate(lines):
        if "Standard orientation:" in line or "Input orientation:" in line:
            current_step += 1
            if current_step == target_step_idx:
                # 开始提取坐标
                dash_count = 0
                for j in range(i + 1, len(lines)):
                    if "---------------------------------------" in lines[j]:
                        dash_count += 1
                        continue
                    if dash_count == 2:
                        parts = lines[j].split()
                        if len(parts) == 6:
                            atomic_num = int(parts[1])
                            symbol = PERIODIC_TABLE.get(atomic_num, f"X{atomic_num}")
                            coord_block.append(f" {symbol:<4} {parts[3]:>14} {parts[4]:>14} {parts[5]:>14}")
                    if dash_count == 3:
                        return coord_block
    return None


def update_gjf_safe(gjf_path, new_coords):
    if not new_coords:
        print("   [Error] 坐标块为空，停止更新。")
        return

    with open(gjf_path, 'r', encoding='utf-8') as f:
        lines = f.readlines()

    new_content = []
    charge_mult_pattern = re.compile(r'^\s*-?\d+\s+\d+\s*$')

    found_charge_line = False
    skip_old_coords = False

    for line in lines:
        # 修正关键词
        if line.startswith("#"):
            line = line.replace("noeigen,", "").replace(",noeigen", "")  # 删掉打架的关键词
            if "opt" in line and "cartesian" not in line:
                line = line.replace("opt=(", "opt=(cartesian,")
            new_content.append(line)
            continue

        if not found_charge_line and charge_mult_pattern.match(line.strip()):
            new_content.append(line)
            found_charge_line = True
            # 插入新坐标
            for c in new_coords:
                new_content.append(c + "\n")
            new_content.append("\n")
            skip_old_coords = True
            continue

        if skip_old_coords:
            if not line.strip():  # 遇到空行说明旧坐标跳完了
                skip_old_coords = False
            continue

        new_content.append(line)

    with open(gjf_path, 'w', encoding='utf-8') as f:
        f.writelines(new_content)
    print(f"   [Success] {gjf_path} 已修复。")


# ==========================================
out_file = "out_red_sol_opt/mol_4916_red_opt.out"
gjf_file = "input_red_opt_sol_gjf/mol_4916_red_opt.gjf"

if __name__ == "__main__":
    coords = extract_absolute_lowest_coords(out_file)
    if coords:
        update_gjf_safe(gjf_file, coords)
    else:
        print("   [Error] 提取失败，请检查 out 文件是否包含 Standard orientation 坐标表。")