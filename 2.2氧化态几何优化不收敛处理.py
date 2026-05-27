import os
import shutil
import pandas as pd
import re

# ================= 路径配置 =================
DIR_SOL = r'out_ox_sol_opt'
DIR_GAS = r'out_ox_gas_opt'  # 确保这个路径和 Shell 脚本输出一致
CSV_PATH = r'ML_Gibbs_DatabaseDesc_SI2.csv'


# ===========================================

def is_converged(filepath):
    """检查文件是否存在且含有 Normal termination"""
    if not os.path.exists(filepath):
        return False
    try:
        with open(filepath, 'r', encoding='utf-8', errors='ignore') as f:
            f.seek(0, 2)
            size = f.tell()
            f.seek(max(0, size - 2048))
            content = f.read()
            return "Normal termination" in content
    except Exception:
        return False


def copy_content(src, dst):
    try:
        shutil.copy2(src, dst)
        return True
    except Exception as e:
        print(f"   [Error] Copy failed: {e}")
        return False


def get_neighbors_with_same_smiles(target_idx, df):
    neighbors = []
    max_rows = len(df)
    try:
        target_smiles = df.iloc[target_idx, 0]
    except IndexError:
        return []

    # 向上找
    curr = target_idx - 1
    while curr >= 0:
        if df.iloc[curr, 0] == target_smiles:
            neighbors.append(curr)
            curr -= 1
        else:
            break
    # 向下找
    curr = target_idx + 1
    while curr < max_rows:
        if df.iloc[curr, 0] == target_smiles:
            neighbors.append(curr)
            curr += 1
        else:
            break
    return neighbors


def main():
    print("Loading CSV database...")
    try:
        df = pd.read_csv(CSV_PATH)
        print(f"Loaded {len(df)} rows.")
    except Exception as e:
        print(f"Error loading CSV: {e}")
        return

    if not os.path.exists(DIR_SOL):
        print(f"Error: Directory {DIR_SOL} not found.")
        return

    # 获取所有 output 文件，排除 gas
    sol_files = [f for f in os.listdir(DIR_SOL) if f.endswith('.out') and not f.endswith('_gas.out')]
    print(f"Checking {len(sol_files)} files in {DIR_SOL}...\n")

    files_repaired = 0
    files_failed = 0

    for sol_file in sol_files:
        sol_path = os.path.join(DIR_SOL, sol_file)

        # === 修复点 1: 提取 ID 时保留原始字符串 ===
        # 比如 mol_0010_ox_opt.out -> file_id_str="0010"
        match = re.search(r'mol_(\d+)', sol_file)
        if not match:
            continue

        file_id_str = match.group(1)  # 保留字符串 "0010"
        file_idx = int(file_id_str)  # 转换为整数 10 (用于查 CSV)
        id_width = len(file_id_str)  # 记录宽度 4 (用于生成邻居文件名)

        # 检查自身是否收敛
        if is_converged(sol_path):
            continue

        print(f"[Checking] {sol_file} (ID: {file_id_str}) failed. Attempting repair...")
        repaired = False

        # === 步骤 1: 读自身氧化态气相 ===
        # 使用 file_id_str 拼接，保证是 mol_0010 而不是 mol_10
        gas_file = f"mol_{file_id_str}_ox_opt_gas.out"
        gas_path = os.path.join(DIR_GAS, gas_file)

        if is_converged(gas_path):
            print(f"   -> Found converged GAS file: {gas_file}. Copying...")
            if copy_content(gas_path, sol_path):
                repaired = True
                files_repaired += 1

        # === 步骤 2: 若未修复，找邻居 ===
        if not repaired:
            neighbors = get_neighbors_with_same_smiles(file_idx, df)
            if neighbors:
                for nid in neighbors:
                    if repaired: break

                    # === 修复点 2: 邻居文件名自动补零 ===
                    # 将邻居的 int ID (如 11) 格式化为 "0011"
                    nid_str = str(nid).zfill(id_width)

                    # 2a. 查邻居氧化态溶液
                    n_sol_file = f"mol_{nid_str}_ox_opt.out"
                    n_sol_path = os.path.join(DIR_SOL, n_sol_file)

                    if is_converged(n_sol_path):
                        print(f"   -> Borrowing from Neighbor SOL: {n_sol_file}. Copying...")
                        if copy_content(n_sol_path, sol_path):
                            repaired = True
                            files_repaired += 1
                            break

                    # 2b. 查邻居氧化态气相
                    n_gas_file = f"mol_{nid_str}_ox_opt_gas.out"
                    n_gas_path = os.path.join(DIR_GAS, n_gas_file)

                    if is_converged(n_gas_path):
                        print(f"   -> Borrowing from Neighbor GAS: {n_gas_file}. Copying...")
                        if copy_content(n_gas_path, sol_path):
                            repaired = True
                            files_repaired += 1
                            break

        if repaired:
            print(f"   [SUCCESS] {sol_file} has been repaired.")
        else:
            print(f"   [FAILURE] {sol_file} is strictly NOT CONVERGED.")
            files_failed += 1

    print("\n" + "=" * 30)
    print(f"Summary:")
    print(f"Repaired files: {files_repaired}")
    print(f"Still failing : {files_failed}")
    print("=" * 30)


if __name__ == "__main__":
    main()