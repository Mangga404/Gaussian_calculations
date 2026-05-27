import os
import shutil
import pandas as pd
import re

# ================= 路径配置 =================
# 1. 溶液相输出文件夹 (待修复的目标)
DIR_SOL = r'out_sol_opt'

# 2. 气相输出文件夹 (备胎来源1)
DIR_GAS = r'out_gas_opt'

# 3. CSV 数据库路径 (用于查找邻居)
CSV_PATH = r'ML_Gibbs_DatabaseDesc_SI2.csv'


# ===========================================

def is_converged(filepath):
    """检查文件是否存在且含有 Normal termination"""
    if not os.path.exists(filepath):
        return False
    try:
        with open(filepath, 'r', encoding='utf-8', errors='ignore') as f:
            # 读取最后几行检查收敛，为了效率只读最后2KB
            f.seek(0, 2)  # 移动到末尾
            size = f.tell()
            f.seek(max(0, size - 2048))  # 回退2048字节
            content = f.read()
            return "Normal termination" in content
    except Exception:
        return False


def copy_content(src, dst):
    """将 src 的内容复制覆盖到 dst"""
    try:
        shutil.copy2(src, dst)
        return True
    except Exception as e:
        print(f"   [Error] Copy failed: {e}")
        return False


def get_neighbors_with_same_smiles(target_idx, df):
    """
    寻找上下SMILES相同的邻居索引
    target_idx: 当前分子的行号 (int)
    df: 数据表
    return: list of neighbor indices (e.g. [2045, 2047])
    """
    neighbors = []
    max_rows = len(df)

    # 获取目标的 SMILES (假设第一列是 SMILES)
    # iloc[row, 0] 取第 row 行，第 0 列
    try:
        target_smiles = df.iloc[target_idx, 0]
    except IndexError:
        print(f"   [Error] Index {target_idx} out of bounds in CSV.")
        return []

    # 向上找 (idx - 1, idx - 2 ...)
    curr = target_idx - 1
    while curr >= 0:
        if df.iloc[curr, 0] == target_smiles:
            neighbors.append(curr)
            curr -= 1
        else:
            break  # SMILES 不一样了就停止

    # 向下找 (idx + 1, idx + 2 ...)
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
        # header=0 假设第一行是标题，如果第一行就是数据请改 header=None
        df = pd.read_csv(CSV_PATH)
        print(f"Loaded {len(df)} rows.")
    except Exception as e:
        print(f"Error loading CSV: {e}")
        return

    # 获取所有需要检查的溶液文件
    if not os.path.exists(DIR_SOL):
        print(f"Error: Directory {DIR_SOL} not found.")
        return

    sol_files = [f for f in os.listdir(DIR_SOL) if f.endswith('.out') and not f.endswith('_gas.out')]

    print(f"Checking {len(sol_files)} files in {DIR_SOL}...\n")

    files_repaired = 0
    files_failed = 0

    for sol_file in sol_files:
        sol_path = os.path.join(DIR_SOL, sol_file)

        # 提取 ID (mol_xxxx.out -> xxxx)
        match = re.search(r'mol_(\d+)', sol_file)
        if not match:
            continue

        file_id = int(match.group(1))

        # === 步骤 0: 检查自身 ===
        if is_converged(sol_path):
            # print(f"[OK] {sol_file} is converged.")
            continue

        print(f"[Checking] {sol_file} (ID: {file_id}) failed. Attempting repair...")
        repaired = False

        # === 步骤 1: 读自身气相 (out_gas_opt/mol_xxxx_gas.out) ===
        gas_file = f"mol_{file_id}_gas.out"
        gas_path = os.path.join(DIR_GAS, gas_file)

        if is_converged(gas_path):
            print(f"   -> Found converged GAS file: {gas_file}. Copying...")
            if copy_content(gas_path, sol_path):
                repaired = True
                files_repaired += 1

        # === 步骤 2: 若未修复，找邻居 ===
        if not repaired:
            # 获取同 SMILES 邻居
            neighbors = get_neighbors_with_same_smiles(file_id, df)

            if neighbors:
                # print(f"   -> Found neighbors with same SMILES: {neighbors}")
                for nid in neighbors:
                    if repaired: break

                    # 2a. 查邻居溶液 (out_sol_opt/mol_yyyy.out)
                    n_sol_file = f"mol_{nid}.out"
                    n_sol_path = os.path.join(DIR_SOL, n_sol_file)
                    if is_converged(n_sol_path):
                        print(f"   -> Borrowing from Neighbor SOL: {n_sol_file}. Copying...")
                        if copy_content(n_sol_path, sol_path):
                            repaired = True
                            files_repaired += 1
                            break  # 找到了就停止找其他邻居

                    # 2b. 查邻居气相 (out_gas_opt/mol_yyyy_gas.out)
                    n_gas_file = f"mol_{nid}_gas.out"
                    n_gas_path = os.path.join(DIR_GAS, n_gas_file)
                    if is_converged(n_gas_path):
                        print(f"   -> Borrowing from Neighbor GAS: {n_gas_file}. Copying...")
                        if copy_content(n_gas_path, sol_path):
                            repaired = True
                            files_repaired += 1
                            break

        # === 结果汇报 ===
        if repaired:
            print(f"   [SUCCESS] {sol_file} has been repaired.")
        else:
            print(f"   [FAILURE] {sol_file} is strictly NOT CONVERGED (No substitutes found).")
            files_failed += 1

    print("\n" + "=" * 30)
    print(f"Summary:")
    print(f"Repaired files: {files_repaired}")
    print(f"Still failing : {files_failed}")
    print("=" * 30)


if __name__ == "__main__":
    main()