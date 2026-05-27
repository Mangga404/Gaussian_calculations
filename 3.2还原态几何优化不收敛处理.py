import os
import shutil
import pandas as pd
import re

# ================= 路径配置 =================
# 还原态液相输出目录 (Shell 脚本中的 OUT_SOL_RED)
DIR_SOL = r'out_red_sol_opt'
# 还原态气相输出目录 (Shell 脚本中的 OUT_GAS_RED)
DIR_GAS = r'out_red_gas_opt'
# 数据库文件
CSV_PATH = r'ML_Gibbs_DatabaseDesc_SI2.csv'


# ===========================================

def is_converged(filepath):
    """检查文件是否存在且含有 Normal termination"""
    if not os.path.exists(filepath):
        return False
    try:
        with open(filepath, 'r', encoding='utf-8', errors='ignore') as f:
            # 移到文件末尾检查最后 2048 字节，提高效率
            f.seek(0, 2)
            size = f.tell()
            f.seek(max(0, size - 2048))
            content = f.read()
            return "Normal termination" in content
    except Exception:
        return False


def copy_content(src, dst):
    """复制文件内容并保留元数据"""
    try:
        shutil.copy2(src, dst)
        return True
    except Exception as e:
        print(f"   [Error] Copy failed: {e}")
        return False


def get_neighbors_with_same_smiles(target_idx, df):
    """根据 CSV 索引寻找 SMILES 相同的邻居"""
    neighbors = []
    max_rows = len(df)
    try:
        # 假设第一列是 SMILES
        target_smiles = df.iloc[target_idx, 0]
    except IndexError:
        return []

    # 向上搜索
    curr = target_idx - 1
    while curr >= 0:
        if df.iloc[curr, 0] == target_smiles:
            neighbors.append(curr)
            curr -= 1
        else:
            break
    # 向下搜索
    curr = target_idx + 1
    while curr < max_rows:
        if df.iloc[curr, 0] == target_smiles:
            neighbors.append(curr)
            curr += 1
        else:
            break
    return neighbors


def main():
    print(">>> Loading CSV database...")
    try:
        df = pd.read_csv(CSV_PATH)
        print(f">>> Loaded {len(df)} rows.")
    except Exception as e:
        print(f"Error loading CSV: {e}")
        return

    if not os.path.exists(DIR_SOL):
        print(f"Error: Directory {DIR_SOL} not found.")
        return

    # 获取所有还原态输出文件 (排除救援用的 gas 文件)
    # 注意：根据你之前的习惯，还原态文件名可能包含 _re_opt 或 _red_opt
    sol_files = [f for f in os.listdir(DIR_SOL) if f.endswith('.out') and '_gas' not in f]
    print(f">>> Checking {len(sol_files)} files in {DIR_SOL}...\n")

    files_repaired = 0
    files_failed = 0

    for sol_file in sol_files:
        sol_path = os.path.join(DIR_SOL, sol_file)

        # 提取 ID (如从 mol_2844_re_opt.out 提取 2844)
        match = re.search(r'mol_(\d+)', sol_file)
        if not match:
            continue

        file_id_str = match.group(1)
        file_idx = int(file_id_str)
        id_width = len(file_id_str)  # 保持补零宽度

        # 如果本身已经收敛，跳过
        if is_converged(sol_path):
            continue

        print(f"[Checking] {sol_file} failed. Attempting repair...")
        repaired = False

        # === 策略 1: 检查自身的还原态气相救援结果 ===
        # 匹配逻辑：mol_2844_re_gas.out 或 mol_2844_red_gas.out
        # 根据你 shell 脚本的逻辑，这里优先查 red_gas
        gas_file = f"mol_{file_id_str}_red_gas.out"
        gas_path = os.path.join(DIR_GAS, gas_file)

        # 备选检查 re_gas (防止命名习惯不统一)
        if not os.path.exists(gas_path):
            gas_path = os.path.join(DIR_GAS, f"mol_{file_id_str}_re_gas.out")

        if is_converged(gas_path):
            print(f"   -> Found converged RED-GAS file. Copying...")
            if copy_content(gas_path, sol_path):
                repaired = True
                files_repaired += 1

        # === 策略 2: 寻找邻居（同分异构体）的还原态结果 ===
        if not repaired:
            neighbors = get_neighbors_with_same_smiles(file_idx, df)
            if neighbors:
                for nid in neighbors:
                    if repaired: break
                    nid_str = str(nid).zfill(id_width)

                    # 2a. 借用邻居的液相结果
                    # 尝试多种可能的后缀名
                    for suffix in ['_re_opt.out', '_red_opt.out']:
                        n_sol_file = f"mol_{nid_str}{suffix}"
                        n_sol_path = os.path.join(DIR_SOL, n_sol_file)

                        if is_converged(n_sol_path):
                            print(f"   -> Borrowing from Neighbor RED-SOL: {n_sol_file}...")
                            if copy_content(n_sol_path, sol_path):
                                repaired = True
                                break

                    if repaired:
                        files_repaired += 1
                        break

                    # 2b. 借用邻居的气相结果
                    for suffix in ['_re_gas.out', '_red_gas.out']:
                        n_gas_file = f"mol_{nid_str}{suffix}"
                        n_gas_path = os.path.join(DIR_GAS, n_gas_file)

                        if is_converged(n_gas_path):
                            print(f"   -> Borrowing from Neighbor RED-GAS: {n_gas_file}...")
                            if copy_content(n_gas_path, sol_path):
                                repaired = True
                                break

                    if repaired:
                        files_repaired += 1
                        break

        if repaired:
            print(f"   [SUCCESS] {sol_file} repaired.")
        else:
            print(f"   [FAILURE] {sol_file} still not converged.")
            files_failed += 1

    print("\n" + "=" * 30)
    print(f"Reduction Repair Summary:")
    print(f"Repaired files: {files_repaired}")
    print(f"Still failing : {files_failed}")
    print("=" * 30)


if __name__ == "__main__":
    main()