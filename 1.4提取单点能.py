import os
import re
import pandas as pd

# ================= 路径配置 =================
# 1. 单点能输出文件夹
DIR_SP_OUT = r'sp_out_sol_N'

# 2. 之前生成的 CSV 文件
CSV_INPUT = 'thermo_data.csv'

# 3. 最终汇总的文件名
CSV_OUTPUT = 'final_energy_data.csv'


# ===========================================

def extract_sp_energy(filepath):
    """
    提取单点能电子能 (SCF Done)
    """
    energy = None
    try:
        with open(filepath, 'r', encoding='utf-8', errors='ignore') as f:
            content = f.read()

            # 检查是否正常结束
            if "Normal termination" not in content:
                print(f"[Warning] {os.path.basename(filepath)} did not terminate normally.")

            # 正则匹配 SCF Done (兼容多种泛函)
            # 匹配格式: SCF Done:  E(RM062X) =  -1234.56789012
            match = re.findall(r'SCF Done:\s+E\([^\)]+\)\s+=\s+([\d.-]+)', content)
            if match:
                # 取最后一次出现的能量值
                energy = float(match[-1])
    except Exception as e:
        print(f"Error reading {filepath}: {e}")
    return energy


def main():
    # 1. 加载现有的 thermo_data.csv
    if not os.path.exists(CSV_INPUT):
        print(f"Error: {CSV_INPUT} not found! Please make sure it's in the current folder.")
        return

    df = pd.read_csv(CSV_INPUT)
    # 确保 Filename 列是字符串，方便匹配
    df['Filename'] = df['Filename'].astype(str)

    # 创建一个字典存储单点能 {文件名: 能量}
    sp_results = {}

    # 2. 遍历单点能文件夹
    print(f"Processing folder: {DIR_SP_OUT} ...")
    files = [f for f in os.listdir(DIR_SP_OUT) if f.endswith('.out')]

    for filename in files:
        filepath = os.path.join(DIR_SP_OUT, filename)
        # 获取基础名 (例如 mol_0000_sp.out -> mol_0000_sp)
        # 注意：需要和 CSV 里的 Filename 匹配逻辑一致
        base_name = os.path.splitext(filename)[0]

        # 如果你的单点能文件名多了 _sp 后缀，需要在这里处理一下以便匹配 CSV
        # 假设 CSV 里的 Filename 是 mol_0000，而 SP 文件是 mol_0000_sp
        match_key = base_name.replace("_sp", "")

        energy = extract_sp_energy(filepath)
        if energy is not None:
            sp_results[match_key] = energy
            print(f"[Success] {filename}: {energy} Hartree")

    # 3. 将单点能插入到 DataFrame
    # 使用 map 匹配，找不到的填 NaN
    df['E_sp_soln'] = df['Filename'].map(sp_results)

    # 4. 计算最终自由能 (G_soln = E_sp + G_correction)
    # 检查是否有缺失值
    if df['G_Correction'].isnull().any() or df['E_sp_soln'].isnull().any():
        print("\n[Notice] Some rows have missing Thermo or SP energy data.")

    df['G_soln'] = df['E_sp_soln'] + df['G_Correction']

    # 5. 保存结果
    df.to_csv(CSV_OUTPUT, index=False)
    print(f"\nFinal data saved to: {CSV_OUTPUT}")
    print("Column 'E_sp_soln' added for Electronic Energy.")
    print("Column 'G_soln' added for Total Gibbs Free Energy (Hartree).")


if __name__ == "__main__":
    main()