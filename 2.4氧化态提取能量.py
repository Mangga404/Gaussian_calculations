import os
import re
import pandas as pd

# ================= 路径配置 =================
# 1. 氧化态单点能输出文件夹 (Linux 算完拿回来的结果)
DIR_SP_OUT = r'sp_out_sol_ox'

# 2. 之前 Python 生成的氧化态 thermo CSV 文件
CSV_INPUT = 'thermo_data_ox.csv'

# 3. 氧化态最终汇总的文件名
CSV_OUTPUT = 'final_energy_data_ox.csv'


# ===========================================

def extract_sp_energy(filepath):
    """提取单点能电子能 (SCF Done)"""
    energy = None
    try:
        with open(filepath, 'r', encoding='utf-8', errors='ignore') as f:
            content = f.read()
            if "Normal termination" not in content:
                print(f"[Warning] {os.path.basename(filepath)} did not terminate normally.")

            # 正则匹配 SCF Done (氧化态通常是 UM062X)
            match = re.findall(r'SCF Done:\s+E\([^\)]+\)\s+=\s+([\d.-]+)', content)
            if match:
                energy = float(match[-1])
    except Exception as e:
        print(f"Error reading {filepath}: {e}")
    return energy


def main():
    # 1. 加载现有的 thermo_data_ox.csv
    if not os.path.exists(CSV_INPUT):
        print(f"Error: {CSV_INPUT} not found!")
        return

    df = pd.read_csv(CSV_INPUT)
    # 统一列名：确保 ID 列存在 (之前脚本里叫 Filename 或 ID)
    id_col = 'Filename' if 'Filename' in df.columns else 'ID'
    df[id_col] = df[id_col].astype(str)

    # 创建字典存储单点能 {匹配ID: 能量}
    sp_results = {}

    # 2. 遍历单点能文件夹
    print(f"Processing ox folder: {DIR_SP_OUT} ...")
    if not os.path.exists(DIR_SP_OUT):
        print(f"Error: Folder {DIR_SP_OUT} not found!")
        return

    files = [f for f in os.listdir(DIR_SP_OUT) if f.endswith('.out')]

    for filename in files:
        filepath = os.path.join(DIR_SP_OUT, filename)
        base_name = os.path.splitext(filename)[0]

        # 匹配逻辑：
        # 如果单点能文件名是 mol_6085_ox_opt_sp
        # 而 CSV 里的 ID 是 mol_6085_ox_opt
        # 我们需要去掉末尾的 _sp
        match_key = base_name.replace("_sp", "")

        energy = extract_sp_energy(filepath)
        if energy is not None:
            sp_results[match_key] = energy
            print(f"[Success] {filename}: {energy} Hartree")

    # 3. 将单点能插入到 DataFrame
    # 氧化态建议使用不一样的列名以示区分，例如 E_sp_ox 和 G_ox
    df['E_sp_ox'] = df[id_col].map(sp_results)

    # 4. 计算最终自由能 (G_ox = E_sp_ox + G_Corr)
    # 注意：氧化态 CSV 里的热力学校正列名可能是 G_Correction 或 G_Corr
    g_corr_col = 'G_Correction' if 'G_Correction' in df.columns else 'G_Corr'

    df['G_ox'] = df['E_sp_ox'] + df[g_corr_col]

    # 5. 保存结果
    df.to_csv(CSV_OUTPUT, index=False)

    # 统计成功率
    success_count = df['E_sp_ox'].notnull().sum()
    print(f"\n处理完成！")
    print(f"成功匹配并提取能量: {success_count} / {len(df)}")
    print(f"结果保存至: {CSV_OUTPUT}")
    print(f"列名说明: 'E_sp_ox' (电子能), 'G_ox' (总吉布斯自由能)")


if __name__ == "__main__":
    main()