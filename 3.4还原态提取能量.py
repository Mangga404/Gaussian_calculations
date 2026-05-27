import os
import re
import pandas as pd

# ================= 路径配置 =================
# 1. 还原态单点能输出文件夹 (Linux 算完拿回来的结果)
DIR_SP_OUT = r'sp_out_sol_red'

# 2. 之前 Python 生成的还原态 thermo CSV 文件
CSV_INPUT = 'thermo_data_red.csv'

# 3. 还原态最终汇总的文件名
CSV_OUTPUT = 'final_energy_data_red.csv'
# ===========================================

def extract_sp_energy(filepath):
    """提取单点能电子能 (SCF Done)"""
    energy = None
    try:
        with open(filepath, 'r', encoding='utf-8', errors='ignore') as f:
            content = f.read()
            if "Normal termination" not in content:
                # 只打印警告，不中断，因为有的任务可能报错但我们需要知道哪些没成功
                print(f"[Warning] {os.path.basename(filepath)} did not terminate normally.")

            # 正则匹配 SCF Done (还原态通常是 UM062X 或 M062X)
            # 兼容不同泛函输出格式
            match = re.findall(r'SCF Done:\s+E\([^\)]+\)\s+=\s+([\d.-]+)', content)
            if match:
                energy = float(match[-1]) # 提取最后一次 SCF Done 的能量
    except Exception as e:
        print(f"Error reading {filepath}: {e}")
    return energy


def main():
    # 1. 加载现有的 thermo_data_red.csv
    if not os.path.exists(CSV_INPUT):
        print(f"Error: {CSV_INPUT} not found!")
        return

    df = pd.read_csv(CSV_INPUT)
    # 统一列名：确保 ID 列存在
    id_col = 'Filename' if 'Filename' in df.columns else 'ID'
    df[id_col] = df[id_col].astype(str)

    # 创建字典存储单点能 {匹配ID: 能量}
    sp_results = {}

    # 2. 遍历单点能文件夹
    print(f"Processing red folder: {DIR_SP_OUT} ...")
    if not os.path.exists(DIR_SP_OUT):
        print(f"Error: Folder {DIR_SP_OUT} not found!")
        return

    files = [f for f in os.listdir(DIR_SP_OUT) if f.endswith('.out')]

    for filename in files:
        filepath = os.path.join(DIR_SP_OUT, filename)
        base_name = os.path.splitext(filename)[0]

        # 匹配逻辑：
        # 如果单点能文件名是 mol_0001_red_opt_sp
        # 而 CSV 里的 ID 是 mol_0001_red_opt
        # 去掉末尾的 _sp 得到 match_key
        match_key = base_name.replace("_sp", "")

        energy = extract_sp_energy(filepath)
        if energy is not None:
            sp_results[match_key] = energy
            print(f"[Success] {filename}: {energy} Hartree")

    # 3. 将单点能插入到 DataFrame
    # 还原态使用 E_sp_red 和 G_red 区分
    df['E_sp_red'] = df[id_col].map(sp_results)

    # 4. 计算最终自由能 (G_red = E_sp_red + G_Corr)
    g_corr_col = 'G_Correction' if 'G_Correction' in df.columns else 'G_Corr'

    # 只有当 E_sp_red 和 G_Corr 同时存在时才计算
    df['G_red'] = df['E_sp_red'] + df[g_corr_col]

    # 5. 保存结果
    df.to_csv(CSV_OUTPUT, index=False)

    # 统计成功率
    success_count = df['E_sp_red'].notnull().sum()
    print(f"\n处理完成！")
    print(f"成功匹配并提取能量: {success_count} / {len(df)}")
    print(f"结果保存至: {CSV_OUTPUT}")
    print(f"列名说明: 'E_sp_red' (电子能), 'G_red' (总吉布斯自由能)")


if __name__ == "__main__":
    main()