import pandas as pd

# ================= 路径配置 =================
FILE_NEUTRAL = 'final_energy_data.csv'  # 中性态 (最后一列 G_soln)
FILE_OX = 'final_energy_data_ox.csv'  # 氧化态 (最后一列 G_ox)
FILE_RED = 'final_energy_data_red.csv'  # 还原态 (最后一列 G_red)
FILE_MASTER = 'ML_Gibbs_DatabaseDesc_SI2.csv'  # 原始主数据库
OUTPUT_FILE = 'ML_Database_Final_Calculated.csv'

# 常量定义
HARTREE_TO_KCAL = 627.5095
FARADAY_KCAL = 23.061  # kcal/(mol*V)


# ===========================================

def main():
    print(">>> Loading data...")
    # 读取所有数据
    df_n = pd.read_csv(FILE_NEUTRAL)
    df_ox = pd.read_csv(FILE_OX)
    df_red = pd.read_csv(FILE_RED)
    df_master = pd.read_csv(FILE_MASTER)

    # 检查行数是否匹配
    if not (len(df_n) == len(df_ox) == len(df_red) == len(df_master)):
        print(f"[Warning] Row counts do not match!")
        print(f"Master: {len(df_master)}, N: {len(df_n)}, Ox: {len(df_ox)}, Red: {len(df_red)}")

    # 1. 提取能量并转换为 kcal/mol
    # 使用 iloc[:, -1] 提取最后一列 (G_soln, G_ox, G_red)
    g_n_kcal = df_n.iloc[:, -1] * HARTREE_TO_KCAL
    g_ox_kcal = df_ox.iloc[:, -1] * HARTREE_TO_KCAL
    g_red_kcal = df_red.iloc[:, -1] * HARTREE_TO_KCAL

    print(">>> Calculating potentials (V)...")

    # 2. 计算电位 (V)
    # 氧化电位 E_ox = -(G_ox - G_neutral) / F
    e_ox = -(g_ox_kcal - g_n_kcal) / FARADAY_KCAL

    # 还原电位 E_red = -(G_red - G_neutral) / F
    e_red = -(g_red_kcal - g_n_kcal) / FARADAY_KCAL

    # 3. 删除主表中的 'G' 列
    if 'G' in df_master.columns:
        df_master = df_master.drop(columns=['G'])
        print(">>> Column 'G' removed from master data.")

    # 4. 按顺序插入计算出的电位
    df_master['E_ox_V'] = e_ox
    df_master['E_red_V'] = e_red

    # 5. 保存最终结果
    df_master.to_csv(OUTPUT_FILE, index=False)

    print("-" * 30)
    print(f"Done! Potentials added and 'G' removed.")
    print(f"Final file saved to: {OUTPUT_FILE}")

    # 打印前5行校验
    print("\nCheck result (First 5 rows):")
    print(df_master[['E_ox_V', 'E_red_V']].head())


if __name__ == "__main__":
    main()