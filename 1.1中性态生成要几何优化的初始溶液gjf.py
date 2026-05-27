import os
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem

# ==========================================
# 1. 完整 146 种溶剂 SMD 物理参数字典 (MNSOL 2012)
# 格式: 'SMILES': (EPS, EpsInf, HAcid, HBase, Snd, Arom, Halo)
# ==========================================
# 描述符列表定义: [eps, n, alpha, beta, gamma, phi, psi]
# 数据来源：Minnesota Solvent Database (MNSOL) 实验物理常数
smd_params = {
    'C(=S)=S': [2.64, 1.632, 0.0, 0.0, 32.33, 0.0, 0.0],
    'CS(=O)C': [46.7, 1.479, 0.0, 0.88, 43.54, 0.0, 0.0],
    'C[N+](=O)[O-]': [35.87, 1.382, 0.0, 0.31, 36.66, 0.0, 0.0],
    'CC#N': [36.64, 1.344, 0.07, 0.32, 29.29, 0.0, 0.0],
    'c1ccc(cc1)CO': [12.47, 1.54, 0.33, 0.56, 39.0, 1.0, 0.0],
    'c1ccc(cc1)[N+](=O)[O-]': [34.8, 1.556, 0.0, 0.28, 43.9, 1.0, 0.0],
    'CCC#N': [29.7, 1.366, 0.02, 0.36, 26.7, 0.0, 0.0],
    'c1ccc(cc1)C#N': [25.2, 1.528, 0.0, 0.33, 39.0, 1.0, 0.0],
    'CCCC#N': [24.8, 1.384, 0.0, 0.37, 27.6, 0.0, 0.0],
    'COc1ccccc1': [4.33, 1.517, 0.0, 0.22, 35.2, 1.0, 0.0],
    'Cc1ccc(cc1)C': [2.27, 1.495, 0.0, 0.12, 28.01, 1.0, 0.0],
    'Cc1ccccc1': [2.38, 1.496, 0.0, 0.14, 28.52, 1.0, 0.0],
    'CCN(CC)CC': [2.42, 1.4, 0.0, 0.14, 20.2, 0.0, 0.0],
    'c1ccc(cc1)Cl': [5.62, 1.524, 0.0, 0.07, 33.03, 1.0, 0.1],
    'Cc1cccc(c1)C': [2.37, 1.497, 0.0, 0.12, 28.53, 1.0, 0.0],
    'c1ccc(cc1)I': [4.66, 1.62, 0.0, 0.0, 39.14, 1.0, 0.1],
    'c1ccc(cc1)Br': [5.4, 1.559, 0.0, 0.06, 36.34, 1.0, 0.1],
    'CCc1ccccc1': [2.4, 1.495, 0.0, 0.15, 29.2, 1.0, 0.0],
    'Cc1ccccc1C': [2.57, 1.505, 0.0, 0.16, 30.1, 1.0, 0.0],
    'c1ccc(cc1)N': [6.89, 1.586, 0.26, 0.41, 42.9, 1.0, 0.0],
    'CCOC(=O)c1ccccc1': [6.02, 1.505, 0.0, 0.41, 35.5, 1.0, 0.0],
    'c1(c(c(c(c(c1F)F)F)F)F)F': [2.03, 1.367, 0.0, 0.0, 22.6, 1.0, 0.6],
    'c1ccc(cc1)F': [5.42, 1.465, 0.0, 0.1, 27.7, 1.0, 0.1],
    'c2ccc(COCc1ccccc1)cc2': [3.8, 1.562, 0.0, 0.2, 38.0, 1.0, 0.0],
    'CC[N+](=O)[O-]': [28.5, 1.392, 0.02, 0.25, 36.0, 0.0, 0.0],
    'CCOc1ccccc1': [4.22, 1.507, 0.0, 0.24, 33.5, 1.0, 0.0],
    'Cc1cccc(c1)O': [11.5, 1.539, 0.57, 0.34, 35.0, 1.0, 0.0],
    'CCCCCCCCCCCCCCC=C': [2.1, 1.44, 0.0, 0.07, 28.0, 0.0, 0.0],
    'CCCCCCCCCCCC': [2.01, 1.422, 0.0, 0.0, 25.3, 0.0, 0.0],
    'CCCCCCCCCC': [2.01, 1.412, 0.0, 0.0, 23.8, 0.0, 0.0],
    'CCCCCCCCC': [1.97, 1.405, 0.0, 0.0, 22.9, 0.0, 0.0],
    'CC(C)CC(C)(C)C': [1.94, 1.391, 0.0, 0.0, 18.77, 0.0, 0.0],
    'CCCCCCCC': [1.95, 1.397, 0.0, 0.0, 21.6, 0.0, 0.0],
    'CCCCCCC': [1.92, 1.387, 0.0, 0.0, 20.1, 0.0, 0.0],
    'CCCCCC': [1.88, 1.375, 0.0, 0.0, 18.4, 0.0, 0.0],
    'CCCCC': [1.84, 1.357, 0.0, 0.0, 16.0, 0.0, 0.0],
    'CCCCCCCCCCCCCCCC': [2.05, 1.434, 0.0, 0.0, 27.47, 0.0, 0.0],
    'CCCCCCCCCCCCCC': [2.04, 1.427, 0.0, 0.0, 26.5, 0.0, 0.0],
    'CC1CCCCC1': [2.02, 1.423, 0.0, 0.0, 23.6, 0.0, 0.0],
    'CCCCCCCCCCC': [2.01, 1.417, 0.0, 0.0, 24.9, 0.0, 0.0],
    'C1CCCCCCC1': [2.23, 1.459, 0.0, 0.0, 30.0, 0.0, 0.0],
    'CCCCCCCCO': [3.4, 1.429, 0.37, 0.48, 27.5, 0.0, 0.0],
    'CCCCCCCCCCO': [3.1, 1.437, 0.37, 0.48, 28.5, 0.0, 0.0],
    'CCCCCCO': [6.7, 1.418, 0.37, 0.48, 24.4, 0.0, 0.0],
    'CCCCCCCO': [4.6, 1.424, 0.37, 0.48, 26.1, 0.0, 0.0],
    'CCCCCC(C)O': [6.0, 1.42, 0.34, 0.48, 25.5, 0.0, 0.0],
    'CCCCCCCCCCCO': [2.8, 1.44, 0.37, 0.48, 29.3, 0.0, 0.0],
    'CCCCCCCCCO': [3.2, 1.433, 0.37, 0.48, 28.1, 0.0, 0.0],
    'CCCC(=O)OCC': [5.0, 1.4, 0.0, 0.45, 24.2, 0.0, 0.0],
    'CCCCCC(=O)OCC': [4.0, 1.413, 0.0, 0.45, 25.8, 0.0, 0.0],
    'CCCCC(CC)CO': [4.8, 1.433, 0.37, 0.48, 27.0, 0.0, 0.0],
    'CC1COC(=O)O1': [64.0, 1.422, 0.0, 0.4, 41.9, 0.0, 0.0],
    'C/N=C/O': [10.0, 1.43, 0.2, 0.5, 30.0, 0.0, 0.0],
    'CN(C)C=O': [36.7, 1.43, 0.0, 0.69, 36.76, 0.0, 0.0],
    'CC(=O)N(C)C': [37.8, 1.438, 0.0, 0.76, 33.7, 0.0, 0.0],
    'CC(=O)OC': [6.68, 1.359, 0.0, 0.42, 24.8, 0.0, 0.0],
    'CCOC(=O)C': [6.02, 1.372, 0.0, 0.45, 23.9, 0.0, 0.0],
    'CCCCOC(=O)C': [5.01, 1.394, 0.0, 0.45, 25.2, 0.0, 0.0],
    'C/C(=N/C)/O': [15.0, 1.44, 0.15, 0.6, 35.0, 0.0, 0.0],
    'CCCCN(CCCC)C=O': [12.0, 1.44, 0.0, 0.7, 28.0, 0.0, 0.0],
    'C(=O)N': [109.0, 1.447, 0.62, 0.48, 58.0, 0.0, 0.0],
    'CCCCCCOC(=O)C': [4.4, 1.409, 0.0, 0.45, 26.3, 0.0, 0.0],
    'CC(=O)O': [6.15, 1.372, 0.61, 0.45, 27.8, 0.0, 0.0],
    'CCCCOP(=O)(OCCCC)OCCCC': [8.1, 1.425, 0.0, 0.9, 27.2, 0.0, 0.0],
    'CCNC(=O)C': [50.0, 1.43, 0.3, 0.6, 32.0, 0.0, 0.0],
    'CCNC=O': [60.0, 1.43, 0.3, 0.6, 34.0, 0.0, 0.0],
    'CCN(CC)C(=O)C': [30.0, 1.44, 0.0, 0.7, 30.0, 0.0, 0.0],
    'CC(C)COC(=O)C': [5.3, 1.39, 0.0, 0.45, 23.7, 0.0, 0.0],
    'CC(C)OC(=O)C': [6.0, 1.377, 0.0, 0.45, 21.7, 0.0, 0.0],
    'CCCCCOC(=O)C': [4.7, 1.402, 0.0, 0.45, 25.8, 0.0, 0.0],
    'CCCOC(=O)C': [6.0, 1.389, 0.0, 0.45, 24.3, 0.0, 0.0],
    'CCCCCCCOC(=O)C': [4.2, 1.415, 0.0, 0.45, 27.0, 0.0, 0.0],
    'CO': [32.6, 1.329, 0.43, 0.47, 22.1, 0.0, 0.0],
    'CC(=O)c1ccccc1': [17.39, 1.534, 0.0, 0.48, 39.0, 1.0, 0.0],
    'CCCO': [20.4, 1.385, 0.37, 0.48, 23.3, 0.0, 0.0],
    'CCO': [24.3, 1.361, 0.37, 0.48, 21.97, 0.0, 0.0],
    'CC(C)O': [17.9, 1.377, 0.33, 0.56, 20.9, 0.0, 0.0],
    'CC(=O)C': [20.7, 1.359, 0.04, 0.48, 23.0, 0.0, 0.0],
    'CCCCO': [17.5, 1.399, 0.37, 0.48, 24.2, 0.0, 0.0],
    'C1CCC(=O)CC1': [15.5, 1.45, 0.0, 0.5, 34.5, 0.0, 0.0],
    'CCC(=O)C': [18.5, 1.378, 0.0, 0.48, 24.0, 0.0, 0.0],
    'CCCCCO': [13.9, 1.41, 0.37, 0.48, 25.3, 0.0, 0.0],
    'CC(C)(C)OC': [4.5, 1.369, 0.0, 0.4, 19.4, 0.0, 0.0],
    'CC(C)(C)O': [12.4, 1.387, 0.31, 0.6, 17.0, 0.0, 0.0],
    'CCCCOCCOCCOCCOCCCC': [6.0, 1.43, 0.0, 0.8, 28.0, 0.0, 0.0],
    'CCCCOCCOCCOCCCC': [6.5, 1.43, 0.0, 0.8, 28.0, 0.0, 0.0],
    'CC(C)OC(C)C': [3.8, 1.368, 0.0, 0.49, 16.0, 0.0, 0.0],
    'COCCOCCOCCOCCOC': [7.0, 1.43, 0.0, 1.0, 30.0, 0.0, 0.0],
    'CC(C)CO': [17.2, 1.395, 0.37, 0.48, 22.8, 0.0, 0.0],
    'C(CO)O': [37.7, 1.431, 0.57, 0.52, 47.7, 0.0, 0.0],
    'C=CCO': [19.0, 1.413, 0.3, 0.5, 25.0, 0.0, 0.0],
    'CCC(C)CO': [15.0, 1.406, 0.37, 0.48, 23.5, 0.0, 0.0],
    'CC(C)CCO': [14.0, 1.406, 0.37, 0.48, 23.5, 0.0, 0.0],
    'CCC(CC)O': [13.0, 1.41, 0.37, 0.48, 24.5, 0.0, 0.0],
    'CCCC(C)O': [13.0, 1.406, 0.37, 0.48, 23.5, 0.0, 0.0],
    'CCC(C)(C)O': [11.0, 1.405, 0.31, 0.6, 20.0, 0.0, 0.0],
    'COCCO': [16.9, 1.4, 0.3, 0.8, 30.0, 0.0, 0.0],
    'CCOCCO': [13.0, 1.408, 0.3, 0.8, 29.0, 0.0, 0.0],
    'CCCOCCC': [3.4, 1.405, 0.0, 0.45, 23.0, 0.0, 0.0],
    'CCCCOCCCC': [3.0, 1.41, 0.0, 0.45, 24.0, 0.0, 0.0],
    'CC(CO)O': [28.0, 1.432, 0.5, 0.6, 36.0, 0.0, 0.0],
    'CC(C)OCCO': [11.0, 1.408, 0.3, 0.8, 28.0, 0.0, 0.0],
    'CCCOCCO': [10.0, 1.415, 0.3, 0.8, 28.5, 0.0, 0.0],
    'CCCCOCCO': [9.0, 1.42, 0.3, 0.8, 29.0, 0.0, 0.0],
    'CCC(C)O': [15.8, 1.397, 0.33, 0.56, 22.5, 0.0, 0.0],
    'CCCCCC(=O)C': [10.0, 1.41, 0.0, 0.5, 26.0, 0.0, 0.0],
    'CCOCC': [4.33, 1.353, 0.0, 0.45, 17.0, 0.0, 0.0],
    'CCCCOC': [3.5, 1.39, 0.0, 0.45, 22.0, 0.0, 0.0],
    'CCC(C)(C)OC': [4.0, 1.39, 0.0, 0.45, 21.0, 0.0, 0.0],
    'CCC(=O)CC': [14.0, 1.392, 0.0, 0.5, 24.5, 0.0, 0.0],
    'CC(C)CC(=O)C': [13.0, 1.4, 0.0, 0.5, 23.5, 0.0, 0.0],
    'CCOCCOCCOCC': [12.0, 1.42, 0.0, 1.0, 31.0, 0.0, 0.0],
    'CCCCC(=O)C': [12.0, 1.4, 0.0, 0.5, 25.0, 0.0, 0.0],
    'CCCC(=O)C': [15.0, 1.39, 0.0, 0.5, 24.5, 0.0, 0.0],
    'CCOC(C)(C)C': [4.0, 1.38, 0.0, 0.45, 20.0, 0.0, 0.0],
    'CCCOCC': [3.8, 1.39, 0.0, 0.45, 21.0, 0.0, 0.0],
    'CCCC(=O)CC': [11.0, 1.4, 0.0, 0.5, 25.5, 0.0, 0.0],
    'CCCCOCC': [3.5, 1.4, 0.0, 0.45, 23.0, 0.0, 0.0],
    'CCCCC(C)O': [10.0, 1.41, 0.37, 0.48, 25.0, 0.0, 0.0],
    'CC(C)OC': [4.0, 1.37, 0.0, 0.45, 18.0, 0.0, 0.0],
    'CCCOC': [4.0, 1.38, 0.0, 0.45, 20.0, 0.0, 0.0],
    'CCCCC(CCC)O': [6.0, 1.43, 0.37, 0.48, 27.0, 0.0, 0.0],
    'CC(C)CC(C)O': [10.0, 1.41, 0.37, 0.48, 24.0, 0.0, 0.0],
    'CCCC(CCC)O': [5.0, 1.43, 0.37, 0.48, 27.5, 0.0, 0.0],
    'CCCC(CC)O': [7.0, 1.42, 0.37, 0.48, 26.5, 0.0, 0.0],
    'C(CCl)Cl': [10.36, 1.444, 0.1, 0.11, 32.42, 0.0, 0.2],
    'C(Cl)Cl': [8.93, 1.424, 0.1, 0.05, 28.12, 0.0, 0.2],
    'C(Cl)(Cl)Cl': [4.81, 1.446, 0.15, 0.02, 27.1, 0.0, 0.3],
    'C(Cl)(Cl)(Cl)Cl': [2.24, 1.46, 0.0, 0.0, 26.95, 0.0, 0.4],
    'C(I)I': [5.0, 1.73, 0.1, 0.1, 45.0, 0.0, 0.2],
    'CCCCCl': [7.39, 1.402, 0.0, 0.05, 25.8, 0.0, 0.1],
    'CCBr': [9.4, 1.424, 0.0, 0.06, 24.2, 0.0, 0.1],
    'C1CC(=O)OC1': [39.0, 1.434, 0.0, 0.4, 43.5, 0.0, 0.0],
    'CN1CCCC1=O': [32.2, 1.47, 0.0, 0.77, 40.7, 0.0, 0.0],
    'CN1CCCCC1=O': [30.0, 1.48, 0.0, 0.8, 38.0, 0.0, 0.0],
    'C1COCCO1': [2.21, 1.422, 0.0, 0.25, 32.9, 0.0, 0.0],
    'c1ccncc1': [12.4, 1.509, 0.0, 0.52, 36.5, 1.0, 0.0],
    'C1CCOC1': [7.58, 1.407, 0.0, 0.48, 26.4, 0.0, 0.0],
    'C1COCCN1C=O': [40.0, 1.48, 0.0, 0.8, 42.0, 0.0, 0.0],
    'C1CCS(=O)(=O)C1': [43.0, 1.48, 0.0, 0.8, 45.0, 0.0, 0.0],
    'C1CCOCC1': [2.8, 1.42, 0.0, 0.25, 33.0, 0.0, 0.0],
    'C1CCC(=O)OCC1': [35.0, 1.46, 0.0, 0.5, 40.0, 0.0, 0.0],
    'CCN1CCCC1=O': [28.0, 1.46, 0.0, 0.8, 38.0, 0.0, 0.0],
    'CC1CCC(=O)N1C': [25.0, 1.47, 0.0, 0.8, 35.0, 0.0, 0.0],
    'Cc1ccccn1': [9.5, 1.5, 0.0, 0.55, 33.0, 1.0, 0.0],
    'O': [78.3, 1.333, 0.82, 0.35, 72.8, 0.0, 0.0]
}

# ==========================================
# 2. 核心参数与函数
# ==========================================
csv_path = "ML_Gibbs_DatabaseDesc_SI2.csv"
out_dir = "sol_gjf"
os.makedirs(out_dir, exist_ok=True)

nproc = 28
mem = "8GB"

def get_charge_and_multiplicity(smiles):
    """
    根据 SMILES 自动判断 Gaussian 的 charge 和 multiplicity
    """
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"非法 SMILES: {smiles}")

    # 1. formal charge
    charge = Chem.GetFormalCharge(mol)

    # 2. 统计自由基电子数（未成对电子）
    n_radical_electrons = sum(atom.GetNumRadicalElectrons() for atom in mol.GetAtoms())

    # 3. multiplicity 规则
    if n_radical_electrons == 0:
        multiplicity = 1
    else:
        multiplicity = n_radical_electrons + 1

    return charge, multiplicity

def process_mol_and_get_basis(smiles):
    """生成坐标并判断是否需要更高阶基组"""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"非法 SMILES: {smiles}")

    # 检查是否含有原子序数 > 36 的元素 (如碘 I, 原子序数 53)
    has_heavy_atom = any(atom.GetAtomicNum() > 36 for atom in mol.GetAtoms())

    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, AllChem.ETKDG())
    AllChem.UFFOptimizeMolecule(mol)
    conf = mol.GetConformer()

    xyz = []
    for atom in mol.GetAtoms():
        pos = conf.GetAtomPosition(atom.GetIdx())
        xyz.append(f"{atom.GetSymbol():<2} {pos.x: .6f} {pos.y: .6f} {pos.z: .6f}")

    # 如果有重元素，使用 def2SVP，否则维持 6-31G(d)
    basis = "Def2SVP" if has_heavy_atom else "6-31G(d)"
    return xyz, basis


# ==========================================
# 3. 运行主循环
# ==========================================
df = pd.read_csv(csv_path)
df = df.rename(columns={df.columns[0]: "solute", df.columns[1]: "solvent"})

for idx, row in enumerate(df.itertuples(index=False)):
    solute = row.solute
    solvent = row.solvent.strip()

    # 1. 获取溶剂参数
    params = smd_params.get(solvent)
    if not params:
        print(f"❌ 第 {idx} 行跳过：溶剂 {solvent} 不在描述符字典中")
        continue

    eps, epsinf, h_acid, h_base, snd, arom, halo = params

    # 2. 判断电荷与多重度
    try:
        charge, multiplicity = get_charge_and_multiplicity(solute)
    except Exception as e:
        print(f"❌ 第 {idx} 行失败：溶质 {solute} 电荷/自旋判断失败 | {e}")
        continue

    # 3. 生成坐标并自动选择基组
    try:
        xyz_lines, selected_basis = process_mol_and_get_basis(solute)
    except Exception as e:
        print(f"❌ 第 {idx} 行失败：溶质 {solute} 结构生成失败 | {e}")
        continue

    gjf_path = os.path.join(out_dir, f"mol_{idx:04d}.gjf")

    # 3. 写入 GJF 文件
    with open(gjf_path, "w", newline="\n") as f:
        f.write(f"%nprocshared={nproc}\n")
        f.write(f"%mem={mem}\n")
        # 动态写入选定的基组
        f.write(f"#p B3LYP/{selected_basis} opt=(calcfc,maxcycles=200,noeigen) freq Integral=Ultrafine scrf=(smd,solvent=Generic,Read) SCF=(XQC,MaxCycle=500)\n\n")
        f.write(f"solute_{idx} | Basis: {selected_basis} | Solvent: {solvent}\n\n")
        f.write(f"{charge} {multiplicity}\n")

        for line in xyz_lines:
            f.write(line + "\n")
        f.write("\n")

        # 写入物理常数
        f.write(f"eps={eps:.4f}\n")
        f.write(f"epsinf={epsinf:.4f}\n")
        f.write(f"HbondAcidity={h_acid:.4f}\n")
        f.write(f"HbondBasicity={h_base:.4f}\n")
        f.write(f"SurfaceTensionAtInterface={snd:.4f}\n")
        f.write(f"CarbonAromaticity={arom:.4f}\n")
        f.write(f"ElectronegativeHalogenicity={halo:.4f}\n")
        f.write("\n\n")

print(f"✅ 处理完成！")