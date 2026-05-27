#!/bin/bash
#SBATCH -p master
#SBATCH -N 1
#SBATCH -n 112

export g16root=/opt/share/software/gaussian
source /opt/share/software/gaussian/g16/bsd/g16.profile
export GAUSS_MEMDEF=100GB

# ================= 路径配置 =================
BASE_DIR=/media/c427/DATA1/node3/xzs-node3

# 输入文件夹 (还原态输入目录)
IN_SOL_RED=${BASE_DIR}/opt_input_sol_red

# 气相救援文件夹 (自动创建，用于存放液相不收敛时的气相任务)
IN_GAS_RED=${BASE_DIR}/opt_input_gas_red

# 输出文件夹
OUT_SOL_RED=${BASE_DIR}/out_red_sol_opt
OUT_GAS_RED=${BASE_DIR}/out_red_gas_opt
SCR_BASE=${BASE_DIR}/xzs-tmp-red

# 创建必要目录
mkdir -p "${IN_GAS_RED}" "${OUT_SOL_RED}" "${OUT_GAS_RED}" "${SCR_BASE}"

run_gjf () {
    gjf_path=$1
    name=$(basename "${gjf_path}" .gjf)
    SCRDIR=${SCR_BASE}/${name}
    
    # 确定当前任务是液相还是气相救援
    if [[ "${gjf_path}" == *"${IN_SOL_RED}"* ]]; then
        out="${OUT_SOL_RED}/${name}.out"
        is_sol=true
    else
        out="${OUT_GAS_RED}/${name}.out"
        is_sol=false
    fi

    # 1. 断点续传逻辑
    if [ -s "${out}" ]; then
        if tail -n 10 "${out}" | grep -q "Normal termination"; then
            echo ">>> [Skip] ${name} already finished."
            return
        fi
    fi

    # 2. 运行当前任务
    rm -rf "${SCRDIR}" && mkdir -p "${SCRDIR}"
    export GAUSS_SCRDIR="${SCRDIR}"
    
    echo ">>> [Running] ${name} -> ${out}"
    g16 < "${gjf_path}" > "${out}" 2>&1

    # 3. 失败救援机制 (针对还原态阴离子特别加固)
    # 如果报错 Link 9999 (几何优化不收敛) 或 Convergence failure (SCF不收敛)
    if grep -qE "Error termination request processed by link 9999|Convergence failure" "${out}"; then
        if [ "$is_sol" = true ]; then
            
            # 定义气相任务名称，例如 mol_0001_red_opt -> mol_0001_red_gas
            new_name="${name/red_opt/red_gas}"
            new_gjf="${IN_GAS_RED}/${new_name}.gjf"
            new_out="${OUT_GAS_RED}/${new_name}.out"
            
            echo ">>> [REDUCTION FAIL] ${name} failed. Generating Gas-Phase fallback..."

            # === 动态提取基组 ===
            basis_set=$(grep "^#" "${gjf_path}" | awk -F/ '{print $2}' | awk '{print $1}')
            if [ -z "$basis_set" ]; then basis_set="Def2SVP"; fi

            # === 构造气相 GJF (去掉溶剂，增加收敛稳定性) ===
            # 1. 复制头部配置
            grep "%" "${gjf_path}" | grep -vi "%chk" > "${new_gjf}"
            
            # 2. 写入 Route Section
            # 还原态气相救援建议增加 nosymm 
            echo "#p B3LYP/${basis_set} opt=(calcfc,maxcycles=150,noeigen) freq Integral=Ultrafine SCF=(XQC,MaxCycle=500)" >> "${new_gjf}"
            echo "" >> "${new_gjf}"
            
            # 3. 写入标题
            echo "Gas phase fallback for Reduction state: ${name}" >> "${new_gjf}"
            echo "" >> "${new_gjf}"
            
            # 4. 提取电荷/多重度 (如 -1 2) 和 坐标
            awk '/^[+-]?[0-9] [0-9]/{p=1} p{print} /^$/{if(p)exit}' "${gjf_path}" >> "${new_gjf}"
            echo "" >> "${new_gjf}"
            echo "" >> "${new_gjf}"

            # 5. 运行气相任务
            gas_SCRDIR="${SCR_BASE}/${new_name}"
            rm -rf "${gas_SCRDIR}" && mkdir -p "${gas_SCRDIR}"
            export GAUSS_SCRDIR="${gas_SCRDIR}"
            
            echo ">>> [Retry Gas] Executing Anion-Gas: ${new_name}"
            g16 < "${new_gjf}" > "${new_out}" 2>&1
            
            rm -rf "${gas_SCRDIR}"
        fi
    fi

    rm -rf "${SCRDIR}"
}

export -f run_gjf
export g16root GAUSS_MEMDEF SCR_BASE OUT_SOL_RED OUT_GAS_RED IN_SOL_RED IN_GAS_RED

# 还原态计算比中性态更吃内存和CPU，建议 -P 4 或 -P 2
find "${IN_SOL_RED}" -name "*.gjf" | xargs -n 1 -P 4 bash -c 'run_gjf "$@"' _