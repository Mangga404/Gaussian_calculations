#!/bin/bash
#SBATCH -p master
#SBATCH -N 1
#SBATCH -n 112

export g16root=/opt/share/software/gaussian
source /opt/share/software/gaussian/g16/bsd/g16.profile
export GAUSS_MEMDEF=100GB

# 路径定义
BASE_DIR=/media/c427/DATA1/node3/xzs-node3
IN_SOL=${BASE_DIR}/input_sol_N
IN_GAS=${BASE_DIR}/input_gas_N
OUT_SOL=${BASE_DIR}/out_sol
OUT_GAS=${BASE_DIR}/out_gas
SCR_BASE=${BASE_DIR}/xzs-tmp

# 创建必要目录
mkdir -p ${IN_GAS} ${OUT_SOL} ${OUT_GAS} ${SCR_BASE}

run_gjf () {
    gjf_path=$1
    name=$(basename "${gjf_path}" .gjf)
    SCRDIR=${SCR_BASE}/${name}
    
    # 确定输出路径
    if [[ "${gjf_path}" == *"${IN_SOL}"* ]]; then
        out="${OUT_SOL}/${name}.out"
        is_sol=true
    else
        out="${OUT_GAS}/${name}.out"
        is_sol=false
    fi

    # 1. 断点续传逻辑
    if [ -s "${out}" ]; then
        if tail -n 10 "${out}" | grep -q "Normal termination"; then
            echo ">>> Skip ${name}, already finished."
            return
        fi
    fi

    # 2. 运行当前任务
    rm -rf "${SCRDIR}" && mkdir -p "${SCRDIR}"
    export GAUSS_SCRDIR="${SCRDIR}"
    echo ">>> Running ${name} -> ${out}"
    g16 < "${gjf_path}" > "${out}" 2>&1

    # 3. 失败判定：如果是溶液相任务且不收敛
    if grep -qE "Error termination request processed by link 9999|Convergence failure" "${out}"; then
        if [ "$is_sol" = true ]; then
            new_name="${name}_gas"
            new_gjf="${IN_GAS}/${new_name}.gjf"
            new_out="${OUT_GAS}/${new_name}.out"
            
            echo ">>> [CONVERGE FAIL] ${name} failed. Generating Gas-Phase task: ${new_gjf}"

            # 构造气相 GJF (完全不带 %chk)
            # 提取所有 % 开头的行，但过滤掉 %chk
            grep "%" "${gjf_path}" | grep -vi "%chk" > "${new_gjf}"
            
            # 写入气相 Route Section
            echo "#p B3LYP/6-31G(d) opt=(calcfc,maxcycles=100) freq Integral=Ultrafine SCF=(XQC,MaxCycle=500)" >> "${new_gjf}"
            echo "" >> "${new_gjf}"
            echo "Gas phase fallback from ${name}" >> "${new_gjf}"
            echo "" >> "${new_gjf}"
            
            # 提取电荷多重度和坐标（遇到第一个空行停止，完美避开末尾溶剂参数）
            awk '/^[+-]?[0-9] [0-9]/{p=1} p{print} /^$/{if(p)exit}' "${gjf_path}" >> "${new_gjf}"
            echo "" >> "${new_gjf}"
            echo "" >> "${new_gjf}"

            # 4. 立即原地运行新生成的气相任务
            gas_SCRDIR="${SCR_BASE}/${new_name}"
            rm -rf "${gas_SCRDIR}" && mkdir -p "${gas_SCRDIR}"
            export GAUSS_SCRDIR="${gas_SCRDIR}"
            
            echo ">>> Executing Gas-Phase Follow-up: ${new_name} -> ${new_out}"
            g16 < "${new_gjf}" > "${new_out}" 2>&1
            
            rm -rf "${gas_SCRDIR}"
            echo "<<< Finished Gas-Phase: ${new_name}"
        fi
    fi

    rm -rf "${SCRDIR}"
}

export -f run_gjf
export g16root GAUSS_MEMDEF SCR_BASE OUT_GAS OUT_SOL IN_SOL IN_GAS

# 遍历溶液目录下的所有 gjf 提交任务
find "${IN_SOL}" -name "*.gjf" | xargs -n 1 -P 4 bash -c 'run_gjf "$@"' _