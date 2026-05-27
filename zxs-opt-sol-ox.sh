#!/bin/bash
#SBATCH -p master
#SBATCH -N 1
#SBATCH -n 112

export g16root=/opt/share/software/gaussian
source /opt/share/software/gaussian/g16/bsd/g16.profile
export GAUSS_MEMDEF=100GB

# ================= 路径配置 =================
BASE_DIR=/media/c427/DATA1/node3/xzs-node3

# 输入文件夹 (你指定的氧化态输入目录)
IN_SOL_OX=${BASE_DIR}/opt_input_sol_ox

# 气相救援文件夹 (自动创建)
IN_GAS_OX=${BASE_DIR}/opt_input_gas_ox

# 输出文件夹
OUT_SOL_OX=${BASE_DIR}/out_ox_sol_opt
OUT_GAS_OX=${BASE_DIR}/out_ox_gas_opt
SCR_BASE=${BASE_DIR}/xzs-tmp

# 创建必要目录
mkdir -p "${IN_GAS_OX}" "${OUT_SOL_OX}" "${OUT_GAS_OX}" "${SCR_BASE}"

run_gjf () {
    gjf_path=$1
    name=$(basename "${gjf_path}" .gjf)
    SCRDIR=${SCR_BASE}/${name}
    
    # 确定输出路径
    if [[ "${gjf_path}" == *"${IN_SOL_OX}"* ]]; then
        out="${OUT_SOL_OX}/${name}.out"
        is_sol=true
    else
        out="${OUT_GAS_OX}/${name}.out"
        is_sol=false
    fi

    # 1. 断点续传逻辑
    if [ -s "${out}" ]; then
        # 检查文件末尾是否正常结束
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

    # 3. 失败救援机制 (仅针对液相任务)
    # 如果报错 Link 9999 (不收敛) 或 Convergence failure
    if grep -qE "Error termination request processed by link 9999|Convergence failure" "${out}"; then
        if [ "$is_sol" = true ]; then
            
            # 定义气相任务名称
            new_name="${name}_gas"
            new_gjf="${IN_GAS_OX}/${new_name}.gjf"
            new_out="${OUT_GAS_OX}/${new_name}.out"
            
            echo ">>> [FAIL RECOVERY] ${name} failed. Generating Gas-Phase task..."

            # === 关键改动：动态提取基组 ===
            # 从原文件中提取基组 (例如 6-31G(d) 或 Def2SVP)
            # 逻辑：找到 # 行，按 / 分割取第二部分，再按空格分割取第一部分
            basis_set=$(grep "^#" "${gjf_path}" | awk -F/ '{print $2}' | awk '{print $1}')
            
            # 如果提取失败，兜底默认使用 Def2SVP (比较安全)
            if [ -z "$basis_set" ]; then basis_set="Def2SVP"; fi

            # === 构造气相 GJF ===
            # 1. 复制头部资源配置 (过滤掉 %chk，防止冲突)
            grep "%" "${gjf_path}" | grep -vi "%chk" > "${new_gjf}"
            
            # 2. 写入 Route Section
            # 使用提取到的基组，加入强力收敛关键词 (calcfc, XQC)
            # 注意：这里去掉了 scrf 相关关键词
            echo "#p B3LYP/${basis_set} opt=(calcfc,maxcycles=100) freq Integral=Ultrafine SCF=(XQC,MaxCycle=500)" >> "${new_gjf}"
            echo "" >> "${new_gjf}"
            
            # 3. 写入标题
            echo "Gas phase fallback for ${name} (Basis: ${basis_set})" >> "${new_gjf}"
            echo "" >> "${new_gjf}"
            
            # 4. 提取电荷/多重度 和 坐标
            # awk 逻辑：找到数字对(如 1 2)开始打印，直到遇到空行停止
            # 这能完美避开末尾的溶剂参数
            awk '/^[+-]?[0-9] [0-9]/{p=1} p{print} /^$/{if(p)exit}' "${gjf_path}" >> "${new_gjf}"
            echo "" >> "${new_gjf}"
            echo "" >> "${new_gjf}"

            # 4. 立即原地运行气相任务
            gas_SCRDIR="${SCR_BASE}/${new_name}"
            rm -rf "${gas_SCRDIR}" && mkdir -p "${gas_SCRDIR}"
            export GAUSS_SCRDIR="${gas_SCRDIR}"
            
            echo ">>> [Retry Gas] Executing: ${new_name}"
            g16 < "${new_gjf}" > "${new_out}" 2>&1
            
            rm -rf "${gas_SCRDIR}"
            echo "<<< [Retry Done] Gas-Phase: ${new_name}"
        fi
    fi

    rm -rf "${SCRDIR}"
}

export -f run_gjf
export g16root GAUSS_MEMDEF SCR_BASE OUT_SOL_OX OUT_GAS_OX IN_SOL_OX IN_GAS_OX

# 并行执行，根据机器负载调整 -P 的数量 (推荐 4-8)
find "${IN_SOL_OX}" -name "*.gjf" | xargs -n 1 -P 4 bash -c 'run_gjf "$@"' _