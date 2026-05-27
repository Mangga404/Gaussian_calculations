#!/bin/bash
#SBATCH -p master
#SBATCH -N 1
#SBATCH -n 112

# 环境配置
export g16root=/opt/share/software/gaussian
source /opt/share/software/gaussian/g16/bsd/g16.profile

# 路径定义 (已修改为氧化态专用路径)
BASE_DIR=/media/c427/DATA1/node3/xzs-node3
IN_SP=${BASE_DIR}/sp_input_sol_ox            # 对应刚才 Python 生成的文件夹
OUT_SP=${BASE_DIR}/sp_out_sol_ox             # 氧化态输出文件夹
SCR_BASE=${BASE_DIR}/xzs-tmp-ox          # 氧化态专用临时目录

mkdir -p "${OUT_SP}" "${SCR_BASE}"

run_sp_task() {
    gjf_file=$1
    name=$(basename "${gjf_file}" .gjf)
    out_file="${OUT_SP}/${name}.out"
    
    # 1. 检查是否已经正常算完
    if [[ -s "${out_file}" ]]; then
        if grep -q "Normal termination" "${out_file}"; then
            echo ">>> [Skip] ${name} already finished."
            return
        fi
    fi

    # 2. 准备临时文件夹
    task_scr="${SCR_BASE}/${name}"
    rm -rf "${task_scr}" && mkdir -p "${task_scr}"
    export GAUSS_SCRDIR="${task_scr}"

    # 3. 运行计算
    echo ">>> [Running] ${name} ..."
    # 注意：这里直接调用 g16，内存和核数由 GJF 文件内部的 %mem 和 %nprocshared 控制
    g16 < "${gjf_file}" > "${out_file}" 2>&1

    # 4. 清理临时文件（只有正常结束才清理，方便报错后排查）
    if grep -q "Normal termination" "${out_file}"; then
        rm -rf "${task_scr}"
        echo ">>> [Success] ${name} finished."
    else
        echo ">>> [Error] ${name} failed. Check ${out_file}"
    fi
}

export -f run_sp_task
export g16root OUT_SP SCR_BASE

# === 并行策略调整 ===
# 氧化态 SP 使用 def2TZVP，比中性态更吃资源。
# 如果你每个 GJF 写的 %nprocshared=28，而总核数是 112，
# 那么 -P 4 (112/28=4) 是最完美的。
find "${IN_SP}" -name "*.gjf" -print0 | xargs -0 -n 1 -P 4 bash -c 'run_sp_task "$@"' _