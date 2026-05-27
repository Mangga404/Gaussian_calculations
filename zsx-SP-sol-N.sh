#!/bin/bash
#SBATCH -p master
#SBATCH -N 1
#SBATCH -n 112

# 环境配置
export g16root=/opt/share/software/gaussian
source /opt/share/software/gaussian/g16/bsd/g16.profile
export GAUSS_MEMDEF=100GB

# 路径定义（请根据实际情况修改）
BASE_DIR=/media/c427/DATA1/node3/xzs-node3
IN_SP=${BASE_DIR}/sp_input_sol_N
OUT_SP=${BASE_DIR}/sp_out_sol_N
SCR_BASE=${BASE_DIR}/xzs-tmp

mkdir -p "${OUT_SP}" "${SCR_BASE}"

run_sp_task() {
    gjf_file=$1
    name=$(basename "${gjf_file}" .gjf)
    out_file="${OUT_SP}/${name}.out"
    
    # 1. 检查是否已经算完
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
    g16 < "${gjf_file}" > "${out_file}" 2>&1

    # 4. 清理
    rm -rf "${task_scr}"
    
    # 5. 检查结果 (SCF不收敛补救)
    if grep -q "Convergence failure" "${out_file}"; then
         echo ">>> [Warning] ${name} SCF failed. You may need SCF=XQC."
    fi
}

export -f run_sp_task
export g16root OUT_SP SCR_BASE

# 使用 xargs 并行处理，-P 4 表示同时跑4个任务
find "${IN_SP}" -name "*.gjf" -print0 | xargs -0 -n 1 -P 4 bash -c 'run_sp_task "$@"' _