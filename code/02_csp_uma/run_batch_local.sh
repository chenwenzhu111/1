#!/bin/bash
# =====================================================================
# Clari 本地批量 CSP 采样 + UMA 能量排序 + top-k CIF 导出
#
# 直接使用 Clari 源代码运行（python -m clari.inference.*），本地执行。
# 三阶段（与单分子 clari-run 流程一致）：
#   1) clari.inference.core  —— 晶体结构采样
#   2) clari.inference.rank  —— FairChem UMA 单点能量排序
#   3) clari.inference.export —— 按能量排名导出 top-k CIF
#
# 用法（先设置环境变量，再启动）：
#   export CLARI_HOME=/path/to/clari          # Clari 源码根目录
#   export PYTHON=/path/to/python             # 已安装 clari 的 Python 解释器
#   export CKPT=/path/to/clari-huge.ckpt      # Clari 检查点（本仓库不含，需自备）
#   export ROOT=/path/to/workdir              # 批量工作根目录
#   nohup bash run_batch_local.sh > master.log 2>&1 &
#
# 输入：$ROOT/<母核简称>/smiles.txt，每行 "编号<TAB>SMILES"
#       （由 code/01_library/prepare_batch.py 生成，本仓库自带 2700 分子，见 data/01_library/index_2700.csv）
# 输出：$ROOT/<母核>/<编号>/ 下 rankings.csv、energies.csv、cifs/、cifs_top20/
# 断点续跑：已存在 rankings.csv 的分子自动跳过，可随时中断重启。
# =====================================================================
: "${CLARI_HOME:?请设置 CLARI_HOME 为 Clari 源码根目录}"
: "${PYTHON:=python}"
: "${CKPT:?请设置 CKPT 为 clari 检查点(clari-huge.ckpt)路径}"
: "${ROOT:?请设置 ROOT 为批量工作根目录}"

P=${P:-4}            # 并行度（按 GPU 显存调整，生产时 6）
SAMPLES=${SAMPLES:-50}
COPIES=${COPIES:-4}
NSTEPS=${NSTEPS:-20}
TOPK=${TOPK:-20}
BATCH=${BATCH:-8}    # 显存受限时的推理 batch-size

mkdir -p "$ROOT/logs"
: > "$ROOT/logs/failures.txt"
: > "$ROOT/logs/progress.txt"

run_one() {
  core="$1"; idx="$2"; smi="$3"
  OUT="$ROOT/$core/$idx"
  if [ -f "$OUT/rankings.csv" ]; then
    echo "SKIP $core $idx" >> "$ROOT/logs/progress.txt"
    return 0
  fi
  mkdir -p "$OUT"
  cd "$CLARI_HOME"
  # ---- 阶段 1：晶体结构采样 ----
  ok=0; rc=1
  for attempt in 1 2 3; do
    "$PYTHON" -m clari.inference.core --smiles "$smi" --samples "$SAMPLES" \
        --copies "$COPIES" --n-steps "$NSTEPS" --batch-size "$BATCH" --overwrite \
        --model "$CKPT" --output-dir "$OUT" \
        > "$ROOT/logs/${core}_${idx}.log" 2>&1
    rc=$?
    if [ $rc -eq 0 ]; then ok=1; break; fi
    if grep -qiE "out of memory|cublas|cusolver|cuda error" "$ROOT/logs/${core}_${idx}.log"; then
      sleep $((RANDOM % 90 + 60))
      continue
    fi
    break
  done
  if [ $ok -ne 1 ]; then
    echo "FAIL $core $idx core rc=$rc" >> "$ROOT/logs/failures.txt"
    return 1
  fi
  # ---- 阶段 2：UMA 能量排序 ----
  ok=0; rc=1
  for attempt in 1 2 3; do
    "$PYTHON" -m clari.inference.rank "$OUT" --batch-size 32 --overwrite \
        >> "$ROOT/logs/${core}_${idx}.log" 2>&1
    rc=$?
    if [ $rc -eq 0 ]; then ok=1; break; fi
    if grep -qiE "out of memory|cublas|cusolver|cuda error" "$ROOT/logs/${core}_${idx}.log"; then
      sleep $((RANDOM % 90 + 60))
      continue
    fi
    break
  done
  if [ $ok -ne 1 ]; then
    echo "FAIL $core $idx rank rc=$rc" >> "$ROOT/logs/failures.txt"
    return 1
  fi
  # ---- 阶段 3：导出能量前 TOPK 的 CIF ----
  ok=0; rc=1
  for attempt in 1 2 3; do
    "$PYTHON" -m clari.inference.export "$OUT" --top-k "$TOPK" \
        --output-dir "$OUT/cifs_top${TOPK}" --overwrite \
        >> "$ROOT/logs/${core}_${idx}.log" 2>&1
    rc=$?
    if [ $rc -eq 0 ]; then ok=1; break; fi
    if grep -qiE "out of memory|cublas|cusolver|cuda error" "$ROOT/logs/${core}_${idx}.log"; then
      sleep $((RANDOM % 60 + 30))
      continue
    fi
    break
  done
  if [ $ok -ne 1 ]; then
    echo "FAIL $core $idx export rc=$rc" >> "$ROOT/logs/failures.txt"
    return 1
  fi
  rm -f "$OUT/predictions.parquet" "$OUT/config.json"
  echo "OK $core $idx $(date +%H:%M:%S)" >> "$ROOT/logs/progress.txt"
}
export -f run_one
export ROOT CLARI_HOME PYTHON CKPT SAMPLES COPIES NSTEPS TOPK

# 自动发现含 smiles.txt 的母核目录
for file in "$ROOT"/*/smiles.txt; do
  [ -f "$file" ] || continue
  core=$(basename "$(dirname "$file")")
  cat "$file" | xargs -P "$P" -L 1 bash -c 'run_one "$@"' _ "$core"
done
echo "ALL_DONE $(date)" >> "$ROOT/logs/failures.txt"
