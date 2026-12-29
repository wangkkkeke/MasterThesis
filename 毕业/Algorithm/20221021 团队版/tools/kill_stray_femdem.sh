#!/bin/bash
# 看门狗：求解器（Build 2026-10-02）会周期性派生一个拿不到文件名的空转子进程，
# 它不写任何输出文件却吃满一个核，使主进程速率劣化 2~3 倍（20 -> 60 s/千步）。
# 本脚本保留"启动时间最早"的 FemDem（= 真正在算的主进程），杀掉其余所有 FemDem。
#
# 用法: bash tools/kill_stray_femdem.sh [检查间隔秒数] [最长运行秒数]
# 日志: 2026-10-02-FemDem-三维FEM-DEM/_stray_watch.log

INTERVAL=${1:-60}
MAXSEC=${2:-21600}          # 默认 6 小时
D="$(cd "$(dirname "$0")/.." && pwd)/2026-10-02-FemDem-三维FEM-DEM"
LOG="$D/_stray_watch.log"
T0=$(date +%s)

echo "[$(date +%F' '%T)] 看门狗启动: 间隔 ${INTERVAL}s, 最长 ${MAXSEC}s" >> "$LOG"

while true; do
  NOW=$(date +%s)
  if (( NOW - T0 > MAXSEC )); then
    echo "[$(date +%F' '%T)] 到达最长运行时间，看门狗退出" >> "$LOG"
    break
  fi

  # ps -W 字段: $4=PID, $7=启动时刻(HH:MM:SS)
  MAP=$(ps -W | grep -i "femdem" | grep -v "grep" | awk '{print $4, $7}' | sort -k2,2)
  NP=$(echo "$MAP" | grep -c "[0-9]")

  if [ "$NP" -gt 1 ]; then
    KEEP=$(echo "$MAP" | head -1 | awk '{print $1}')
    echo "[$(date +%F' '%T)] 发现 $NP 个 FemDem，保留最早 PID=$KEEP，清理其余:" >> "$LOG"
    echo "$MAP" | tail -n +2 | while read -r pid st; do
      taskkill //PID "$pid" //F >/dev/null 2>&1
      echo "    killed PID=$pid (started $st)" >> "$LOG"
    done
  fi

  # 主进程是否还活着
  if [ "$NP" -eq 0 ]; then
    echo "[$(date +%F' '%T)] !! 无 FemDem 进程存活 —— 算例已终止" >> "$LOG"
  fi

  sleep "$INTERVAL"
done
