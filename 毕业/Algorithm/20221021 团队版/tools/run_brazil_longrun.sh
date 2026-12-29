#!/bin/bash
# 巴西劈裂正式长跑启动器（含温和看门狗）
#
# 背景（2026-10-07 实测）：
#   - 求解器（9-18 版与 10-02 版均如此）会周期性派生一个拿不到文件名的子 FemDem 进程，
#     它不写任何输出、也不自己退出。
#   - 早先的"激进看门狗"（只保留最早 1 个、其余全杀）会制造孤儿进程，且求解器随后
#     以 EXITCODE=1 退出，怀疑是父进程等待被强杀的子进程失败所致。
#   - 实测不带清理时速率 21 s/千步，带 1 个空转进程 24.5 s/千步（仅 +17%），
#     所以不必见一个杀一个，只需防止无限累积。
#
# 策略：温和看门狗 —— 仅当 FemDem 进程数 >= MAXKEEP+2 时才清理，保留最早的 MAXKEEP 个。
# 看门狗与求解器放在同一个后台任务里，避免被任务管理器单独回收。
#
# 用法: bash tools/run_brazil_longrun.sh

cd "$(dirname "$0")/../2026-10-02-FemDem-三维FEM-DEM" || exit 1
SOLVER="../团队版-2026-09-18/团队版-2026-09-18/FemDem.exe"
CASE="brazil_lat_s11.inp"
LOG="_lat_s11_old_run3.log"
MAXKEEP=2
LIMIT=$((MAXKEEP + 2))

echo "[$(date +%F' '%T)] 启动: $SOLVER $CASE (看门狗上限 ${LIMIT}，保留 ${MAXKEEP})" >> _stray_watch.log

(
  while true; do
    MAP=$(ps -W | grep -i "femdem" | grep -v "grep" | awk '{print $4, $7}' | sort -k2,2)
    NP=$(printf '%s\n' "$MAP" | grep -c "[0-9]")
    if [ "$NP" -ge "$LIMIT" ]; then
      printf '%s\n' "$MAP" | tail -n +$((MAXKEEP + 1)) | while read -r pid st; do
        taskkill //PID "$pid" //F >/dev/null 2>&1
        echo "[$(date +%F' '%T)] 进程数 $NP >= $LIMIT，清理 PID=$pid (started $st)" >> _stray_watch.log
      done
    fi
    sleep 30
  done
) &
DOGPID=$!

"$SOLVER" "$CASE" < /dev/null > "$LOG" 2>&1
EC=$?

kill $DOGPID 2>/dev/null
echo "EXITCODE=$EC" >> "$LOG"
echo "[$(date +%F' '%T)] 求解器结束 EXITCODE=$EC" >> _stray_watch.log
