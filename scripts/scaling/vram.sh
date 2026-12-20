#!/bin/bash
# Largest use of every GCD's memory (MiB) on this node, until the file $1.stop exists.
m=(); while [ ! -e $1.stop ]; do n=0; for f in /sys/class/drm/card*/device/mem_info_vram_used; do v=$(<$f); [ $v -gt ${m[n]:-0} ] && m[n]=$v; n=$((n+1)); done; sleep 0.05; done
for v in "${m[@]}"; do echo $((v/1048576)); done | sort -n | tr '\n' ' ' > $1.max
echo "total $(($(cat $(ls -d /sys/class/drm/card*/device/mem_info_vram_total | head -1))/1048576))" >> $1.max
