#!/bin/bash
# Emergency termination script for MulBos runner
echo "Terminating Python orchestrator and active worker processes..."

if [ -f "/home/cuonglevan/mulbos/my_working/WZ/mulbos_pids.txt" ]; then
    while IFS= read -r pid; do
        if [ -n "$pid" ] && kill -0 "$pid" 2>/dev/null; then
            echo "Killing tracked process PID: $pid"
            kill -15 "$pid" 2>/dev/null
        fi
    done < "/home/cuonglevan/mulbos/my_working/WZ/mulbos_pids.txt"
fi

# Fallback cleanup targeting matching binary signatures
echo "Sending SIGTERM to all running mulbos processes..."
killall -15 mulbos 2>/dev/null
sleep 2

# Force kill residual instances
killall -9 mulbos 2>/dev/null

echo "All matching MulBos processes terminated."
