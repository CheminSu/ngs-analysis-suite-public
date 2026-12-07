#!/usr/bin/env bash
###############################################################################
# VEP Pipeline Monitor
# Real-time monitoring of VEP annotation jobs
#
# Usage:
#   ./monitor_vep.sh <job_id> [output_file]
#
# Options:
#   job_id      Process ID or SLURM job ID
#   output_file Output file to monitor (optional)
###############################################################################

set -Eeuo pipefail

JOB_ID="$1"
OUTPUT_FILE="${2:-}"

if [ -z "$JOB_ID" ]; then
    echo "Usage: $0 <job_id> [output_file]"
    exit 1
fi

# Check if it's a SLURM job ID
if [[ "$JOB_ID" =~ ^[0-9]+$ ]] && command -v squeue &> /dev/null; then
    monitor_slurm_job() {
        local job_id="$1"
        
        echo "Monitoring SLURM job: $job_id"
        echo "Press Ctrl+C to stop"
        echo ""
        
        while true; do
            local status=$(squeue -j "$job_id" -h -o "%T" 2>/dev/null)
            
            if [ -z "$status" ]; then
                echo "$(date '+%Y-%m-%d %H:%M:%S') | Job $job_id completed"
                
                # Show final statistics
                if [ -n "$OUTPUT_FILE" ] && [ -f "${OUTPUT_FILE}.${job_id}.out" ]; then
                    echo ""
                    echo "=== Final Statistics ==="
                    tail -20 "${OUTPUT_FILE}.${job_id}.out"
                fi
                break
            fi
            
            # Get job details
            local details=$(squeue -j "$job_id" -h -o "%T %M %l %C %m" 2>/dev/null)
            
            echo "$(date '+%Y-%m-%d %H:%M:%S') | Status: $status | $details"
            
            # Show output file size if specified
            if [ -n "$OUTPUT_FILE" ]; then
                if [ -f "${OUTPUT_FILE}.${job_id}.out" ]; then
                    local file_size=$(stat -f%z "${OUTPUT_FILE}.${job_id}.out" 2>/dev/null || stat -c%s "${OUTPUT_FILE}.${job_id}.out" 2>/dev/null)
                    echo "  Output file size: $file_size bytes"
                fi
            fi
            
            sleep 10
        done
    }
    
    monitor_slurm_job "$JOB_ID"
else
    # Monitor local process
    monitor_local_job() {
        local pid="$1"
        local output_file="$2"
        
        echo "Monitoring process: $pid"
        echo "Press Ctrl+C to stop"
        echo ""
        
        while true; do
            if ps -p "$pid" > /dev/null 2>&1; then
                # Get resource usage
                local stats=$(ps -p "$pid" -o pid,%cpu,%mem,rss,vsz,etime= 2>/dev/null | tail -1)
                
                # Get output file size
                local file_size=0
                if [ -n "$output_file" ] && [ -f "$output_file" ]; then
                    file_size=$(stat -f%z "$output_file" 2>/dev/null || stat -c%s "$output_file" 2>/dev/null)
                fi
                
                # Display status
                echo "$(date '+%Y-%m-%d %H:%M:%S') | PID: $pid | $stats | Output: ${file_size} bytes"
                
                sleep 5
            else
                echo "$(date '+%Y-%m-%d %H:%M:%S') | Process $pid completed"
                break
            fi
        done
    }
    
    monitor_local_job "$JOB_ID" "$OUTPUT_FILE"
fi




























