#!/bin/bash

# Define the total number of jobs and the chunk size
TOTAL_JOBS=$(( $(wc -l < scenarios.csv) - 1 ))
CHUNK_SIZE=150

# Calculate the number of submissions needed
NUM_CHUNKS=$(( (TOTAL_JOBS + CHUNK_SIZE - 1) / CHUNK_SIZE ))

echo "Submitting $TOTAL_JOBS jobs in $NUM_CHUNKS chunks of up to $CHUNK_SIZE jobs..."

# Loop through and submit each chunk
for i in $(seq 0 $((NUM_CHUNKS - 1))); do
    START=$(( i * CHUNK_SIZE + 1 ))
    END=$(( (i + 1) * CHUNK_SIZE ))
    if [ "$END" -gt "$TOTAL_JOBS" ]; then
        END="$TOTAL_JOBS"
    fi

    echo "Submitting job array for range: $START-$END"
    sbatch --array="$START-$END" simulation.slurm
done

echo "All job chunks have been submitted."