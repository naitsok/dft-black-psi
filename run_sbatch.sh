#!/bin/bash

TARGET_DIRS1=("si2.na0.q0" "si8.na0.q0" "si8.na1.int.tetra.q0" "si7.na1.sub.q0" "si16.na0.q0" "si16.na1.int.tetra.q0" "si15.na1.sub.q0" "si54.na0.q0" "si54.na1.int.tetra.q0" "si53.na1.sub.q0" "si64.na0.q0" "si64.na1.int.tetra.q0" "si63.na1.sub.q0")
TARGET_DIRS2=( "si128.na0.q0" "si128.na1.int.tetra.q0" "si127.na1.sub.q0" "si216.na0.q0" "si216.na1.int.tetra.q0" "si215.na1.sub.q0" "si512.na0.q0" "si512.na1.int.tetra.q0" "si511.na1.sub.q0")

FILE_TO_SBATCH="pw_scf.k*.sh"

for dir in "${TARGET_DIRS1[@]"; do
    if [ -d "$dir" ]; then
        target_path="/scratch/project_2016203/$dir/qe-dos/$FILE_TO_SBATCH"
        
        if [ -f "$target_path" ]; then
            echo "Sbatching $target_path..."
            sbatch $target_path
        else
            echo "$FILE_TO_SBATCH not found in $dir"
        fi
    else
        echo "Directory $dir does not exist"
    fi
done

echo "Done."