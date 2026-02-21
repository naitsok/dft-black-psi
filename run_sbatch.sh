#!/bin/bash

TARGET_DIRS1=("si2.na0.q0" "si8.na0.q0" "si8.na1.int.tetra.q0" "si7.na1.sub.q0" "si16.na0.q0" "si16.na1.int.tetra.q0" "si15.na1.sub.q0" "si54.na0.q0" "si54.na1.int.tetra.q0" "si53.na1.sub.q0" "si64.na0.q0" "si64.na1.int.tetra.q0" "si63.na1.sub.q0")
TARGET_DIRS2=( "si128.na0.q0" "si128.na1.int.tetra.q0" "si127.na1.sub.q0" "si216.na0.q0" "si216.na1.int.tetra.q0" "si215.na1.sub.q0" "si512.na0.q0" "si512.na1.int.tetra.q0" "si511.na1.sub.q0")

TARGET_DIRS3=("si8.k1.int.tetra.q0" "si7.k1.sub.q0" "si16.k1.int.tetra.q0" "si15.k1.sub.q0" "si54.k1.int.tetra.q0" "si53.k1.sub.q0" "si64.k1.int.tetra.q0" "si63.k1.sub.q0")
TARGET_DIRS4=( "si128.k1.int.tetra.q0" "si127.k1.sub.q0" "si216.k1.int.tetra.q0" "si215.k1.sub.q0" "si512.k1.int.tetra.q0" "si511.k1.sub.q0")

FILE_TO_SBATCH="pw_scf.k*.sh"

for dir in "${TARGET_DIRS1[@]}"; do
    target_dir="/scratch/project_2016203/$dir/qe-core"
    if [ -d "$target_dir" ]; then
        cd $target_dir
        # target_path="$target_dir/$FILE_TO_SBATCH"
        # echo "Sbatching $target_path..."
        sbatch $FILE_TO_SBATCH
    else
        echo "Directory $target_dir does not exist"
    fi
done

echo "Done."
