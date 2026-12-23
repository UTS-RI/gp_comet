#!/usr/bin/env bash
# Builds docker/check_cost.cpp against the original code and against docker/speedup.patch and compares the numbers.
set -euo pipefail
WORK="$(mktemp -d)"
for v in gp_comet_paper gp_comet_fast; do mkdir $WORK/$v; cat > $WORK/$v/CMakeLists.txt <<X
cmake_minimum_required(VERSION 3.10)
project(gp_comet)
set(CMAKE_BUILD_TYPE Release)
add_subdirectory(/opt/$v/external_library ext)
add_subdirectory(/opt/$v/library lib)
add_executable(check_cost /opt/docker/check_cost.cpp)
set_target_properties(check_cost PROPERTIES CXX_STANDARD 17)
target_link_libraries(check_cost celib)
X
sed -i '3a include_directories(/opt/'$v'/external_library)' $WORK/$v/CMakeLists.txt
cmake -S $WORK/$v -B $WORK/$v/b > $WORK/$v/c.log 2>&1 || tail -5 $WORK/$v/c.log; make -C $WORK/$v/b -j2 check_cost > $WORK/$v/m.log 2>&1 || grep -m5 error $WORK/$v/m.log; find $WORK/$v/b -name check_cost -type f -exec {} \; > $WORK/$v.txt; wc -l $WORK/$v.txt; done
python3 /opt/docker/compare_cost.py "$WORK/gp_comet_paper.txt" "$WORK/gp_comet_fast.txt"
