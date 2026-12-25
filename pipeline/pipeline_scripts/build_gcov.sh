#!/bin/bash

set -e

echo "===== GCOV: INSTALL DEPENDENCIES ====="

# Обновляем список пакетов
apt-get update

# Устанавливаем необходимые инструменты и библиотеки
apt-get install -y \
    gcc \
    g++ \
    cmake \
    make \
    libeigen3-dev \
    libgtest-dev \
    gcovr

echo "===== GCOV: CHECK TOOLS ====="

gcc --version
g++ --version
cmake --version
gcov --version
gcovr --version

echo "===== GCOV: CONFIGURE ====="

cmake -S . -B build_gcov \
    -DCMAKE_BUILD_TYPE=Debug \
    -DFIXED_SOLVERS_BUILD_TESTS=ON \
    -DCMAKE_CXX_FLAGS="-w" \
    -DCMAKE_CXX_FLAGS_DEBUG="--coverage -O0 -g" \
    -DCMAKE_EXE_LINKER_FLAGS="--coverage"

echo "===== GCOV: BUILD ====="

cmake --build build_gcov --parallel 2

echo "===== GCOV: TESTS ====="

ctest --test-dir build_gcov --output-on-failure

echo "===== GCOV: REPORT ====="

gcovr -r . \
    --object-directory build_gcov \
    --filter 'fixed/' \
    --filter 'testing/' \
    --exclude '/usr/include/.*' \
    --txt \
    --print-summary \
    --html-details build_gcov/coverage.html
echo "===== GCOV: FINISHED ====="