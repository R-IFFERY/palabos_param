#!/bin/bash

type=Release

cpu=AMD
#cpu=Intel
AOCC_PATH="/opt/AMD/aocc-compiler"
AOCL_AOCC_PATH="/opt/AMD/aocl/aocl-linux-aocc/aocc"
AOCL_GCC_PATH="/opt/AMD/aocl/aocl-linux-gcc/gcc"

mkdir -p Build
pushd Build

if [[ ! -f Makefile || $1 == "rebuild" ]]; then
    if [ $cpu == 'AMD' ];then
        echo "Generate program for AMD CPU."
        source $AOCC_PATH/setenv_AOCC.sh
        source $AOCL_AOCC_PATH/amd-libs.cfg

        CC=clang CXX=clang++ cmake -DCMAKE_BUILD_TYPE=$type \
            -DCPU_VENDOR=AMD -DAOCL_AOCC_PATH=$AOCL_AOCC_PATH -DAOCL_GCC_PATH=$AOCL_GCC_PATH ..
    elif [ $cpu == 'Intel' ];then
        echo "Generate program for Intel CPU."
        CC=icc CXX=icpc cmake -DCMAKE_BUILD_TYPE=$type -DCPU_VENDOR=Intel ..
    else
        echo "Wrong CPU name"
        exit 1
    fi
fi

make -j32

popd
