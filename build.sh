#!/bin/bash
set -euo pipefail
export BLOOD_CALLS=off BLOOD_TOOLCHAIN=local BLOOD_OFFLINE=1
cd kernel
blood --version
blood check
blood build kernel.transit_depth --opt 3 --emit cdylib --emit-header ../kernel.h -o ../libkernel.so
blood build kernel.transit_depth --opt 3 --target wasm32-unknown-unknown --emit cdylib -o ../kernel.wasm
