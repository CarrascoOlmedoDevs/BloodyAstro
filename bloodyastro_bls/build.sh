#!/bin/bash
set -euo pipefail
export BLOOD_CALLS=off BLOOD_TOOLCHAIN=local BLOOD_OFFLINE=1
cd kernel
blood check
blood build kernel.bls_power --opt 3 --target wasm32-unknown-unknown --emit cdylib -o ../bls.wasm
