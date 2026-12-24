#!/usr/bin/env bash
#PBS -N degali_native_ref
#PBS -l select=1:ncpus=4:mpiprocs=1
#PBS -l walltime=00:20:00
#PBS -j oe
set -euo pipefail

# Invoke from a pre-existing Linux repository checkout.  This script submits
# nothing itself and creates a new timestamped scratch result folder.
REPO="${DEGALI_SOURCE_REPO:?Set DEGALI_SOURCE_REPO to the Linux repository checkout}"
PY="${NURION_PYTHON:?Set NURION_PYTHON, e.g. /scratch/.../env/bin/python}"
"$REPO/candidates/time_local_observer_20261025/v40_local_packet_native_pss/nurion_native_reference_runner.sh" --pytest
