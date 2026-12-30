#!/bin/bash
# Copyright 2026 Equinor
#
# This file is part of the Open Porous Media project (OPM).
#
# OPM is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# OPM is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with OPM.  If not, see <http://www.gnu.org/licenses/>.

# CTest wrapper for the reservoir coupling test that starts the master from a
# working directory other than the master deck's directory.
#
# The master deck (master/RC_MASTER.DATA) names its slave's deck directory
# relative to the master deck's directory (SLAVES item 4 = '../slave'). The
# master is started from the case directory, so the relative slave directory
# only resolves if the master resolves it against its deck's directory and
# not against the working directory. The run must complete (exit code 0) and
# the slave must have produced its output.
#
# Usage: run_ctest.sh <flow_binary> <mpi_launcher>
# Run from the case directory (the parent of master/ and slave/).

set -u

FLOW_BINARY="${1:?Usage: $0 <flow_binary> <mpi_launcher>}"
MPI_LAUNCHER="${2:?Usage: $0 <flow_binary> <mpi_launcher>}"

OUTPUT_DIR=output

echo "Flow binary:  $FLOW_BINARY"
echo "MPI launcher: $MPI_LAUNCHER"
echo "Working dir:  $(pwd)"
echo ""

rm -rf "$OUTPUT_DIR"

# Run with a timeout as a safety net in case the master hangs waiting for a
# slave that could not start.
timeout 30 \
    "$MPI_LAUNCHER" -np 1 "$FLOW_BINARY" \
    master/RC_MASTER.DATA \
    --output-dir="$OUTPUT_DIR" \
    2>&1 | tee master_output.txt

EXIT_CODE=${PIPESTATUS[0]}

if [ $EXIT_CODE -ne 0 ]; then
    echo "FAIL: Master exited with code $EXIT_CODE when started from outside the master deck directory"
    for log in RES-1.*.log; do
        [ -f "$log" ] && { echo "--- $log ---"; cat "$log"; }
    done
    exit 1
fi

# The slave receives the same --output-dir as the master, so its print file
# ends up next to the master's.
if [ ! -f "$OUTPUT_DIR/RC_SLAVE.PRT" ]; then
    echo "FAIL: Master completed, but the slave's output $OUTPUT_DIR/RC_SLAVE.PRT is missing"
    exit 1
fi

echo "PASS: Coupled run completed when started from outside the master deck directory"
exit 0
