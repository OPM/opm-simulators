#!/bin/bash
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

# Regression test for the EFF_TCPU summary vector in a standalone run.
#
# The deck is copied with TCPU and EFF_TCPU added to its SUMMARY section and
# run with two threads per process. A standalone run never waits for other
# models, so EFF_TCPU must equal TCPU at every reporting point. In particular
# it must not exceed TCPU, which it did when it was measured as the process
# CPU time of all threads.

if test $# -eq 0
then
  echo -e "Usage:\t$0 <options>"
  echo -e "\tMandatory options:"
  echo -e "\t\t -i <path>     Path to read deck from"
  echo -e "\t\t -r <path>     Path to store results in"
  echo -e "\t\t -f <filename> Deck file name (without .DATA)"
  echo -e "\t\t -e <filename> Simulator binary to use"
  echo -e "\t\t -s <filename> opm-common 'summary' binary to use"
  exit 1
fi

OPTIND=1
while getopts "i:r:f:e:s:" OPT
do
  case "${OPT}" in
    i) INPUT_DATA_PATH=${OPTARG} ;;
    r) RESULT_PATH=${OPTARG} ;;
    f) FILENAME=${OPTARG} ;;
    e) EXE_NAME=${OPTARG} ;;
    s) SUMMARY_EXE=${OPTARG} ;;
  esac
done

rm -rf "${RESULT_PATH}"
mkdir -p "${RESULT_PATH}"

CASE=EFF_TCPU_${FILENAME}
sed '0,/^SUMMARY/s//SUMMARY\nTCPU\nEFF_TCPU/' \
  "${INPUT_DATA_PATH}/${FILENAME}.DATA" > "${RESULT_PATH}/${CASE}.DATA"
grep -q "^EFF_TCPU" "${RESULT_PATH}/${CASE}.DATA" \
  || { echo "No SUMMARY section in ${FILENAME}.DATA"; exit 1; }

"${EXE_NAME}" --output-dir="${RESULT_PATH}" --enable-vtk-output=false \
  --threads-per-process=2 "${RESULT_PATH}/${CASE}.DATA" > "${RESULT_PATH}/${CASE}.out" 2>&1
test $? -eq 0 || { cat "${RESULT_PATH}/${CASE}.out"; exit 1; }

SMSPEC=$(find "${RESULT_PATH}" -maxdepth 1 -iname "${CASE}.SMSPEC" | head -n 1)
test -n "${SMSPEC}" || { echo "No SMSPEC file for ${CASE} in ${RESULT_PATH}"; exit 1; }

"${SUMMARY_EXE}" -n "${SMSPEC}" TCPU EFF_TCPU > "${RESULT_PATH}/tcpu_eff_cpu.txt"
test $? -eq 0 || { cat "${RESULT_PATH}/tcpu_eff_cpu.txt"; exit 1; }

awk '{
       n++
       tcpu = $1 + 0; eff = $2 + 0
       if (eff < 0)                                 { print "step " n ": EFF_TCPU " eff " < 0"; bad = 1 }
       if (eff > tcpu)                              { print "step " n ": EFF_TCPU " eff " > TCPU " tcpu; bad = 1 }
       if (eff - tcpu > 1e-6*tcpu || tcpu - eff > 1e-6*tcpu) {
                                                      print "step " n ": EFF_TCPU " eff " != TCPU " tcpu; bad = 1 }
       if (n > 1 && eff < prev)                     { print "step " n ": EFF_TCPU decreased"; bad = 1 }
       prev = eff
     }
     END {
       if (n < 2) { print "Expected several reporting points, got " n; exit 1 }
       print n " reporting points checked"
       exit bad
     }' "${RESULT_PATH}/tcpu_eff_cpu.txt"
