#!/bin/bash

# Check the setup of compositional GASWAT runs through Flow using small decks.
set -euo pipefail

while getopts "e:i:r:" OPT; do
  case "${OPT}" in
    e) SIMULATOR=${OPTARG} ;;
    i) INPUT_DATA_PATH=${OPTARG} ;;
    r) RESULT_PATH=${OPTARG} ;;
    *) exit 1 ;;
  esac
done

if [[ -z ${SIMULATOR:-} || -z ${INPUT_DATA_PATH:-} || -z ${RESULT_PATH:-} ]]; then
  echo "Usage: $0 -e simulator -i input-directory -r results" >&2
  exit 1
fi

# Run a deck to completion, and require a message in its log if one is given.
expect_success()
{
  local name=$1 expected=${2:-}
  local case_path="${RESULT_PATH}/${name}"
  mkdir -p "${case_path}"
  if ! "${SIMULATOR}" "${INPUT_DATA_PATH}/${name}.DATA" --output-dir="${case_path}" \
      < /dev/null > "${case_path}/flow.log" 2>&1; then
    cat "${case_path}/flow.log"
    echo "${name}: the run failed" >&2
    return 1
  fi
  if [[ -n ${expected} ]] && ! grep -Fq "${expected}" "${case_path}/flow.log"; then
    cat "${case_path}/flow.log"
    echo "${name}: missing '${expected}'" >&2
    return 1
  fi
}

# Require that the log of a deck that has run holds no such message.
expect_no_message()
{
  local name=$1 unexpected=$2
  local case_path="${RESULT_PATH}/${name}"
  if grep -Fq "${unexpected}" "${case_path}/flow.log"; then
    cat "${case_path}/flow.log"
    echo "${name}: unexpected '${unexpected}'" >&2
    return 1
  fi
}

expect_failure()
{
  local name=$1 expected=$2
  local case_path="${RESULT_PATH}/${name}"
  mkdir -p "${case_path}"
  if "${SIMULATOR}" "${INPUT_DATA_PATH}/${name}.DATA" --output-dir="${case_path}" \
      < /dev/null > "${case_path}/flow.log" 2>&1; then
    echo "${name}: unsupported input was accepted" >&2
    return 1
  fi
  if ! grep -Fq "${expected}" "${case_path}/flow.log"; then
    cat "${case_path}/flow.log"
    echo "${name}: expected input validation error" >&2
    return 1
  fi
}

# The deck runs on the simulator without a water phase, with the aqueous
# phase as the liquid phase of the equation of state, initialized from the
# total composition and SGAS.
expect_success COMP_GASWAT_SETUP \
  'GASWAT: the liquid phase of the equation of state is the aqueous phase, with component H2O as water and a salinity of 1 mol/kg'

# GASWAT is supported, and water, being a component of the equation of state,
# needs no water properties.
expect_no_message COMP_GASWAT_SETUP 'GASWAT: keyword not supported'
expect_no_message COMP_GASWAT_SETUP 'PVTW is not specified'
expect_no_message COMP_GASWAT_SETUP 'DENSITY is not specified'

# Initialized from the compositions of the aqueous phase and the gas, and SWAT.
expect_success COMP_GASWAT_EXPLICIT_AMF

# Equilibrated with the brine at the gas-water contact.
expect_success COMP_GASWAT_EQUIL \
  'Equilibration region 1: two phases, liquid composition specified (EQUIL item 10 is 3). The saturation pressure at the gas-water contact'
expect_failure COMP_GASWAT_XMF_AMF 'XMF and AMF both give the composition of the aqueous phase'

expect_failure COMP_GASWAT_AQUIFER 'Aquifers are not supported with GASWAT'
expect_failure COMP_GASWAT_HYSTERESIS 'Hysteresis is not supported with GASWAT'
