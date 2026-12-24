#!/bin/bash

JOB_NUM=$1
INPUT_FILE=$2
OUTPUT_FILE=$3
TYPE_EVENT=$4
PHOTON_EM_PAYLOAD=$5
HADRONIC_PAYLOAD=$6

source /opt/setup_mucoll.sh

# Only load custom Pandora libs if they were transferred (payload runs)
if [ -d "$(pwd)/DDMarlinPandora_lib" ]; then
    export LD_LIBRARY_PATH="$(pwd)/LCContent_lib:$(pwd)/DDMarlinPandora_lib:${LD_LIBRARY_PATH}"
    export MARLIN_DLL="$(pwd)/DDMarlinPandora_lib/libDDMarlinPandora.so:${MARLIN_DLL}"
fi

mkdir -p SteeringMacros
mv PandoraSettings SteeringMacros/

echo "Job ${JOB_NUM}: running reco"
echo "Input:  ${INPUT_FILE}"
echo "Output: ${OUTPUT_FILE}"
echo "TypeEvent: ${TYPE_EVENT}"
echo "PhotonEMPayload: ${PHOTON_EM_PAYLOAD}"
echo "HadronicPayload: ${HADRONIC_PAYLOAD}"
echo "Code dir: $(pwd)"

PAYLOAD_ARGS=""
if [ -n "${PHOTON_EM_PAYLOAD}" ]; then
    PAYLOAD_ARGS="${PAYLOAD_ARGS} --photonEMCalibPayload ${PHOTON_EM_PAYLOAD}"
fi
if [ -n "${HADRONIC_PAYLOAD}" ]; then
    PAYLOAD_ARGS="${PAYLOAD_ARGS} --hadronicCalibPayload ${HADRONIC_PAYLOAD}"
fi

k4run steer_reco.py \
    --inputFile ${INPUT_FILE} \
    --outputFile ${OUTPUT_FILE} \
    --TypeEvent ${TYPE_EVENT} \
    --InFileName ${JOB_NUM} \
    --code $(pwd) \
    ${PAYLOAD_ARGS}
