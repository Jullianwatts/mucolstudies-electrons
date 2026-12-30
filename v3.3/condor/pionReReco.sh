#!/bin/bash

# Redoes digi and reco for one saved v3.3 calibration pion sim file: sim -> digi -> reco
# Usage: pionReReco.sh JOB_NUM SLICE NEVENTS SEED

JOB_NUM=$1
SLICE=$2
NEVENTS=$3
SEED=$4

SIM_FILE=pionGun_${SLICE}_sim_${JOB_NUM}.edm4hep.root
DIGI_FILE=pionGun_${SLICE}_digi_${JOB_NUM}.edm4hep.root
RECO_FILE=pionGun_${SLICE}_reco_${JOB_NUM}.edm4hep.root

# Clear the arguments so the setup scripts do not see them
set --

stop() {
    echo "ERROR: $1"
    exit 1
}

# Checks that a file opens and has the right number of events
check_file() {
    python3 -c "
import sys
from podio.root_io import Reader
n = len(Reader('$1').get('events'))
print('$1 has', n, 'events')
sys.exit(0 if n == $NEVENTS else 1)
" || stop "$1 is missing, broken or has the wrong number of events"
}

echo "Job ${JOB_NUM}: ${NEVENTS} pions, ${SLICE} GeV, seed ${SEED}, on $(hostname)"

source /opt/setup_mucoll.sh
tar -xzf mucoll-benchmarks.tar.gz || stop "could not unpack mucoll-benchmarks.tar.gz"
source mucoll-benchmarks/setup_config.sh mucoll-benchmarks MAIA_v0 || stop "MAIA_v0 setup failed"

check_file ${SIM_FILE}

echo "=== DIGI $(date)"
k4run ${MUCOLL_CONFIG}/${MUCOLL_CONFIG_NAME}/digi_steer.py \
    -n ${NEVENTS} \
    --RandSeed ${SEED} \
    --inputFiles ${SIM_FILE} \
    --outputFile ${DIGI_FILE} || stop "digi failed"
check_file ${DIGI_FILE}

# Uncalibrated reco with the flat hadronic factors for the v3.3 timing windows
# Only the truth, tracks, clusters and PFOs are saved, because the hits take too much space
echo "=== RECO $(date)"
k4run ${MUCOLL_CONFIG}/${MUCOLL_CONFIG_NAME}/reco_steer.py \
    -n ${NEVENTS} \
    --inputFiles ${DIGI_FILE} \
    --outputFile ${RECO_FILE} \
    --IOSvc.outputCommands "drop *" "keep EventHeader" "keep MCParticles" "keep *Tracks" "keep Pandora*" \
    --PandoraPFANew.ECalToEMGeVCalibration 1.02373335516 \
    --PandoraPFANew.ECalToHadGeVCalibrationBarrel 1.371 \
    --PandoraPFANew.ECalToHadGeVCalibrationEndCap 1.371 \
    --PandoraPFANew.HCalToHadGeVCalibration 0.902 \
    --PandoraPFANew.MaxClusterEnergyToApplySoftComp 0 || stop "reco failed"
check_file ${RECO_FILE}

echo "=== DONE $(date)"
ls -lh *.edm4hep.root
