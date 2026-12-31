#!/bin/bash

# Digi and reco of one saved v3.3 sim file (0.5-50 GeV) with the 2D calibration on
# and the calibrated energy used for E/p in the electron ID. Calorimeter hits are kept.
# Usage: calibReco.sh PARTICLE JOB_NUM     (PARTICLE is electronGun or pionGun)

PARTICLE=$1
JOB_NUM=$2
NEVENTS=100

# Same digi seeds as the uncalibrated samples
if [ "${PARTICLE}" = "electronGun" ]; then
    SEED=$((2000 + JOB_NUM))
else
    SEED=$((1010000 + JOB_NUM))
fi

SIM_FILE=${PARTICLE}_0_50_sim_${JOB_NUM}.edm4hep.root
DIGI_FILE=${PARTICLE}_0_50_digi_${JOB_NUM}.edm4hep.root
RECO_FILE=${PARTICLE}_0_50_calib_reco_${JOB_NUM}.edm4hep.root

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

echo "Job ${JOB_NUM}: ${NEVENTS} ${PARTICLE} events, seed ${SEED}, on $(hostname)"

source /opt/setup_mucoll.sh
tar -xzf mucoll-benchmarks.tar.gz || stop "could not unpack mucoll-benchmarks.tar.gz"
source mucoll-benchmarks/setup_config.sh mucoll-benchmarks MAIA_v0 || stop "MAIA_v0 setup failed"

# Put in the updated flat factors and the electron ID setting
CONFIG=${MUCOLL_CONFIG}/${MUCOLL_CONFIG_NAME}
cp pandora_calibration.py ${CONFIG}/Common/ || stop "could not copy pandora_calibration.py"
cp PandoraSettingsElectronID.xml ${CONFIG}/PandoraSettings/ || stop "could not copy the Pandora settings"

check_file ${SIM_FILE}

echo "=== DIGI $(date)"
k4run ${CONFIG}/digi_steer.py \
    -n ${NEVENTS} \
    --RandSeed ${SEED} \
    --inputFiles ${SIM_FILE} \
    --outputFile ${DIGI_FILE} || stop "digi failed"
check_file ${DIGI_FILE}

echo "=== RECO $(date)"
k4run ${CONFIG}/reco_steer.py \
    -n ${NEVENTS} \
    --inputFiles ${DIGI_FILE} \
    --outputFile ${RECO_FILE} \
    --pandoraSettings PandoraSettingsElectronID.xml \
    --pandoraCalibration "$(pwd)/ecal_theta_energy_calib.json,$(pwd)/hadronic_theta_energy_calib.json" || stop "reco failed"
check_file ${RECO_FILE}

echo "=== DONE $(date)"
ls -lh *.edm4hep.root
