#!/bin/bash

# Makes one batch of v3.3 electrons: gen -> sim -> digi -> reco
# Usage: electronGun_0_50.sh JOB_NUM NEVENTS

JOB_NUM=$1
NEVENTS=$2

# Every job gets its own seed, so no two jobs make the same electrons
SEED=$((2000 + JOB_NUM))

GEN_FILE=electronGun_0_50_gen_${JOB_NUM}.edm4hep.root
SIM_FILE=electronGun_0_50_sim_${JOB_NUM}.edm4hep.root
DIGI_FILE=electronGun_0_50_digi_${JOB_NUM}.edm4hep.root
RECO_FILE=electronGun_0_50_reco_${JOB_NUM}.edm4hep.root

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

echo "Job ${JOB_NUM}: ${NEVENTS} events, seed ${SEED}, on $(hostname)"

source /opt/setup_mucoll.sh
tar -xzf mucoll-benchmarks.tar.gz || stop "could not unpack mucoll-benchmarks.tar.gz"
source mucoll-benchmarks/setup_config.sh mucoll-benchmarks MAIA_v0 || stop "MAIA_v0 setup failed"

echo "=== GEN $(date)"
python3 mucoll-benchmarks/generation/pgun/pgun_edm4hep.py \
    -o -e ${NEVENTS} -p 1 --pdg 11 --p 0.5 50 --theta 10 170 --phi 0 360 \
    -s ${SEED} -- ${GEN_FILE} || stop "gen failed"

echo "=== SIM $(date)"
ddsim --steeringFile mucoll-benchmarks/simulation/steer_baseline.py \
    --compactFile ${MUCOLL_GEO} \
    --inputFiles ${GEN_FILE} \
    --numberOfEvents ${NEVENTS} \
    --random.seed ${SEED} \
    --outputFile ${SIM_FILE} || stop "sim failed"
check_file ${SIM_FILE}

echo "=== DIGI $(date)"
k4run ${MUCOLL_CONFIG}/${MUCOLL_CONFIG_NAME}/digi_steer.py \
    -n ${NEVENTS} \
    --RandSeed ${SEED} \
    --inputFiles ${SIM_FILE} \
    --outputFile ${DIGI_FILE} || stop "digi failed"
check_file ${DIGI_FILE}

echo "=== RECO $(date)"
k4run ${MUCOLL_CONFIG}/${MUCOLL_CONFIG_NAME}/reco_steer.py \
    -n ${NEVENTS} \
    --inputFiles ${DIGI_FILE} \
    --outputFile ${RECO_FILE} || stop "reco failed"
check_file ${RECO_FILE}

echo "=== DONE $(date)"
ls -lh *.edm4hep.root
