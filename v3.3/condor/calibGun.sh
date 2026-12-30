#!/bin/bash

# Makes one batch of v3.3 calibration photons or pions: gen -> sim -> digi -> reco
# Usage: calibGun.sh JOB_NUM SAMPLE SLICE PMIN PMAX THMIN THMAX NEVENTS SEED

JOB_NUM=$1
SAMPLE=$2
SLICE=$3
PMIN=$4
PMAX=$5
THMIN=$6
THMAX=$7
NEVENTS=$8
SEED=$9

# Pions are a random mix of pi+ and pi-
case ${SAMPLE} in
    photonGun*) PDG="22" ;;
    pionGun*)   PDG="211 -211" ;;
    *) echo "ERROR: unknown sample ${SAMPLE}"; exit 1 ;;
esac

GEN_FILE=${SAMPLE}_${SLICE}_gen_${JOB_NUM}.edm4hep.root
SIM_FILE=${SAMPLE}_${SLICE}_sim_${JOB_NUM}.edm4hep.root
DIGI_FILE=${SAMPLE}_${SLICE}_digi_${JOB_NUM}.edm4hep.root
RECO_FILE=${SAMPLE}_${SLICE}_reco_${JOB_NUM}.edm4hep.root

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

echo "Job ${JOB_NUM}: ${NEVENTS} ${SAMPLE} events, ${PMIN}-${PMAX} GeV, theta ${THMIN}-${THMAX}, seed ${SEED}, on $(hostname)"

source /opt/setup_mucoll.sh
tar -xzf mucoll-benchmarks.tar.gz || stop "could not unpack mucoll-benchmarks.tar.gz"
source mucoll-benchmarks/setup_config.sh mucoll-benchmarks MAIA_v0 || stop "MAIA_v0 setup failed"

echo "=== GEN $(date)"
python3 mucoll-benchmarks/generation/pgun/pgun_edm4hep.py \
    -o -e ${NEVENTS} -p 1 --pdg ${PDG} --p ${PMIN} ${PMAX} --theta ${THMIN} ${THMAX} --phi 0 360 \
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
