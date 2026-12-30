# Run this in the v3.3 container, from /scratch/jwatts/mucol/v3.3/pandora-calibration-tools
# Compares pion clusters from the same events, reconstructed with the old and new flat hadronic factors
# Usage: python3 scripts/compareClusters.py
from calibration_lib import get_best_cluster, get_cluster_energy_split, iter_events

base = "/scratch/jwatts/mucol/v3.3"
samples = ["pionGun_0_50", "pionGun_50_250"]

# Highest-energy cluster in each event, always measured with the new factors
def getEnergies(file):
    energies = []
    for event in iter_events([file], "edm4hep", ["PandoraClusters"]):
        cluster = get_best_cluster(event, "PandoraClusters")
        if cluster is None:
            energies.append(0)
            continue
        total_E, ecal_E, hcal_E, has_split = get_cluster_energy_split(cluster)
        energies.append(1.371*ecal_E + 0.902*hcal_E)
    return energies

print(f"{'Sample':<15} | {'Events':<6} | {'Within 1%':<9} | {'Within 10%':<10} | {'Total E new/old':<15}")

for s in samples:

    old = getEnergies(f"{base}/reco/{s}/{s}_reco_0.edm4hep.root")
    new = getEnergies(f"{base}/flatTest/{s}_reco_0.edm4hep.root")
    if len(old) != len(new): print(f"WARNING: {len(old)} old events but {len(new)} new events")

    pairs = [[o, n] for o, n in zip(old, new) if o > 0 and n > 0]
    within_1 = sum(1 for o, n in pairs if abs(n/o - 1) < 0.01)/len(pairs)
    within_10 = sum(1 for o, n in pairs if abs(n/o - 1) < 0.10)/len(pairs)
    total = sum(n for o, n in pairs)/sum(o for o, n in pairs)
    print(f"{s:<15} | {len(pairs):<6} | {100*within_1:<8.0f}% | {100*within_10:<9.0f}% | {total:<15.3f}")
