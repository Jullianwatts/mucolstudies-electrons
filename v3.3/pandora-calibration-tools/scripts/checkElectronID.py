# Run this in the v3.3 container, from /scratch/jwatts/mucol/v3.3/pandora-calibration-tools
# Counts what the highest-energy charged PFO is called, for true electrons and true pions
# Usage: python3 scripts/checkElectronID.py
import glob
from calibration_lib import iter_events, require_collection

base = "/scratch/jwatts/mucol/v3.3/calibTest"

files = {
    "Electrons, E/p before table": f"{base}/electronGun_0_50_reco_?.edm4hep.root",
    "Electrons, E/p after table":  f"{base}/electronGun_0_50_recoEP_?.edm4hep.root",
    "Pions, E/p before table":     f"{base}/pionGun_0_50_reco_?.edm4hep.root",
    "Pions, E/p after table":      f"{base}/pionGun_0_50_recoEP_?.edm4hep.root"
}

print(f"{'Sample':<28} | {'Events':<6} | {'No charged PFO':<14} | {'Electron':<8} | {'Pion':<5} | {'Muon':<5} | {'Called electron':<15}")

for f in files:

    counts = {0: 0, 11: 0, 211: 0, 13: 0}    # 0 = no charged PFO

    for event in iter_events(sorted(glob.glob(files[f])), "edm4hep", ["PandoraPFOs"]):

        charged = [p for p in require_collection(event, "PandoraPFOs") if abs(p.getPDG()) in [11, 13, 211]]
        if len(charged) == 0:
            counts[0] += 1
            continue

        leading = max(charged, key=lambda p: p.getEnergy())
        counts[abs(leading.getPDG())] += 1

    event_count = sum(counts.values())
    with_pfo = event_count - counts[0]
    rate = 100*counts[11]/with_pfo if with_pfo > 0 else 0

    print(f"{f:<28} | {event_count:<6} | {counts[0]:<14} | {counts[11]:<8} | {counts[211]:<5} | {counts[13]:<5} | {rate:.1f}%")
