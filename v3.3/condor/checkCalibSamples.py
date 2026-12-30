# Run this in the v3.3 container, from /scratch/jwatts/mucol/v3.3/condor
# Checks the calibration test jobs, and estimates the time and disk space for the full samples
import math
import os
import re
from podio.reading import get_reader

base = "/scratch/jwatts/mucol/v3.3"
n_full = 12500      # events per sample and slice in the full run

pdgs = {"photonGun": 22, "pionGun": 211}

# slice: [pmin, pmax, events per full job]
slices = {
    "0_50":      [0.5, 50, 100],
    "50_250":    [50, 250, 100],
    "250_1000":  [250, 1000, 50],
    "1000_5000": [1000, 5000, 10]
}

# Minutes between the GEN and DONE lines in a job log
def getMinutes(log_name):
    times = {}
    for line in open(log_name):
        found = re.search(r"=== (\w+) .*?(\d+):(\d\d):(\d\d)( [AP]M)?", line)
        if not found: continue
        hour = int(found.group(2))
        if found.group(5): hour = hour % 12 + (12 if "PM" in found.group(5) else 0)
        times[found.group(1)] = hour*60 + int(found.group(3)) + int(found.group(4))/60
    if "GEN" not in times or "DONE" not in times: return None
    return (times["DONE"] - times["GEN"]) % (24*60)

results = []
total_GB = 0

print(f"\n{'Sample':<20} | {'Event':<5} | {'True E':<8} | {'Theta':<6} | {'Clusters':<8} | {'ECal frac':<9} | {'Reco/True':<9}")

for name in pdgs:
    for s in slices:

        pmin, pmax, events_per_job = slices[s]
        label = f"{name}_{s}"
        sim_file = f"{base}/sim/{label}/{label}_sim_test.edm4hep.root"
        reco_file = f"{base}/reco/{label}/{label}_reco_test.edm4hep.root"
        log_file = f"{base}/condor/logs/{label}_test.out"

        missing = [f for f in [sim_file, reco_file, log_file] if not os.path.exists(f)]
        if len(missing) > 0:
            results.append([label, "MISSING FILE", 0, 0, 0])
            continue

        event_count = 0
        good_count = 0

        reader = get_reader(reco_file)
        for event in reader.get("events"):
            event_count += 1

            mcps = [m for m in event.get("MCParticles") if m.getGeneratorStatus() == 1 and abs(m.getPDG()) == pdgs[name]]
            if len(mcps) == 0: continue
            mcp = max(mcps, key=lambda m: m.getEnergy())
            true_E = mcp.getEnergy()
            p = mcp.getMomentum()
            theta = math.degrees(math.atan2(math.sqrt(p.x**2 + p.y**2), p.z))
            if pmin <= math.sqrt(p.x**2 + p.y**2 + p.z**2) <= pmax: good_count += 1

            clusters = event.get("PandoraClusters")
            ecal_frac = 0
            response = 0
            if len(clusters) > 0:
                best = max(clusters, key=lambda c: c.getEnergy())
                sub_E = [e for e in best.getSubdetectorEnergies()]
                ecal_E, hcal_E = sub_E[0], sub_E[1]
                if ecal_E + hcal_E > 0: ecal_frac = ecal_E/(ecal_E + hcal_E)

                # Same energy definitions as the calibration tables
                if name == "photonGun": response = 1.02373335516*ecal_E/true_E
                else: response = (1.38*ecal_E + 1.25*hcal_E)/true_E

            print(f"{label:<20} | {event_count:<5} | {true_E:<8.1f} | {theta:<6.1f} | {len(clusters):<8} | {ecal_frac:<9.2f} | {response:<9.2f}")

        minutes = getMinutes(log_file)
        status = "OK" if event_count == 5 and good_count == 5 and minutes is not None else "CHECK"
        min_per_event = minutes/event_count if minutes is not None and event_count > 0 else 0
        full_GB = (os.path.getsize(sim_file) + os.path.getsize(reco_file))/max(event_count, 1)*n_full/1e9
        total_GB += full_GB
        results.append([label, status, min_per_event, min_per_event*events_per_job/60, full_GB])

print(f"\n{'Sample':<20} | {'Status':<12} | {'Min/Event':<9} | {'Hours/Full Job':<14} | {'Full Sample (GB)':<16}")
for label, status, min_per_event, hours, full_GB in results:
    print(f"{label:<20} | {status:<12} | {min_per_event:<9.1f} | {hours:<14.1f} | {full_GB:<16.1f}")
print(f"\nFull 100k events, sim + reco: {total_GB:.0f} GB")
