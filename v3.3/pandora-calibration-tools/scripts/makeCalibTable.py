# Run this in the v3.3 container, from /scratch/jwatts/mucol/v3.3/pandora-calibration-tools
# Makes one theta-energy calibration table, with the same cuts and table format as PR 2
# Usage: python3 scripts/makeCalibTable.py photon
#        python3 scripts/makeCalibTable.py pion
#        python3 scripts/makeCalibTable.py photon 5    (quick test with 5 files per slice)
import glob
import math
import os
import sys
import time
from calibration_lib import (
    CalibrationTable, check_folded_theta_edges, find_bin, find_single_primary, flatten_index, fold_theta,
    get_best_cluster, get_cluster_energy_split, iter_events, mcp_theta, mirror_folded_table,
    require_collection, save_table_json
)

base = "/scratch/jwatts/mucol/v3.3/reco"

ecal_to_em = 1.02373335516
# Flat hadronic factors for the v3.3 timing windows (v3.3 defaults)
ecal_to_had = 1.371
hcal_to_had = 0.902
eta_max = 2.45
min_bin_count = 20

# Folded theta bins from PR 2 (10, 33, 36, 39, 42, 46, 50, 57, 66, 90 degrees)
theta_edges = check_folded_theta_edges([0.1745, 0.5765, 0.6257, 0.6777, 0.7315, 0.7976, 0.8800, 0.9880, 1.1455, 1.5708])

# Energy bins from the v2.11 tables, plus photon bins below 30 GeV and a pion split at 2000 GeV
energy_bins = {
    "photon": [1, 5, 10, 20, 30, 50, 100, 250, 500, 1000, 2000, 5000],
    "pion":   [10, 25, 50, 100, 175, 250, 500, 1000, 2000, 5000]
}

# Momentum range of each sample
slices = {
    "0_50":      [0.5, 50],
    "50_250":    [50, 250],
    "250_1000":  [250, 1000],
    "1000_5000": [1000, 5000]
}

# Extra samples in the transition region, added to the first samples
extra_slices = {
    "photon": ["0_50"],
    "pion":   ["0_50", "50_250"]
}

# Theta range of each sample (degrees, folded about 90)
theta_ranges = {
    "Gun":      [10, 90],
    "GunTrans": [33.03, 50.42]
}

if len(sys.argv) < 2 or sys.argv[1] not in ["photon", "pion"]: sys.exit("Usage: makeCalibTable.py photon|pion [files per slice]")
particle = sys.argv[1]
max_files = int(sys.argv[2]) if len(sys.argv) > 2 else None
energy_edges = energy_bins[particle]
pdg = 22 if particle == "photon" else 211
output = f"calib/{'ecal' if particle == 'photon' else 'hadronic'}_theta_energy_calib{'_test' if max_files else ''}.json"

# Weighted median, so that every sample counts as if it was flat in log(p)
def getMedian(entries):
    entries = sorted(entries)
    half = sum(w for r, w in entries)/2
    total = 0
    for r, w in entries:
        total += w
        if total >= half: return r

n_energy = len(energy_edges) - 1
n_theta = len(theta_edges) - 1
cells = [[] for i in range(n_theta*n_energy)]    # [true E / measured E, weight]
events_total = 0
events_used = 0
files_total = 0
start = time.time()

for s in slices:

    pmin, pmax = slices[s]
    samples = ["Gun", "GunTrans"] if s in extra_slices[particle] else ["Gun"]
    density = {}    # Events per GeV per degree
    slice_cells = []

    for sample in samples:

        name = f"{particle}{sample}_{s}"
        files = sorted(glob.glob(f"{base}/{name}/{name}_reco_*.edm4hep.root"))

        # Job numbers ending in 0 or 5 are kept aside to validate the table
        files = [f for f in files if f.replace(".edm4hep.root", "")[-1] not in "05"]
        if max_files: files = files[:max_files]
        if len(files) == 0: sys.exit(f"NO RECO FILES FOUND FOR {name}")
        files_total += len(files)
        sample_events = 0
        sample_used = 0

        for event in iter_events(files, "edm4hep", ["MCParticles", "PandoraClusters"]):
            sample_events += 1

            mcp = find_single_primary(require_collection(event, "MCParticles"), [pdg], eta_max, False)
            cluster = get_best_cluster(event, "PandoraClusters")
            if mcp is None or cluster is None: continue

            total_E, ecal_E, hcal_E, has_split = get_cluster_energy_split(cluster)
            if not has_split: continue

            if particle == "photon":
                if total_E <= 0 or ecal_E/total_E < 0.7: continue
                measured_E = ecal_to_em*ecal_E
            else:
                if hcal_E <= 0: continue
                measured_E = ecal_to_had*ecal_E + hcal_to_had*hcal_E

            theta = fold_theta(mcp_theta(mcp))
            i_theta = find_bin(theta_edges, theta)
            i_energy = find_bin(energy_edges, measured_E)
            if i_theta < 0 or i_energy < 0: continue

            mom = mcp.getMomentum()
            p = math.sqrt(mom.x**2 + mom.y**2 + mom.z**2)
            slice_cells.append([flatten_index(i_theta, i_energy, n_energy), mcp.getEnergy()/measured_E, p, math.degrees(theta)])
            sample_used += 1

        thmin, thmax = theta_ranges[sample]
        density[sample] = sample_events/(pmax - pmin)/(thmax - thmin)
        events_total += sample_events
        events_used += sample_used
        print(f"{name}: {len(files)} files, {sample_events} events, {sample_used} used, {(time.time() - start)/60:.1f} min", flush=True)

    # The samples are flat in p with different densities, so weight by 1/(density*p)
    # In the transition region, the density is the sum of the first and extra samples
    for i, ratio, p, theta in slice_cells:
        total_density = sum(density[sample] for sample in samples if theta_ranges[sample][0] <= theta <= theta_ranges[sample][1])
        cells[i].append([ratio, 1/total_density/p])

counts = [len(c) for c in cells]
scales = [getMedian(c) if len(c) >= min_bin_count else 1.0 for c in cells]

metadata = {
    "created_unix": int(time.time()), "files": files_total, "events_total": events_total, "events_used": events_used,
    "pdg_ids": [pdg], "input_format": "edm4hep", "mc_collection": "MCParticles", "energy_source": "clusters",
    "cluster_collection": "PandoraClusters", "eta_max": eta_max, "min_bin_count": min_bin_count,
    "energy_axis": "measured", "spectrum_weight": "flat in log(p)", "held_out_jobs": "job numbers ending in 0 or 5"
}
if particle == "photon": metadata.update({"energy_basis": "em", "ecal_to_em_gev": ecal_to_em, "ecal_fraction_min": 0.7})
else: metadata.update({"energy_basis": "hadronic", "ecal_to_had_gev": ecal_to_had, "hcal_to_had_gev": hcal_to_had, "hcal_fraction_min": 0.0})

table = CalibrationTable("ECAL" if particle == "photon" else "HADRONIC", theta_edges, energy_edges, scales, counts, metadata)
os.makedirs("calib", exist_ok=True)
save_table_json(mirror_folded_table(table), output)

for title, values, form in [["CORRECTION FACTORS", scales, ".3f"], ["EVENTS PER BIN", counts, "d"]]:
    print(f"\n{title} (columns: measured energy from, GeV)")
    print(f"{'Theta (deg)':<12} | " + " | ".join(f"{e:<6}" for e in energy_edges[:-1]))
    for i in range(n_theta):
        label = f"{math.degrees(theta_edges[i]):.0f}-{math.degrees(theta_edges[i+1]):.0f}"
        print(f"{label:<12} | " + " | ".join(f"{format(v, form):<6}" for v in values[i*n_energy:(i+1)*n_energy]))

low = sum(1 for c in counts if c < min_bin_count)
print(f"\nBins with fewer than {min_bin_count} events (no correction): {low} of {len(counts)}")
print(f"Saved {output}")
