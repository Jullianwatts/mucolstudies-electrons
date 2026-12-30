# Run this in the v3.3 container, from the directory that has plotHelper.py in it
import math
import glob
import os
import sys
import ROOT
from podio.reading import get_reader

exec(open("./plotHelper.py").read())
ROOT.gROOT.SetBatch()
ROOT.gErrorIgnoreLevel = ROOT.kWarning

file_path = "/scratch/jwatts/mucol/v3.3/reco/electronGun_0_50_10k/electronGun_0_50_reco*.edm4hep.root"
plot_dir = "plots_v3.3_10k"

B_FIELD = 5         # Tesla
E_MIN = 0.5         # GeV
ETA_MAX = 2.4
DR_CONE = 0.1

files = sorted(glob.glob(file_path))
if len(files) == 0:
    sys.exit(f"\nNO RECO FILES FOUND: {file_path}\nCheck that reco finished and that file_path is right.")
print(f"Found {len(files)} file(s)")

# Set up histograms
h = {}
for obj in ["mcp", "trk", "cluster", "pfo"]:
    h[obj+"_eta"] = ROOT.TH1F(obj+"_eta", "", 12, -2.4, 2.4)
    h[obj+"_E"] = ROOT.TH1F(obj+"_E", "", 10, 0, 50)
h["trk_response"] = ROOT.TH1F("trk_response", "", 40, 0, 2)
h["cluster_response"] = ROOT.TH1F("cluster_response", "", 40, 0, 2)
h["pfo_response"] = ROOT.TH1F("pfo_response", "", 40, 0, 2)

def getParticleTLV(obj):
    p = obj.getMomentum()
    tlv = ROOT.TLorentzVector()
    tlv.SetPxPyPzE(p.x, p.y, p.z, obj.getEnergy())
    return tlv

# In EDM4hep the track parameters live in the track states. Use the one at the IP (1),
# but it can be broken (omega = nan), so fall back to the first hit (2)
def getTrackTLV_edm4hep(trk, m=0.000511):
    states = {}
    for state in trk.getTrackStates():
        if math.isfinite(state.omega) and abs(state.omega) > 1e-9: states[state.location] = state
    for location in [1, 2]:
        if location not in states: continue
        state = states[location]
        pt = 2.99792458e-4*B_FIELD/abs(state.omega)
        pz = pt*state.tanLambda
        tlv = ROOT.TLorentzVector()
        tlv.SetPxPyPzE(pt*math.cos(state.phi), pt*math.sin(state.phi), pz, math.sqrt(pt**2 + pz**2 + m**2))
        return tlv
    return None

# The field bends the electron before it reaches the calorimeter, so undo that
# using the pT and charge of the MC electron before matching
def getClusterTLV_edm4hep(cluster, pt, charge):
    pos = cluster.getPosition()
    E = cluster.getEnergy()
    r = math.sqrt(pos.x**2 + pos.y**2)
    radius = pt/(2.99792458e-4*B_FIELD)
    if r == 0 or r > 2*radius: return None     # electron cannot reach this cluster
    bend = math.asin(r/(2*radius))
    phi = math.atan2(pos.y, pos.x) + charge*bend
    eta = math.asinh(pos.z/(2*radius*bend))
    tlv = ROOT.TLorentzVector()
    tlv.SetPtEtaPhiE(E/math.cosh(eta), eta, phi, E)
    return tlv

# Find the closest object in dR
def getBestMatch(mcp_tlv, tlvs):
    best = None
    best_dr = DR_CONE
    for tlv in tlvs:
        if tlv is None or tlv.E() < E_MIN: continue
        dr = mcp_tlv.DeltaR(tlv)
        if dr < best_dr:
            best = tlv
            best_dr = dr
    return best

event_count = 0
totals = {"MCParticles": 0, "SiTracks": 0, "PandoraClusters": 0, "PandoraPFOs": 0}

for f in files:
    print("Opening", f)
    reader = get_reader(f)

    for event in reader.get("events"):

        # Print the collection names once and check that ours are there
        if event_count == 0:
            available = sorted(str(c) for c in event.getAvailableCollections())
            print("\nCollections in this file:")
            for c in available: print("   ", c)
            missing = [c for c in totals if c not in available]
            if len(missing) > 0: sys.exit(f"\nMISSING COLLECTIONS: {missing}")
        event_count += 1

        mcps = event.get("MCParticles")
        trks = event.get("SiTracks")
        clusters = event.get("PandoraClusters")
        pfos = event.get("PandoraPFOs")
        totals["MCParticles"] += len(mcps)
        totals["SiTracks"] += len(trks)
        totals["PandoraClusters"] += len(clusters)
        totals["PandoraPFOs"] += len(pfos)

        trk_tlvs = [getTrackTLV_edm4hep(t) for t in trks]
        pfo_tlvs = [getParticleTLV(p) for p in pfos if abs(p.getPDG()) == 11]

        for mcp in mcps:
            if mcp.getGeneratorStatus() != 1 or abs(mcp.getPDG()) != 11: continue
            mcp_tlv = getParticleTLV(mcp)
            if mcp_tlv.E() < E_MIN or abs(mcp_tlv.Eta()) > ETA_MAX: continue
            h["mcp_eta"].Fill(mcp_tlv.Eta())
            h["mcp_E"].Fill(mcp_tlv.E())

            cluster_tlvs = [getClusterTLV_edm4hep(c, mcp_tlv.Perp(), mcp.getCharge()) for c in clusters]

            matches = {}
            matches["trk"] = getBestMatch(mcp_tlv, trk_tlvs)
            matches["cluster"] = getBestMatch(mcp_tlv, cluster_tlvs)
            matches["pfo"] = getBestMatch(mcp_tlv, pfo_tlvs)

            for obj in matches:
                if matches[obj] is None: continue
                h[obj+"_eta"].Fill(mcp_tlv.Eta())   # Fill with MCP!
                h[obj+"_E"].Fill(mcp_tlv.E())
                if obj == "trk": h["trk_response"].Fill(matches[obj].Perp()/mcp_tlv.Perp())
                else: h[obj+"_response"].Fill(matches[obj].E()/mcp_tlv.E())

print(f"\n({event_count} EVENTS)\n")
if event_count == 0: sys.exit("THE RECO FILES HAVE NO EVENTS, so reco did not finish properly.")
for name in totals: print(f"{name:<16} | {totals[name]:<8} | {totals[name]/event_count:.2f} per event")

total = int(h["mcp_eta"].GetEntries())
print(f"\nMC electrons with E > {E_MIN} GeV and |eta| < {ETA_MAX}: {total}")
if total == 0: sys.exit("NO MC ELECTRONS PASSED THE CUTS, so there is nothing to match.")

labels = {"trk": "Track", "cluster": "Cluster", "pfo": "Electron PFO"}
print(f"\n{'Match':<12} | {'Matched':<8} | {'Efficiency':<10} | {'Mean response':<14} | {'RMS':<6}")
for obj in labels:
    matched = int(h[obj+"_eta"].GetEntries())
    print(f"{labels[obj]:<12} | {matched:<8} | {matched/total:<10.3f} | {h[obj+'_response'].GetMean():<14.3f} | {h[obj+'_response'].GetRMS():<6.3f}")

# PLOTS
os.makedirs(plot_dir, exist_ok=True)
for var, xlabel in [["eta", "True #eta"], ["E", "True energy [GeV]"]]:
    eff_map = {}
    for obj in labels:
        eff_map[labels[obj]] = ROOT.TGraphAsymmErrors()
        eff_map[labels[obj]].BayesDivide(h[obj+"_"+var], h["mcp_"+var])
    plotEfficiencies(eff_map, f"{plot_dir}/efficiency_vs_{var}.png", xlabel=xlabel, ylabel="Matching Efficiency")

atltext = ["Muon Collider", "Simulation, no BIB"]
plotHistograms({"Track": h["trk_response"]}, f"{plot_dir}/track_pt_response.png", "Reco p_{T} / true p_{T}", "Matches", atltext=atltext)
plotHistograms({"Cluster": h["cluster_response"], "Electron PFO": h["pfo_response"]}, f"{plot_dir}/energy_response.png", "Reco E / true E", "Matches", atltext=atltext)
print(f"\n4 plots saved to {plot_dir}")
