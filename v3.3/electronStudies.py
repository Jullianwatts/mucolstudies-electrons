# Before running this script be sure to run the commands needed to access the software:
# apptainer run --cleanenv -B /scratch/jwatts /cvmfs/unpacked.cern.ch/ghcr.io/muoncollidersoft/mucoll-sim-ubuntu24:v3.3-amd64
# source /opt/setup_mucoll.sh
# Run it from the directory that has plotHelper.py in it
import math
import glob
import os
import ROOT
from podio.reading import get_reader

exec(open("./plotHelper.py").read())
ROOT.gROOT.SetBatch()

max_events = -1
b_field = 5         # Tesla
min_mcp_E = 0.5     # GeV, was 20 in the old script
min_reco_E = 0.5    # GeV, was 10 in the old script
max_eta = 2.4
max_dr = 0.1
plot_dir = "plots_v3.3"
os.makedirs(plot_dir, exist_ok=True)

# Add more samples here to overlay them on the same plots
files = {}
files["electronGun_0_50"] = glob.glob("/scratch/jwatts/mucol/v3.3/reco/electronGun_0_50/electronGun_0_50_reco*.edm4hep.root")

# Helper for display names
label_map = {
    "electronGun_0_50": "0.5-50 GeV"
}

# Binning for a 0.5-50 GeV sample (replaces the ranges in plotHelper.py)
variables["obj"]["pt"].update({"nbins": 12, "xmin": 0, "xmax": 60})
variables["obj"]["E"].update({"nbins": 12, "xmin": 0, "xmax": 60})
variables["evt"]["n"].update({"nbins": 10, "xmin": 0, "xmax": 10})

# Set up histograms
hists = {}
hists2d = {}
for s in files:
    hists[s] = {}
    for obj in ["mcp_el", "pfo", "pfo_el", "pfo_el_match", "trk", "trk_el_match", "clusters", "clusters_el_match"]:
        for vtype in ["obj", "evt"]:
            for var in variables[vtype]:
                hists[s][obj+"_"+var] = ROOT.TH1F(s+"_"+obj+"_"+var, s, variables[vtype][var]["nbins"], variables[vtype][var]["xmin"], variables[vtype][var]["xmax"])
    hists[s]["cluster_nhits"] = ROOT.TH1F(s+"_cluster_nhits", s, 50, 0, 500)
    hists[s]["cluster_r"] = ROOT.TH1F(s+"_cluster_r", s, 50, 0, 3000)
    hists[s]["trk_pt_response"] = ROOT.TH1F(s+"_trk_pt_response", s, 40, 0, 2)
    hists[s]["pfo_E_response"] = ROOT.TH1F(s+"_pfo_E_response", s, 40, 0, 2)
    hists[s]["cluster_E_response"] = ROOT.TH1F(s+"_cluster_E_response", s, 40, 0, 2)

    hists2d[s] = {}
    hists2d[s]["trk_eta_v_mcp_eta"] = ROOT.TH2F(f"trk_eta_v_mcp_eta_{s}", "", 30, -3, 3, 30, -3, 3)
    hists2d[s]["trk_phi_v_mcp_phi"] = ROOT.TH2F(f"trk_phi_v_mcp_phi_{s}", "", 30, -3.5, 3.5, 30, -3.5, 3.5)
    hists2d[s]["trk_pt_v_mcp_pt"] = ROOT.TH2F(f"trk_pt_v_mcp_pt_{s}", "", 30, 0, 60, 30, 0, 60)
    hists2d[s]["pfo_E_v_mcp_E"] = ROOT.TH2F(f"pfo_E_v_mcp_E_{s}", "", 30, 0, 60, 30, 0, 60)
    hists2d[s]["cluster_E_v_mcp_E"] = ROOT.TH2F(f"cluster_E_v_mcp_E_{s}", "", 30, 0, 60, 30, 0, 60)

# In EDM4hep the track parameters live in the track states, not on the track.
# Use the state at the IP, but it can be broken (omega = nan), so fall back to the first hit
def getGoodTrackState(trk):
    good_states = {}
    for state in trk.getTrackStates():
        if math.isfinite(state.omega) and abs(state.omega) > 1e-9:
            if state.location not in good_states:
                good_states[state.location] = state
    for location in [1, 2]:     # 1 = AtIP, 2 = AtFirstHit
        if location in good_states: return good_states[location]
    for location in good_states: return good_states[location]
    return None

def getTrackStateTLV(state, m=0.000511):
    pt = 2.99792458e-4*b_field/abs(state.omega)
    pz = pt*state.tanLambda
    trk_tlv = ROOT.TLorentzVector()
    trk_tlv.SetPxPyPzE(pt*math.cos(state.phi), pt*math.sin(state.phi), pz, math.sqrt(pt**2 + pz**2 + m**2))
    return trk_tlv

def getParticleTLV(obj):
    p = obj.getMomentum()
    tlv = ROOT.TLorentzVector()
    tlv.SetPxPyPzE(p.x, p.y, p.z, obj.getEnergy())
    return tlv

# The field bends the electron on its way to the calorimeter, so the cluster is not at the
# same phi as the MC electron (below about 14 GeV in pT the shift is more than 0.1).
# This undoes the bending, using the pT and charge of the MC electron
def getClusterTLVAtIP(pos, E, pt, charge):
    r = math.sqrt(pos.x**2 + pos.y**2)
    radius = pt/(2.99792458e-4*b_field)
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
    best_dr = max_dr
    for tlv in tlvs:
        dr = mcp_tlv.DeltaR(tlv)
        if dr < best_dr:
            best = tlv
            best_dr = dr
    return best

pfo_types = {s: {} for s in files}
n_events = {s: 0 for s in files}
n_bad_trk = {s: 0 for s in files}

# Loop over the different samples
for s in files:
    print("Working on sample", s)
    if len(files[s]) == 0: print("\tNo files found, check the path")

    # Loop over the files in a sample
    for f in files[s]:
        if max_events > 0 and n_events[s] >= max_events: break
        print("\tOpening", f)
        reader = get_reader(f)

        # Loop over events in each file
        for event in reader.get("events"):
            if max_events > 0 and n_events[s] >= max_events: break
            if n_events[s]%100 == 0: print("\tProcessing event:", n_events[s])
            n_events[s] += 1

            # Get the collections we care about
            mcps = event.get("MCParticles")
            pfos = event.get("PandoraPFOs")
            trks = event.get("SiTracks")
            clusters = event.get("PandoraClusters")

            mcp_electrons = []
            pfo_electrons = []
            trk_tlvs = []
            n_pfo = 0
            n_clusters = 0
            n_matched_trk = 0
            n_matched_el = 0
            n_matched_clusters = 0

            ######## Loop over MCPs
            for mcp in mcps:
                if not mcp.getGeneratorStatus() == 1: continue
                if not abs(mcp.getPDG()) == 11: continue
                mcp_tlv = getParticleTLV(mcp)
                if mcp_tlv.E() < min_mcp_E: continue
                if abs(mcp_tlv.Eta()) > max_eta: continue
                fillObjHists(hists[s], "mcp_el", mcp_tlv)
                mcp_electrons.append([mcp_tlv, mcp.getCharge()])

            # Only consider events that had at least one electron in our fiducial region
            if len(mcp_electrons) < 1: continue
            hists[s]["mcp_el_n"].Fill(len(mcp_electrons))

            ######## Loop over PFOs
            for pfo in pfos:
                pfo_tlv = getParticleTLV(pfo)
                if pfo_tlv.E() < min_reco_E: continue
                fillObjHists(hists[s], "pfo", pfo_tlv)
                n_pfo += 1
                p_type = abs(pfo.getPDG())
                if p_type not in pfo_types[s]: pfo_types[s][p_type] = [0, 0.0]
                pfo_types[s][p_type][0] += 1
                pfo_types[s][p_type][1] += pfo_tlv.E()

                # Look at electrons only
                if p_type == 11:
                    fillObjHists(hists[s], "pfo_el", pfo_tlv)
                    pfo_electrons.append(pfo_tlv)
            hists[s]["pfo_n"].Fill(n_pfo)
            hists[s]["pfo_el_n"].Fill(len(pfo_electrons))

            ######## Loop over clusters
            good_clusters = []
            for cluster in clusters:
                cluster_E = cluster.getEnergy()
                if cluster_E < min_reco_E: continue
                pos = cluster.getPosition()
                direction = ROOT.TVector3(pos.x, pos.y, pos.z).Unit()
                cluster_tlv = ROOT.TLorentzVector(direction*cluster_E, cluster_E)
                fillObjHists(hists[s], "clusters", cluster_tlv)
                hists[s]["cluster_nhits"].Fill(len(cluster.getHits()))
                hists[s]["cluster_r"].Fill(math.sqrt(pos.x**2 + pos.y**2))
                good_clusters.append([pos, cluster_E])
                n_clusters += 1
            hists[s]["clusters_n"].Fill(n_clusters)

            ######## Loop over tracks
            for trk in trks:
                state = getGoodTrackState(trk)
                if state is None:
                    n_bad_trk[s] += 1
                    continue
                trk_tlv = getTrackStateTLV(state)
                if trk_tlv.E() < min_reco_E: continue
                fillObjHists(hists[s], "trk", trk_tlv)
                trk_tlvs.append(trk_tlv)
            hists[s]["trk_n"].Fill(len(trk_tlvs))

            ######## One-to-one matching for each MCP electron
            for mcp_el, charge in mcp_electrons:

                best_track = getBestMatch(mcp_el, trk_tlvs)
                if best_track is not None:
                    fillObjHists(hists[s], "trk_el_match", mcp_el)  # Fill with MCP!
                    hists[s]["trk_pt_response"].Fill(best_track.Perp()/mcp_el.Perp())
                    hists2d[s]["trk_eta_v_mcp_eta"].Fill(best_track.Eta(), mcp_el.Eta())
                    hists2d[s]["trk_phi_v_mcp_phi"].Fill(best_track.Phi(), mcp_el.Phi())
                    hists2d[s]["trk_pt_v_mcp_pt"].Fill(best_track.Perp(), mcp_el.Perp())
                    n_matched_trk += 1

                best_pfo = getBestMatch(mcp_el, pfo_electrons)
                if best_pfo is not None:
                    fillObjHists(hists[s], "pfo_el_match", mcp_el)  # Fill with MCP!
                    hists[s]["pfo_E_response"].Fill(best_pfo.E()/mcp_el.E())
                    hists2d[s]["pfo_E_v_mcp_E"].Fill(best_pfo.E(), mcp_el.E())
                    n_matched_el += 1

                cluster_tlvs = []
                for pos, cluster_E in good_clusters:
                    cluster_tlv = getClusterTLVAtIP(pos, cluster_E, mcp_el.Perp(), charge)
                    if cluster_tlv is not None: cluster_tlvs.append(cluster_tlv)
                best_cluster = getBestMatch(mcp_el, cluster_tlvs)
                if best_cluster is not None:
                    fillObjHists(hists[s], "clusters_el_match", mcp_el)  # Fill with MCP!
                    hists[s]["cluster_E_response"].Fill(best_cluster.E()/mcp_el.E())
                    hists2d[s]["cluster_E_v_mcp_E"].Fill(best_cluster.E(), mcp_el.E())
                    n_matched_clusters += 1

            hists[s]["trk_el_match_n"].Fill(n_matched_trk)
            hists[s]["pfo_el_match_n"].Fill(n_matched_el)
            hists[s]["clusters_el_match_n"].Fill(n_matched_clusters)

# EFFICIENCIES
eff_objs = {
    "trk_el_match": ["track", "Track Matching Efficiency"],
    "pfo_el_match": ["pfo", "PFO Matching Efficiency"],
    "clusters_el_match": ["cluster", "Cluster Matching Efficiency"]
}
eff_vars = {"eta": "#eta", "E": "Energy [GeV]", "pt": "p_{T} [GeV]"}

for obj in eff_objs:
    name, ylabel = eff_objs[obj]
    for var in eff_vars:
        eff_map = {}
        for s in hists:
            if hists[s]["mcp_el_"+var].GetEntries() == 0: continue
            eff = ROOT.TGraphAsymmErrors()
            eff.BayesDivide(hists[s][obj+"_"+var], hists[s]["mcp_el_"+var])
            eff_map[label_map.get(s, s)] = eff
        plotEfficiencies(eff_map, f"{plot_dir}/{name}_efficiency_vs_{var}.png", xlabel=eff_vars[var], ylabel=ylabel)

# PLOTS
response_labels = {
    "trk_pt_response": "Track p_{T} / true p_{T}",
    "pfo_E_response": "Electron PFO E / true E",
    "cluster_E_response": "Cluster E / true E",
    "cluster_nhits": "Number of Hits per Cluster",
    "cluster_r": "Cluster Radial Position [mm]"
}
for h in hists[list(hists)[0]]:
    hists_to_plot = {}
    for s in hists:
        hists_to_plot[label_map.get(s, s)] = hists[s][h]
    var_name = h.split("_")[-1]
    if h in response_labels: xlabel = response_labels[h]
    elif var_name in variables["obj"]: xlabel = variables["obj"][var_name]["label"]
    else: xlabel = variables["evt"][var_name]["label"]
    plotHistograms(hists_to_plot, f"{plot_dir}/{h}.png", xlabel, "Entries")

for s in hists2d:
    for h in hists2d[s]:
        c = ROOT.TCanvas("can2d", "can2d", 800, 600)
        hists2d[s][h].GetXaxis().SetTitle(h.split("_v_")[0])
        hists2d[s][h].GetYaxis().SetTitle(h.split("_v_")[1])
        hists2d[s][h].Draw("colz")
        c.SaveAs(f"{plot_dir}/{hists2d[s][h].GetName()}.png")
        c.Close()

# SUMMARY
for s in hists:
    total = int(hists[s]["mcp_el_eta"].GetEntries())
    print(f"\n=== {label_map.get(s, s)} ({n_events[s]} EVENTS) ===")
    print(f"MC electrons with E > {min_mcp_E} GeV and |eta| < {max_eta}: {total}")
    print(f"Tracks with no usable track state: {n_bad_trk[s]}")

    print(f"\n{'Match':<10} | {'Matched':<8} | {'Efficiency':<10} | {'Mean response':<14} | {'RMS':<6}")
    for obj, resp in [["trk_el_match", "trk_pt_response"], ["pfo_el_match", "pfo_E_response"], ["clusters_el_match", "cluster_E_response"]]:
        matched = int(hists[s][obj+"_eta"].GetEntries())
        efficiency = matched/total if total > 0 else 0
        print(f"{eff_objs[obj][0]:<10} | {matched:<8} | {efficiency:<10.3f} | {hists[s][resp].GetMean():<14.3f} | {hists[s][resp].GetRMS():<6.3f}")

    print(f"\n{'PFO PDG':<10} | {'Count':<8} | {'Avg/Event':<10} | {'Avg E (GeV)':<12}")
    for p_type in sorted(pfo_types[s]):
        count, total_E = pfo_types[s][p_type]
        print(f"{p_type:<10} | {count:<8} | {count/max(total, 1):<10.2f} | {total_E/count:<12.2f}")
