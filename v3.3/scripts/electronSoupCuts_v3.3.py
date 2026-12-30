#v3.3 version of electronSoupCuts5.py, same cuts and same math, but reads .edm4hep.root files
#efficiency denominator = leading charged PFO per event (track + cluster), |eta| < eta_max
#run it in the v3.3 container, from the directory that has plotHelper.py in it
import math
import glob
import os
import sys
import ROOT
from array import array
from podio.reading import get_reader

exec(open("./plotHelper.py").read())
ROOT.gROOT.SetBatch(True)
ROOT.gStyle.SetOptStat(0)

PLOT_DIR = "/scratch/jwatts/mucol/v3.3/scripts/plots_electronID"
os.makedirs(PLOT_DIR, exist_ok=True)

samples = {}
samples["Electrons"] = {"files": glob.glob("/scratch/jwatts/mucol/v3.3/reco/electronGun_0_50_10k/*_reco_*.edm4hep.root"), "pdg": 11}
samples["Pions"]     = {"files": glob.glob("/scratch/jwatts/mucol/v3.3/reco/pionGun_0_50_hits/*_reco_*.edm4hep.root"),    "pdg": 211}

max_events    = 10000
eta_max       = 2.4

#same cut values as the summer results
hcal_frac_max = 0.001   # raw HCAL / (raw ECAL + raw HCAL)
rms_max       = 28.0    # mm, energy-weighted transverse cluster RMS
sstart_max    = 7       # X0, shower profile start

#truth energy range for the distribution plots
e_min, e_max  = 35, 50

#v2.11 results from the slide, for comparison
summer = {
    "HCAL -> RMS -> start": {"Electrons": [0.9899, 0.9424, 0.9391], "Pions": [0.1885, 0.1256, 0.1122]},
    "HCAL -> start -> RMS": {"Electrons": [0.9899, 0.9836, 0.9391], "Pions": [0.1885, 0.1691, 0.1122]}
}

#  Shower profile constants (from LCShowerProfilePlugin.cc)
LONG_PROFILE_BIN_WIDTH = 0.5        # X0
LONG_PROFILE_N_BINS = 100
LONG_PROFILE_MIN_COS_ANGLE = 0.3
LONG_PROFILE_CRITICAL_ENERGY = 0.08 # GeV
LONG_PROFILE_PARAMETER_0 = 1.25
LONG_PROFILE_PARAMETER_1 = 0.5
LONG_PROFILE_MAX_DIFFERENCE = 0.1

# from the v3.3 MAIAConfig ParticleFlow/pandora.py (same values as v2.11)
ECAL_TO_EM_GEV = 1.02373335516      # ECalToEMGeVCalibration
ECAL_TO_MIP = 181.818               # ECalToMipCalibration
ECAL_MIP_THRESHOLD = 0.5            # ECalMipThreshold

# ---- From MAIA_v0 ECalBarrel_o2_v01_02.xml: 50 layers, 2.20mm W ----
X0_PER_LAYER = 2.20/3.504 + 0.012   # ~0.64 X0 per layer
INNER_LAYER_OFFSET = 1

# ---- From MAIA_v0.xml: system:5,side:-2,module:8,stave:4,layer:9,... ----
ECAL_BARREL_ID = 20
ECAL_ENDCAP_ID = 29

def getSystemAndLayer(hit):
    cellid = hit.getCellID()
    return cellid & 0x1f, (cellid >> 19) & 0x1ff

def getParticleTLV(obj):
    p = obj.getMomentum()
    tlv = ROOT.TLorentzVector()
    tlv.SetPxPyPzE(p.x, p.y, p.z, obj.getEnergy())
    return tlv

def getHits(cluster):
    """(system, layer, energy, (x, y, z)) for every hit in the cluster."""
    hits = []
    for hit in cluster.getHits():
        if not hit.isAvailable():
            sys.exit("\nTHE CLUSTER HITS ARE NOT IN THIS FILE, so the RMS and shower start cannot be computed.\nUse a reco sample that kept its calorimeter hits.")
        system, layer = getSystemAndLayer(hit)
        hp = hit.getPosition()
        hits.append((system, layer, hit.getEnergy(), (hp.x, hp.y, hp.z)))
    return hits

def getShowerStart(hits):
    """Mirror of LCShowerProfilePlugin::CalculateLongitudinalProfile. Returns the profile start in X0, or -1."""
    kept = []
    sume, sumx, sumy, sumz = 0.0, 0.0, 0.0, 0.0
    for system, layer, e, hp in hits:
        if system not in [ECAL_BARREL_ID, ECAL_ENDCAP_ID]:
            continue
        if e * ECAL_TO_MIP < ECAL_MIP_THRESHOLD:
            continue
        kept.append((layer, system == ECAL_BARREL_ID, e, hp))
        sume += e
        sumx += e*hp[0]
        sumy += e*hp[1]
        sumz += e*hp[2]
    if sume <= 0 or not kept:
        return -1
    norm = math.sqrt(sumx**2 + sumy**2 + sumz**2)
    if norm == 0:
        return -1
    cdir = (sumx/norm, sumy/norm, sumz/norm)

    hits_by_layer = {}
    for layer, is_barrel, e, hp in kept:
        if is_barrel:
            r = math.sqrt(hp[0]**2 + hp[1]**2)
            if r == 0:
                continue
            normal = (hp[0]/r, hp[1]/r, 0.0)
        else:
            normal = (0.0, 0.0, 1.0 if hp[2] > 0 else -1.0)
        cos_angle = abs(normal[0]*cdir[0] + normal[1]*cdir[1] + normal[2]*cdir[2])
        cos_angle = max(cos_angle, LONG_PROFILE_MIN_COS_ANGLE)
        hits_by_layer.setdefault(layer, []).append((e * ECAL_TO_EM_GEV, X0_PER_LAYER / cos_angle))
    if not hits_by_layer:
        return -1

    profile = [0.0] * LONG_PROFILE_N_BINS
    e_ecal = 0.0
    n_rad = 0.0
    n_rad_last = 0.0
    inner_layer = min(hits_by_layer)
    for layer in range(inner_layer, max(hits_by_layer) + 1):
        if layer not in hits_by_layer:
            n_rad += n_rad_last
            continue
        layer_hits = hits_by_layer[layer]
        e_layer = sum(h[0] for h in layer_hits)
        x0_layer = sum(h[1] for h in layer_hits) / len(layer_hits)
        e_ecal += e_layer
        n_rad_last = x0_layer
        n_rad += x0_layer
        if layer == inner_layer:
            n_rad *= float(inner_layer + INNER_LAYER_OFFSET)
        end_pos = n_rad / LONG_PROFILE_BIN_WIDTH
        end_bin = min(int(end_pos), LONG_PROFILE_N_BINS - 1)
        delta_pos = x0_layer / LONG_PROFILE_BIN_WIDTH
        start_pos = end_pos - delta_pos
        start_bin = int(start_pos)
        for ibin in range(start_bin, end_bin + 1):
            if ibin >= LONG_PROFILE_N_BINS:
                break
            delta = 1.0
            if ibin == start_bin:
                delta -= start_pos - start_bin
            elif ibin == end_bin:
                delta -= 1.0 - end_pos + end_bin
            profile[ibin] += e_layer * (delta / delta_pos)
    profile_end_bin = min(int(n_rad / LONG_PROFILE_BIN_WIDTH), LONG_PROFILE_N_BINS)
    if profile_end_bin == 0 or e_ecal <= 0:
        return -1

    a = LONG_PROFILE_PARAMETER_0 + LONG_PROFILE_PARAMETER_1 * math.log(e_ecal / LONG_PROFILE_CRITICAL_ENERGY)
    gamma_a = math.exp(math.lgamma(a))
    expected = []
    t = 0.0
    for ibin in range(LONG_PROFILE_N_BINS):
        t += LONG_PROFILE_BIN_WIDTH
        expected.append(e_ecal / 2.0 * (t/2.0)**(a - 1.0) * math.exp(-t/2.0) * LONG_PROFILE_BIN_WIDTH / gamma_a)

    min_diff = float("inf")
    best_offset = 0
    for offset in range(profile_end_bin):
        diff = 0.0
        for ibin in range(profile_end_bin):
            if ibin < offset:
                diff += profile[ibin]
            else:
                diff += abs(expected[ibin - offset] - profile[ibin])
        if diff < min_diff:
            min_diff = diff
            best_offset = offset
        if diff - min_diff > LONG_PROFILE_MAX_DIFFERENCE:
            break
    return best_offset * LONG_PROFILE_BIN_WIDTH

def getClusterRMS(cluster, hits):
    pos = cluster.getPosition()
    r = math.sqrt(pos.x**2 + pos.y**2 + pos.z**2)
    if r == 0:
        return -1
    ax = [pos.x/r, pos.y/r, pos.z/r]
    sum_e = 0.0
    sum_ed2 = 0.0
    for system, layer, e, hp in hits:
        dot = hp[0]*ax[0] + hp[1]*ax[1] + hp[2]*ax[2]
        d2 = hp[0]**2 + hp[1]**2 + hp[2]**2 - dot**2
        sum_e += e
        sum_ed2 += e*max(d2, 0)
    if sum_e == 0:
        return -1
    return math.sqrt(sum_ed2/sum_e)

def getCutVariables(pfo):
    """Returns (hcal_frac, rms, sstart). -1 values where computation not possible."""
    ecal_raw = 0.0
    hcal_raw = 0.0
    for cl in pfo.getClusters():
        sub = [e for e in cl.getSubdetectorEnergies()]
        if len(sub) > 0:
            ecal_raw += sub[0]
        if len(sub) > 1:
            hcal_raw += sub[1]
    tot_raw = ecal_raw + hcal_raw
    hcal_frac = hcal_raw/tot_raw if tot_raw > 0 else -1
    lead_cl = max(pfo.getClusters(), key=lambda c: c.getEnergy())
    hits = getHits(lead_cl)
    return hcal_frac, getClusterRMS(lead_cl, hits), getShowerStart(hits)

def getBestPFO(pfos):
    """Highest-pT charged PFO (>= 1 track, >= 1 cluster, |eta| < eta_max) in the event, or None."""
    best_pfo, best_tlv, best_pt = None, None, -1
    for pfo in pfos:
        if len(pfo.getTracks()) < 1 or len(pfo.getClusters()) < 1:
            continue
        tlv = getParticleTLV(pfo)
        if tlv.Perp() == 0 or abs(tlv.Eta()) > eta_max:
            continue
        if tlv.Perp() > best_pt:
            best_pfo = pfo
            best_tlv = tlv
            best_pt = tlv.Perp()
    return best_pfo, best_tlv

def getTruthE(mcps, pdg):
    """Energy of the leading truth particle, only used to pick events for the distribution plots."""
    truth_e = -1
    for mcp in mcps:
        if mcp.getGeneratorStatus() != 1 or abs(mcp.getPDG()) != pdg: continue
        tlv = getParticleTLV(mcp)
        if abs(tlv.Eta()) > eta_max: continue
        truth_e = max(truth_e, tlv.E())
    return truth_e

def passCut(cut, vals):
    hcal_frac, rms, sstart = vals
    if cut == "HCAL":  return 0 <= hcal_frac <= hcal_frac_max
    if cut == "RMS":   return 0 <= rms <= rms_max
    if cut == "start": return 0 <= sstart <= sstart_max
    return False

# ---- Loop over both samples ----
pfo_vals = {}       # (hcal_frac, rms, sstart), eta, truth E, Pandora ID per leading charged PFO
for s in samples:
    pfo_vals[s] = []
    files = sorted(samples[s]["files"])
    n_events = 0
    print(f"\n{s}: found {len(files)} files")
    for f in files:
        if n_events >= max_events:
            break
        for event in get_reader(f).get("events"):
            if n_events >= max_events:
                break
            n_events += 1
            best_pfo, best_tlv = getBestPFO(event.get("PandoraPFOs"))
            if best_pfo is None:
                continue
            truth_e = getTruthE(event.get("MCParticles"), samples[s]["pdg"])
            pfo_vals[s].append((getCutVariables(best_pfo), best_tlv.Eta(), truth_e, abs(best_pfo.getPDG())))
    print(f"{s}: {n_events} events, {len(pfo_vals[s])} with a charged PFO")

found = [s for s in samples if len(pfo_vals[s]) > 0]
if len(found) == 0: sys.exit("\nNO CHARGED PFOS FOUND, check the file paths.")

# ---- Efficiency after each cut, for both cut orders ----
print("\nElectrons = efficiency, pions = false id rate, denominator = all charged PFOs")
for order in summer:
    cuts = order.split(" -> ")
    print(f"\n{order}")
    print(f"{'Sample':<10} | {'Release':<8} | " + " | ".join(f"{'+ ' + c if i > 0 else c:<8}" for i, c in enumerate(cuts)))
    for s in found:
        effs = []
        for i in range(len(cuts)):
            n_pass = sum(1 for v in pfo_vals[s] if all(passCut(c, v[0]) for c in cuts[:i+1]))
            effs.append(n_pass/len(pfo_vals[s]))
        print(f"{s:<10} | {'v2.11':<8} | " + " | ".join(f"{100*e:<8.2f}" for e in summer[order][s]))
        print(f"{s:<10} | {'v3.3':<8} | " + " | ".join(f"{100*e:<8.2f}" for e in effs))

print("\nPandora ID on the same PFOs (v3.3)")
for s in found:
    n_el = sum(1 for v in pfo_vals[s] if v[3] == 11)
    print(f"{s:<10} | called electron: {100*n_el/len(pfo_vals[s]):.2f}")

# ---- Electron efficiency vs eta, cuts building on each other ----
if "Electrons" in found:
    stages = {"HCAL frac": ["HCAL"], "+ shower RMS": ["HCAL", "RMS"], "+ shower start": ["HCAL", "RMS", "start"]}
    h_denom = ROOT.TH1F("charged_pfo_eta", ";#eta;Counts", 50, -2.5, 2.5)
    for v in pfo_vals["Electrons"]: h_denom.Fill(v[1])
    eff_map = {}
    h_stage = {}
    for name in stages:
        h_stage[name] = ROOT.TH1F(name, ";#eta;Counts", 50, -2.5, 2.5)
        for v in pfo_vals["Electrons"]:
            if all(passCut(c, v[0]) for c in stages[name]): h_stage[name].Fill(v[1])
        eff_map[name] = ROOT.TEfficiency(h_stage[name], h_denom).CreateGraph()
    plotEfficiencies(eff_map, f"{PLOT_DIR}/electron_efficiency_vs_eta.png", xlabel="#eta", ylabel="Efficiency")

# ---- Electron and pion distributions, each one after the cuts before it ----
# HCAL fraction: log bins from 1e-4 to 1, plus a first bin for exact zeros
hcal_edges = [3e-5] + [10**(-4 + 0.2*i) for i in range(21)]
dist_vars = {
    "hcal_frac": {"idx": 0, "edges": hcal_edges,                      "cut": hcal_frac_max, "label": "HCAL fraction (first bin = 0)", "logx": True,  "logy": True,  "before": [],              "sel": "all charged PFOs"},
    "rms":       {"idx": 1, "edges": [2.0*i for i in range(51)],      "cut": rms_max,       "label": "shower RMS [mm]",               "logx": False, "logy": False, "before": ["HCAL"],        "sel": "after HCAL frac cut"},
    "sstart":    {"idx": 2, "edges": [0.5*i for i in range(41)],      "cut": sstart_max,    "label": "shower profile start [X0]",     "logx": False, "logy": True,  "before": ["HCAL", "RMS"], "sel": "after HCAL frac + RMS cuts"}
}
sample_labels = {"Electrons": "Electron gun", "Pions": "Pion gun"}

for var in dist_vars:
    v = dist_vars[var]
    edges = v["edges"]
    h = {}
    for s in found:
        h[s] = ROOT.TH1F(f"{s}_{var}", "", len(edges)-1, array('d', edges))
        for vals, eta, truth_e, pdg in pfo_vals[s]:
            if not (e_min <= truth_e < e_max): continue
            if not all(passCut(c, vals) for c in v["before"]): continue
            if vals[v["idx"]] < 0: continue
            h[s].Fill(min(max(vals[v["idx"]], edges[0]*1.01), edges[-1]*0.999))
        if h[s].Integral() > 0: h[s].Scale(1.0/h[s].Integral())

    can = ROOT.TCanvas("can", "can", 800, 600)
    can.SetLeftMargin(0.12)
    can.SetBottomMargin(0.12)
    can.SetRightMargin(0.05)
    can.SetLogx(v["logx"])
    can.SetLogy(v["logy"])
    miny = 1e-4 if v["logy"] else 0
    maxy = (1000 if v["logy"] else 1.6)*max(h[s].GetMaximum() for s in found)
    if maxy <= miny: maxy = 1

    leg = ROOT.TLegend(0.68, 0.72, 0.93, 0.88)
    leg.SetBorderSize(0)
    leg.SetFillStyle(0)
    leg.SetTextSize(0.035)
    for i, s in enumerate(found):
        h[s].SetLineColor(colors[i])
        h[s].SetLineWidth(2)
        h[s].GetXaxis().SetTitle(v["label"])
        h[s].GetYaxis().SetTitle("Fraction of PFOs")
        h[s].GetXaxis().SetTitleSize(0.045)
        h[s].GetYaxis().SetTitleSize(0.045)
        h[s].SetMinimum(miny)
        h[s].SetMaximum(maxy)
        h[s].Draw("hist" if i == 0 else "hist same")
        leg.AddEntry(h[s], sample_labels[s], "l")
    cut_line = ROOT.TLine(v["cut"], miny, v["cut"], maxy)
    cut_line.SetLineStyle(2)
    cut_line.SetLineWidth(2)
    cut_line.SetLineColor(ROOT.kGray+2)
    cut_line.Draw("same")
    leg.AddEntry(cut_line, "cut value", "l")
    leg.Draw()

    text = ROOT.TLatex()
    text.SetNDC()
    text.SetTextSize(0.04)
    text.SetTextFont(62)
    text.DrawLatex(0.15, 0.84, "Muon Collider")
    text.SetTextFont(42)
    text.DrawLatex(0.15, 0.79, "Simulation, no BIB")
    text.DrawLatex(0.15, 0.74, f"Truth E: {e_min}-{e_max} GeV")
    text.SetTextSize(0.03)
    text.DrawLatex(0.15, 0.70, v["sel"])
    can.SaveAs(f"{PLOT_DIR}/{var}_{e_min}_{e_max}.png")
    can.Close()

print(f"\nPlots saved to {PLOT_DIR}")
EOFsource /opt/setup_mucoll.sh
cd /scratch/jwatts/mucol/v3.3/scripts
cat > electronSoupCuts_v3.3.py << 'EOF'
#v3.3 version of electronSoupCuts5.py, same cuts and same math, but reads .edm4hep.root files
#efficiency denominator = leading charged PFO per event (track + cluster), |eta| < eta_max
#run it in the v3.3 container, from the directory that has plotHelper.py in it
import math
import glob
import os
import sys
import ROOT
from array import array
from podio.reading import get_reader

exec(open("./plotHelper.py").read())
ROOT.gROOT.SetBatch(True)
ROOT.gStyle.SetOptStat(0)

PLOT_DIR = "/scratch/jwatts/mucol/v3.3/scripts/plots_electronID"
os.makedirs(PLOT_DIR, exist_ok=True)

samples = {}
samples["Electrons"] = {"files": glob.glob("/scratch/jwatts/mucol/v3.3/reco/electronGun_0_50_10k/*_reco_*.edm4hep.root"), "pdg": 11}
samples["Pions"]     = {"files": glob.glob("/scratch/jwatts/mucol/v3.3/reco/pionGun_0_50_hits/*_reco_*.edm4hep.root"),    "pdg": 211}

max_events    = 10000
eta_max       = 2.4

#same cut values as the summer results
hcal_frac_max = 0.001   # raw HCAL / (raw ECAL + raw HCAL)
rms_max       = 28.0    # mm, energy-weighted transverse cluster RMS
sstart_max    = 7       # X0, shower profile start

#truth energy range for the distribution plots
e_min, e_max  = 35, 50

#v2.11 results from the slide, for comparison
summer = {
    "HCAL -> RMS -> start": {"Electrons": [0.9899, 0.9424, 0.9391], "Pions": [0.1885, 0.1256, 0.1122]},
    "HCAL -> start -> RMS": {"Electrons": [0.9899, 0.9836, 0.9391], "Pions": [0.1885, 0.1691, 0.1122]}
}

#  Shower profile constants (from LCShowerProfilePlugin.cc)
LONG_PROFILE_BIN_WIDTH = 0.5        # X0
LONG_PROFILE_N_BINS = 100
LONG_PROFILE_MIN_COS_ANGLE = 0.3
LONG_PROFILE_CRITICAL_ENERGY = 0.08 # GeV
LONG_PROFILE_PARAMETER_0 = 1.25
LONG_PROFILE_PARAMETER_1 = 0.5
LONG_PROFILE_MAX_DIFFERENCE = 0.1

# from the v3.3 MAIAConfig ParticleFlow/pandora.py (same values as v2.11)
ECAL_TO_EM_GEV = 1.02373335516      # ECalToEMGeVCalibration
ECAL_TO_MIP = 181.818               # ECalToMipCalibration
ECAL_MIP_THRESHOLD = 0.5            # ECalMipThreshold

# ---- From MAIA_v0 ECalBarrel_o2_v01_02.xml: 50 layers, 2.20mm W ----
X0_PER_LAYER = 2.20/3.504 + 0.012   # ~0.64 X0 per layer
INNER_LAYER_OFFSET = 1

# ---- From MAIA_v0.xml: system:5,side:-2,module:8,stave:4,layer:9,... ----
ECAL_BARREL_ID = 20
ECAL_ENDCAP_ID = 29

def getSystemAndLayer(hit):
    cellid = hit.getCellID()
    return cellid & 0x1f, (cellid >> 19) & 0x1ff

def getParticleTLV(obj):
    p = obj.getMomentum()
    tlv = ROOT.TLorentzVector()
    tlv.SetPxPyPzE(p.x, p.y, p.z, obj.getEnergy())
    return tlv

def getHits(cluster):
    """(system, layer, energy, (x, y, z)) for every hit in the cluster."""
    hits = []
    for hit in cluster.getHits():
        if not hit.isAvailable():
            sys.exit("\nTHE CLUSTER HITS ARE NOT IN THIS FILE, so the RMS and shower start cannot be computed.\nUse a reco sample that kept its calorimeter hits.")
        system, layer = getSystemAndLayer(hit)
        hp = hit.getPosition()
        hits.append((system, layer, hit.getEnergy(), (hp.x, hp.y, hp.z)))
    return hits

def getShowerStart(hits):
    """Mirror of LCShowerProfilePlugin::CalculateLongitudinalProfile. Returns the profile start in X0, or -1."""
    kept = []
    sume, sumx, sumy, sumz = 0.0, 0.0, 0.0, 0.0
    for system, layer, e, hp in hits:
        if system not in [ECAL_BARREL_ID, ECAL_ENDCAP_ID]:
            continue
        if e * ECAL_TO_MIP < ECAL_MIP_THRESHOLD:
            continue
        kept.append((layer, system == ECAL_BARREL_ID, e, hp))
        sume += e
        sumx += e*hp[0]
        sumy += e*hp[1]
        sumz += e*hp[2]
    if sume <= 0 or not kept:
        return -1
    norm = math.sqrt(sumx**2 + sumy**2 + sumz**2)
    if norm == 0:
        return -1
    cdir = (sumx/norm, sumy/norm, sumz/norm)

    hits_by_layer = {}
    for layer, is_barrel, e, hp in kept:
        if is_barrel:
            r = math.sqrt(hp[0]**2 + hp[1]**2)
            if r == 0:
                continue
            normal = (hp[0]/r, hp[1]/r, 0.0)
        else:
            normal = (0.0, 0.0, 1.0 if hp[2] > 0 else -1.0)
        cos_angle = abs(normal[0]*cdir[0] + normal[1]*cdir[1] + normal[2]*cdir[2])
        cos_angle = max(cos_angle, LONG_PROFILE_MIN_COS_ANGLE)
        hits_by_layer.setdefault(layer, []).append((e * ECAL_TO_EM_GEV, X0_PER_LAYER / cos_angle))
    if not hits_by_layer:
        return -1

    profile = [0.0] * LONG_PROFILE_N_BINS
    e_ecal = 0.0
    n_rad = 0.0
    n_rad_last = 0.0
    inner_layer = min(hits_by_layer)
    for layer in range(inner_layer, max(hits_by_layer) + 1):
        if layer not in hits_by_layer:
            n_rad += n_rad_last
            continue
        layer_hits = hits_by_layer[layer]
        e_layer = sum(h[0] for h in layer_hits)
        x0_layer = sum(h[1] for h in layer_hits) / len(layer_hits)
        e_ecal += e_layer
        n_rad_last = x0_layer
        n_rad += x0_layer
        if layer == inner_layer:
            n_rad *= float(inner_layer + INNER_LAYER_OFFSET)
        end_pos = n_rad / LONG_PROFILE_BIN_WIDTH
        end_bin = min(int(end_pos), LONG_PROFILE_N_BINS - 1)
        delta_pos = x0_layer / LONG_PROFILE_BIN_WIDTH
        start_pos = end_pos - delta_pos
        start_bin = int(start_pos)
        for ibin in range(start_bin, end_bin + 1):
            if ibin >= LONG_PROFILE_N_BINS:
                break
            delta = 1.0
            if ibin == start_bin:
                delta -= start_pos - start_bin
            elif ibin == end_bin:
                delta -= 1.0 - end_pos + end_bin
            profile[ibin] += e_layer * (delta / delta_pos)
    profile_end_bin = min(int(n_rad / LONG_PROFILE_BIN_WIDTH), LONG_PROFILE_N_BINS)
    if profile_end_bin == 0 or e_ecal <= 0:
        return -1

    a = LONG_PROFILE_PARAMETER_0 + LONG_PROFILE_PARAMETER_1 * math.log(e_ecal / LONG_PROFILE_CRITICAL_ENERGY)
    gamma_a = math.exp(math.lgamma(a))
    expected = []
    t = 0.0
    for ibin in range(LONG_PROFILE_N_BINS):
        t += LONG_PROFILE_BIN_WIDTH
        expected.append(e_ecal / 2.0 * (t/2.0)**(a - 1.0) * math.exp(-t/2.0) * LONG_PROFILE_BIN_WIDTH / gamma_a)

    min_diff = float("inf")
    best_offset = 0
    for offset in range(profile_end_bin):
        diff = 0.0
        for ibin in range(profile_end_bin):
            if ibin < offset:
                diff += profile[ibin]
            else:
                diff += abs(expected[ibin - offset] - profile[ibin])
        if diff < min_diff:
            min_diff = diff
            best_offset = offset
        if diff - min_diff > LONG_PROFILE_MAX_DIFFERENCE:
            break
    return best_offset * LONG_PROFILE_BIN_WIDTH

def getClusterRMS(cluster, hits):
    pos = cluster.getPosition()
    r = math.sqrt(pos.x**2 + pos.y**2 + pos.z**2)
    if r == 0:
        return -1
    ax = [pos.x/r, pos.y/r, pos.z/r]
    sum_e = 0.0
    sum_ed2 = 0.0
    for system, layer, e, hp in hits:
        dot = hp[0]*ax[0] + hp[1]*ax[1] + hp[2]*ax[2]
        d2 = hp[0]**2 + hp[1]**2 + hp[2]**2 - dot**2
        sum_e += e
        sum_ed2 += e*max(d2, 0)
    if sum_e == 0:
        return -1
    return math.sqrt(sum_ed2/sum_e)

def getCutVariables(pfo):
    """Returns (hcal_frac, rms, sstart). -1 values where computation not possible."""
    ecal_raw = 0.0
    hcal_raw = 0.0
    for cl in pfo.getClusters():
        sub = [e for e in cl.getSubdetectorEnergies()]
        if len(sub) > 0:
            ecal_raw += sub[0]
        if len(sub) > 1:
            hcal_raw += sub[1]
    tot_raw = ecal_raw + hcal_raw
    hcal_frac = hcal_raw/tot_raw if tot_raw > 0 else -1
    lead_cl = max(pfo.getClusters(), key=lambda c: c.getEnergy())
    hits = getHits(lead_cl)
    return hcal_frac, getClusterRMS(lead_cl, hits), getShowerStart(hits)

def getBestPFO(pfos):
    """Highest-pT charged PFO (>= 1 track, >= 1 cluster, |eta| < eta_max) in the event, or None."""
    best_pfo, best_tlv, best_pt = None, None, -1
    for pfo in pfos:
        if len(pfo.getTracks()) < 1 or len(pfo.getClusters()) < 1:
            continue
        tlv = getParticleTLV(pfo)
        if tlv.Perp() == 0 or abs(tlv.Eta()) > eta_max:
            continue
        if tlv.Perp() > best_pt:
            best_pfo = pfo
            best_tlv = tlv
            best_pt = tlv.Perp()
    return best_pfo, best_tlv

def getTruthE(mcps, pdg):
    """Energy of the leading truth particle, only used to pick events for the distribution plots."""
    truth_e = -1
    for mcp in mcps:
        if mcp.getGeneratorStatus() != 1 or abs(mcp.getPDG()) != pdg: continue
        tlv = getParticleTLV(mcp)
        if abs(tlv.Eta()) > eta_max: continue
        truth_e = max(truth_e, tlv.E())
    return truth_e

def passCut(cut, vals):
    hcal_frac, rms, sstart = vals
    if cut == "HCAL":  return 0 <= hcal_frac <= hcal_frac_max
    if cut == "RMS":   return 0 <= rms <= rms_max
    if cut == "start": return 0 <= sstart <= sstart_max
    return False

# ---- Loop over both samples ----
pfo_vals = {}       # (hcal_frac, rms, sstart), eta, truth E, Pandora ID per leading charged PFO
for s in samples:
    pfo_vals[s] = []
    files = sorted(samples[s]["files"])
    n_events = 0
    print(f"\n{s}: found {len(files)} files")
    for f in files:
        if n_events >= max_events:
            break
        for event in get_reader(f).get("events"):
            if n_events >= max_events:
                break
            n_events += 1
            best_pfo, best_tlv = getBestPFO(event.get("PandoraPFOs"))
            if best_pfo is None:
                continue
            truth_e = getTruthE(event.get("MCParticles"), samples[s]["pdg"])
            pfo_vals[s].append((getCutVariables(best_pfo), best_tlv.Eta(), truth_e, abs(best_pfo.getPDG())))
    print(f"{s}: {n_events} events, {len(pfo_vals[s])} with a charged PFO")

found = [s for s in samples if len(pfo_vals[s]) > 0]
if len(found) == 0: sys.exit("\nNO CHARGED PFOS FOUND, check the file paths.")

# ---- Efficiency after each cut, for both cut orders ----
print("\nElectrons = efficiency, pions = false id rate, denominator = all charged PFOs")
for order in summer:
    cuts = order.split(" -> ")
    print(f"\n{order}")
    print(f"{'Sample':<10} | {'Release':<8} | " + " | ".join(f"{'+ ' + c if i > 0 else c:<8}" for i, c in enumerate(cuts)))
    for s in found:
        effs = []
        for i in range(len(cuts)):
            n_pass = sum(1 for v in pfo_vals[s] if all(passCut(c, v[0]) for c in cuts[:i+1]))
            effs.append(n_pass/len(pfo_vals[s]))
        print(f"{s:<10} | {'v2.11':<8} | " + " | ".join(f"{100*e:<8.2f}" for e in summer[order][s]))
        print(f"{s:<10} | {'v3.3':<8} | " + " | ".join(f"{100*e:<8.2f}" for e in effs))

print("\nPandora ID on the same PFOs (v3.3)")
for s in found:
    n_el = sum(1 for v in pfo_vals[s] if v[3] == 11)
    print(f"{s:<10} | called electron: {100*n_el/len(pfo_vals[s]):.2f}")

# ---- Electron efficiency vs eta, cuts building on each other ----
if "Electrons" in found:
    stages = {"HCAL frac": ["HCAL"], "+ shower RMS": ["HCAL", "RMS"], "+ shower start": ["HCAL", "RMS", "start"]}
    h_denom = ROOT.TH1F("charged_pfo_eta", ";#eta;Counts", 50, -2.5, 2.5)
    for v in pfo_vals["Electrons"]: h_denom.Fill(v[1])
    eff_map = {}
    h_stage = {}
    for name in stages:
        h_stage[name] = ROOT.TH1F(name, ";#eta;Counts", 50, -2.5, 2.5)
        for v in pfo_vals["Electrons"]:
            if all(passCut(c, v[0]) for c in stages[name]): h_stage[name].Fill(v[1])
        eff_map[name] = ROOT.TEfficiency(h_stage[name], h_denom).CreateGraph()
    plotEfficiencies(eff_map, f"{PLOT_DIR}/electron_efficiency_vs_eta.png", xlabel="#eta", ylabel="Efficiency")

# ---- Electron and pion distributions, each one after the cuts before it ----
# HCAL fraction: log bins from 1e-4 to 1, plus a first bin for exact zeros
hcal_edges = [3e-5] + [10**(-4 + 0.2*i) for i in range(21)]
dist_vars = {
    "hcal_frac": {"idx": 0, "edges": hcal_edges,                      "cut": hcal_frac_max, "label": "HCAL fraction (first bin = 0)", "logx": True,  "logy": True,  "before": [],              "sel": "all charged PFOs"},
    "rms":       {"idx": 1, "edges": [2.0*i for i in range(51)],      "cut": rms_max,       "label": "shower RMS [mm]",               "logx": False, "logy": False, "before": ["HCAL"],        "sel": "after HCAL frac cut"},
    "sstart":    {"idx": 2, "edges": [0.5*i for i in range(41)],      "cut": sstart_max,    "label": "shower profile start [X0]",     "logx": False, "logy": True,  "before": ["HCAL", "RMS"], "sel": "after HCAL frac + RMS cuts"}
}
sample_labels = {"Electrons": "Electron gun", "Pions": "Pion gun"}

for var in dist_vars:
    v = dist_vars[var]
    edges = v["edges"]
    h = {}
    for s in found:
        h[s] = ROOT.TH1F(f"{s}_{var}", "", len(edges)-1, array('d', edges))
        for vals, eta, truth_e, pdg in pfo_vals[s]:
            if not (e_min <= truth_e < e_max): continue
            if not all(passCut(c, vals) for c in v["before"]): continue
            if vals[v["idx"]] < 0: continue
            h[s].Fill(min(max(vals[v["idx"]], edges[0]*1.01), edges[-1]*0.999))
        if h[s].Integral() > 0: h[s].Scale(1.0/h[s].Integral())

    can = ROOT.TCanvas("can", "can", 800, 600)
    can.SetLeftMargin(0.12)
    can.SetBottomMargin(0.12)
    can.SetRightMargin(0.05)
    can.SetLogx(v["logx"])
    can.SetLogy(v["logy"])
    miny = 1e-4 if v["logy"] else 0
    maxy = (1000 if v["logy"] else 1.6)*max(h[s].GetMaximum() for s in found)
    if maxy <= miny: maxy = 1

    leg = ROOT.TLegend(0.68, 0.72, 0.93, 0.88)
    leg.SetBorderSize(0)
    leg.SetFillStyle(0)
    leg.SetTextSize(0.035)
    for i, s in enumerate(found):
        h[s].SetLineColor(colors[i])
        h[s].SetLineWidth(2)
        h[s].GetXaxis().SetTitle(v["label"])
        h[s].GetYaxis().SetTitle("Fraction of PFOs")
        h[s].GetXaxis().SetTitleSize(0.045)
        h[s].GetYaxis().SetTitleSize(0.045)
        h[s].SetMinimum(miny)
        h[s].SetMaximum(maxy)
        h[s].Draw("hist" if i == 0 else "hist same")
        leg.AddEntry(h[s], sample_labels[s], "l")
    cut_line = ROOT.TLine(v["cut"], miny, v["cut"], maxy)
    cut_line.SetLineStyle(2)
    cut_line.SetLineWidth(2)
    cut_line.SetLineColor(ROOT.kGray+2)
    cut_line.Draw("same")
    leg.AddEntry(cut_line, "cut value", "l")
    leg.Draw()

    text = ROOT.TLatex()
    text.SetNDC()
    text.SetTextSize(0.04)
    text.SetTextFont(62)
    text.DrawLatex(0.15, 0.84, "Muon Collider")
    text.SetTextFont(42)
    text.DrawLatex(0.15, 0.79, "Simulation, no BIB")
    text.DrawLatex(0.15, 0.74, f"Truth E: {e_min}-{e_max} GeV")
    text.SetTextSize(0.03)
    text.DrawLatex(0.15, 0.70, v["sel"])
    can.SaveAs(f"{PLOT_DIR}/{var}_{e_min}_{e_max}.png")
    can.Close()

print(f"\nPlots saved to {PLOT_DIR}")
