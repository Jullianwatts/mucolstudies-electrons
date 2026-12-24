import os
import glob
import json
import math
import statistics
import ROOT
from array import array
from pyLCIO import IOIMPL
from plotHelper import colors

# Photon reco samples used to derive the ECAL table
input_dirs = [
    "/data/fmeloni/DataMuC_MAIA_v0/v6/reco/photonGun_E_0_50",
    "/data/fmeloni/DataMuC_MAIA_v0/v6/reco/photonGun_E_50_250",
    "/data/fmeloni/DataMuC_MAIA_v0/v6/reco/photonGun_E_250_1000",
    "/data/fmeloni/DataMuC_MAIA_v0/v6/reco/photonGun_E_1000_5000",
    "/scratch/jwatts/mucol/v2.11/reco_v2/photonGun_transitionRegion"
]
files_per_dir = 400   # raise for more statistics, lower to run faster

table_file = "calib/ecal_theta_energy_calib_final.json"

# Same selection as the ECAL table training
ecal_to_em = 1.02373335516
ecal_fraction_min = 0.7
eta_max = 2.436

with open(table_file) as f:
    table = json.load(f)

theta_edges = table["theta_edges"]
energy_edges = table["energy_edges"]
n_theta = len(theta_edges) - 1
n_energy = len(energy_edges) - 1

def find_bin(edges, value):
    for i in range(len(edges) - 1):
        if edges[i] <= value < edges[i + 1]:
            return i
    return -1

def lookup(theta, energy):
    i_theta = find_bin(theta_edges, theta)
    i_energy = find_bin(energy_edges, energy)
    if i_theta < 0 or i_energy < 0:
        return 1.0
    return table["scales"][i_theta * n_energy + i_energy]

# One list of responses per theta bin
flat_response = [[] for i in range(n_theta)]
corr_response = [[] for i in range(n_theta)]

files = []
for d in input_dirs:
    dir_files = sorted(glob.glob(os.path.join(d, "**", "*.slcio"), recursive=True))
    files += dir_files[:files_per_dir]
    print(f"{d}: using {len(dir_files[:files_per_dir])} of {len(dir_files)} files")

reader = IOIMPL.LCFactory.getInstance().createLCReader()
reader.setReadCollectionNames(["MCParticle", "PandoraClusters"])

event_count = 0
used_count = 0

for file_path in files:

    reader.open(file_path)

    for event in reader:

        event_count += 1

        # Truth photon
        photon = None
        for mcp in event.getCollection("MCParticle"):
            if mcp.getGeneratorStatus() != 1 or abs(mcp.getPDG()) != 22:
                continue
            if photon is None or mcp.getEnergy() > photon.getEnergy():
                photon = mcp
        if photon is None:
            continue

        p = photon.getMomentum()
        p_mag = math.sqrt(p[0]**2 + p[1]**2 + p[2]**2)
        if p_mag <= 0:
            continue
        theta = math.acos(max(-1.0, min(1.0, p[2] / p_mag)))
        if abs(-math.log(math.tan(theta / 2))) > eta_max:
            continue

        # Leading (highest energy) Pandora cluster
        try:
            clusters = event.getCollection("PandoraClusters")
        except:
            continue
        if clusters.getNumberOfElements() == 0:
            continue
        cluster = max(clusters, key=lambda c: c.getEnergy())

        sub = cluster.getSubdetectorEnergies()
        if len(sub) < 2:
            continue
        e_ecal = sub[0]
        e_hcal = sub[1]
        if e_ecal <= 0 or e_ecal / (e_ecal + e_hcal) < ecal_fraction_min:
            continue

        # Flat factor only, then flat factor + theta-energy correction
        e_flat = e_ecal * ecal_to_em
        e_corr = e_flat * lookup(theta, e_flat)

        i_theta = find_bin(theta_edges, theta)
        if i_theta < 0:
            continue

        flat_response[i_theta].append(e_flat / photon.getEnergy())
        corr_response[i_theta].append(e_corr / photon.getEnergy())
        used_count += 1

    reader.close()
    print(f"Done {file_path}")

print(f"\n({event_count} EVENTS, {used_count} PHOTONS USED)\n")

# Median response in each theta bin
h_flat = ROOT.TH1F("h_flat", "", n_theta, array('d', theta_edges))
h_corr = ROOT.TH1F("h_corr", "", n_theta, array('d', theta_edges))

print(f"{'Theta bin':<15} | {'N':<8} | {'Flat':<8} | {'Corrected':<8}")
for i in range(n_theta):
    if len(flat_response[i]) == 0:
        continue
    flat_median = statistics.median(flat_response[i])
    corr_median = statistics.median(corr_response[i])
    h_flat.SetBinContent(i + 1, flat_median)
    h_corr.SetBinContent(i + 1, corr_median)
    print(f"{theta_edges[i]:.2f}-{theta_edges[i+1]:.2f}{'':<5} | {len(flat_response[i]):<8} | {flat_median:<8.3f} | {corr_median:<8.3f}")

# Plot
ROOT.gROOT.SetBatch(True)
ROOT.gStyle.SetOptStat(0)

can = ROOT.TCanvas("can", "can", 900, 600)
can.SetLeftMargin(0.12)
can.SetBottomMargin(0.12)
can.SetTopMargin(0.08)
can.SetRightMargin(0.05)

h_flat.SetLineColor(colors[3])   # Pink
h_flat.SetLineWidth(3)
h_flat.SetLineStyle(2)
h_corr.SetLineColor(colors[1])   # Dark Blue
h_corr.SetLineWidth(3)

h_flat.GetXaxis().SetTitle("#theta [rad]")
h_flat.GetYaxis().SetTitle("Median E_{reco} / E_{true}")
h_flat.GetXaxis().SetTitleSize(0.045)
h_flat.GetYaxis().SetTitleSize(0.045)
h_flat.GetXaxis().SetLabelSize(0.04)
h_flat.GetYaxis().SetLabelSize(0.04)
h_flat.SetMinimum(0.75)
h_flat.SetMaximum(1.15)

h_flat.Draw("hist")
h_corr.Draw("hist same")

line = ROOT.TLine()
line.SetLineStyle(3)
line.SetLineColor(ROOT.kGray + 1)
line.DrawLine(theta_edges[0], 1.0, theta_edges[-1], 1.0)

leg = ROOT.TLegend(0.48, 0.72, 0.93, 0.88)
leg.SetBorderSize(0)
leg.SetFillStyle(0)
leg.SetTextSize(0.035)
leg.AddEntry(h_flat, "Flat factor only", "l")
leg.AddEntry(h_corr, "Flat factor + #theta-E correction", "l")
leg.Draw()

text = ROOT.TLatex()
text.SetNDC()
text.SetTextSize(0.04)
text.SetTextFont(62)
text.DrawLatex(0.15, 0.93, "Muon Collider")
text.SetTextFont(42)
text.DrawLatex(0.38, 0.93, "Simulation, no BIB, photons")

concept_text = ROOT.TLatex()
concept_text.SetNDC()
concept_text.SetTextAlign(31)
concept_text.SetTextSize(0.035)
concept_text.SetTextFont(42)
concept_text.DrawLatex(0.94, 0.93, "MAIA Detector Concept")

can.SaveAs("photon_response_vs_theta.svg")
can.SaveAs("photon_response_vs_theta.png")
can.Close()
