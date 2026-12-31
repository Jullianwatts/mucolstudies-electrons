# Run this in the v3.3 container, from /scratch/jwatts/mucol/v3.3/pandora-calibration-tools
# Checks which flat hadronic factors make the pion response flat vs HCal fraction in v3.3
# Usage: python3 scripts/checkFlatFactors.py
import glob
import math
import os
import ROOT
from calibration_lib import find_single_primary, get_best_cluster, get_cluster_energy_split, iter_events, require_collection

ROOT.gROOT.SetBatch(True)
ROOT.gStyle.SetOptStat(0)

base = "/scratch/jwatts/mucol/v3.3/reco"
plot_dir = "calib/plots"

# ECal factor, HCal factor
factors = {
    "old": [1.38, 1.25],
    "new": [1.371, 0.902]
}

colors = {
    "old": ROOT.TColor.GetColor("#F65866"),    # Pink
    "new": ROOT.TColor.GetColor("#0E81C4")     # Light Blue
}

# Slices in true energy (GeV)
energy_slices = {
    "10 GeV":  [5, 15],
    "50 GeV":  [40, 60],
    "200 GeV": [150, 250]
}

events = {s: [] for s in energy_slices}    # [true E, ECal E, HCal E]

for name in ["pionGun_0_50", "pionGun_50_250"]:

    files = sorted(glob.glob(f"{base}/{name}/{name}_reco_*.edm4hep.root"))
    print(f"{name}: {len(files)} files", flush=True)

    for event in iter_events(files, "edm4hep", ["MCParticles", "PandoraClusters"]):

        mcp = find_single_primary(require_collection(event, "MCParticles"), [211], 2.45, False)
        cluster = get_best_cluster(event, "PandoraClusters")
        if mcp is None or cluster is None: continue

        total_E, ecal_E, hcal_E, has_split = get_cluster_energy_split(cluster)
        if not has_split or ecal_E + hcal_E <= 0: continue

        # Same fit range as the v2.11 slides: HCal fraction from 0.1 to 1
        if hcal_E/(ecal_E + hcal_E) < 0.1: continue

        for s in energy_slices:
            if energy_slices[s][0] <= mcp.getEnergy() < energy_slices[s][1]:
                events[s].append([mcp.getEnergy(), ecal_E, hcal_E])

# Straight line fit: response = const + linear*(HCal fraction)
def fitLine(x, y):
    n = len(x)
    mean_x = sum(x)/n
    mean_y = sum(y)/n
    sxx = sum((a - mean_x)**2 for a in x)
    linear = sum((a - mean_x)*(b - mean_y) for a, b in zip(x, y))/sxx
    const = mean_y - linear*mean_x
    variance = sum((b - const - linear*a)**2 for a, b in zip(x, y))/(n - 2)
    return const, linear, math.sqrt(variance/sxx)

# One canvas for response vs HCal fraction, one for the response itself, one pad per energy slice
os.makedirs(plot_dir, exist_ok=True)
can_slope = ROOT.TCanvas("can_slope", "", 1800, 600)
can_response = ROOT.TCanvas("can_response", "", 1800, 600)
can_slope.Divide(3, 1)
can_response.Divide(3, 1)
keep = []    # stops ROOT from deleting plots before they are saved

print(f"\n{'Slice':<8} | {'Factors':<18} | {'Events':<6} | {'Const':<6} | {'Linear (slope)':<16} | {'Median':<6} | {'Width/median':<12}")

for i, s in enumerate(energy_slices):

    leg_slope = ROOT.TLegend(0.16, 0.76, 0.93, 0.88)
    leg_response = ROOT.TLegend(0.16, 0.76, 0.93, 0.88)
    hists = {}

    for f in factors:

        ecal_factor, hcal_factor = factors[f]
        fraction = [h/(e + h) for t, e, h in events[s]]
        response = [(ecal_factor*e + hcal_factor*h)/t for t, e, h in events[s]]
        n = len(response)
        const, linear, error = fitLine(fraction, response)

        # Width is half of the range that holds the middle 68% of events
        ordered = sorted(response)
        median = ordered[n//2]
        width = (ordered[int(0.84*n)] - ordered[int(0.16*n)])/2

        label = f"{f} ({ecal_factor}/{hcal_factor})"
        slope = f"{linear:.3f} +- {error:.3f}"
        print(f"{s:<8} | {label:<18} | {n:<6} | {const:<6.3f} | {slope:<16} | {median:<6.3f} | {width/median:<12.3f}")

        # Average response in bins of HCal fraction, with the fitted line
        prof = ROOT.TProfile(f"prof_{i}_{f}", f"{s} pions;HCal energy fraction;E / E_{{true}}", 9, 0.1, 1.0001)
        hist = ROOT.TH1F(f"hist_{i}_{f}", f"{s} pions;E / E_{{true}};Fraction of events", 40, 0, 2)
        for x, y in zip(fraction, response):
            prof.Fill(x, y)
            hist.Fill(y)
        hist.Scale(1/n)
        hists[f] = hist

        for h in [prof, hist]:
            h.SetLineColor(colors[f])
            h.SetMarkerColor(colors[f])
            h.SetMarkerStyle(20)
            h.SetLineWidth(2)

        can_slope.cd(i + 1)
        ROOT.gPad.SetLeftMargin(0.13)
        prof.SetMinimum(0.5)
        prof.SetMaximum(1.6)
        prof.Draw("E" if f == "old" else "E same")
        line = ROOT.TLine(0.1, const + 0.1*linear, 1, const + linear)
        line.SetLineColor(colors[f])
        line.SetLineWidth(2)
        line.Draw()
        leg_slope.AddEntry(prof, f"{label}: slope {linear:.3f} #pm {error:.3f}", "lp")
        leg_response.AddEntry(hist, f"{label}: width/median {width/median:.3f}", "l")
        keep += [prof, hist, line]

    # Dashed line at 1 = perfect response
    one = ROOT.TLine(0.1, 1, 1, 1)
    one.SetLineStyle(2)
    one.Draw()

    can_response.cd(i + 1)
    ROOT.gPad.SetLeftMargin(0.13)
    hists["old"].SetMaximum(1.5*max(hists[f].GetMaximum() for f in hists))
    hists["old"].Draw("hist")
    hists["new"].Draw("hist same")

    for can, leg in [[can_slope, leg_slope], [can_response, leg_response]]:
        can.cd(i + 1)
        leg.SetBorderSize(0)
        leg.SetFillStyle(0)
        leg.Draw()
        keep += [leg]
    keep += [one]

can_slope.SaveAs(f"{plot_dir}/flatFactors_slope.png")
can_response.SaveAs(f"{plot_dir}/flatFactors_response.png")
