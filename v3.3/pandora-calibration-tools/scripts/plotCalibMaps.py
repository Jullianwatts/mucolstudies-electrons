import os
from array import array

import ROOT
from calibration_lib import load_table_json

ROOT.gROOT.SetBatch(True)
ROOT.gStyle.SetOptStat(0)

plot_dir = "calib/plots"

tables = {
    "ecal":     "calib/ecal_theta_energy_calib.json",
    "hadronic": "calib/hadronic_theta_energy_calib.json"
}

os.makedirs(plot_dir, exist_ok=True)

for name in tables:

    table = load_table_json(tables[name])
    theta_edges = array("d", table.theta_edges)
    energy_edges = array("d", table.energy_edges)
    n_theta = len(theta_edges) - 1
    n_energy = len(energy_edges) - 1

    # One map of the correction factors, one of the events per bin
    maps = {
        "scale": [table.scales, "calibration scale"],
        "count": [table.counts, "calibration bin counts"]
    }

    for m in maps:

        values, title = maps[m]
        h = ROOT.TH2F(f"{name}_{m}_map", f"{name.upper()} {title};theta [rad];energy [GeV]",
                      n_theta, theta_edges, n_energy, energy_edges)

        for i in range(n_theta):
            for j in range(n_energy):
                h.SetBinContent(i + 1, j + 1, values[i*n_energy + j])

        # Original plot, then the same map with a log energy axis
        for suffix in ["", "_log"]:
            can = ROOT.TCanvas(f"c_{name}_{m}{suffix}", "", 900, 700)
            can.SetRightMargin(0.15)
            if m == "count": can.SetLogz()
            if suffix == "_log":
                can.SetLogy()
                h.SetContour(99)    # smoother colors so small corrections show
            h.DrawCopy("COLZ")
            can.SaveAs(f"{plot_dir}/{name}_{m}_map{suffix}.png")
            can.Close()
