python3 scripts/validate_theta_energy_calibration.py \
  --ecal-inputs /data/fmeloni/DataMuC_MAIA_v0/v6/reco/photonGun_E_0_50/ \
  --hcal-inputs /data/fmeloni/DataMuC_MAIA_v0/v6/reco/neutronGun_E_0_50/ \
  --ecal-calibration calib/ecal_theta_energy_calib_v2.11.json \
  --hcal-calibration calib/hadronic_theta_energy_calib.json \
  --hcal-pdg-ids 2112 \
  --plot-dir calib/plots \
  --max-events 1 \
  --output calib/calibration_closure_summary.json
