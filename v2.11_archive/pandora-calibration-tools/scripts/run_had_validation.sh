python3 scripts/validate_theta_energy_calibration.py \
  --inputs /futurecolliders/gpenn/v8_pions/noBIB_hadCalibrations/ \
  --recursive \
  --energy-source clusters \
  --cluster-collection PandoraClusters \
  --skip-missing-subdet-split \
  --hadronic-calibration calib/hadronic_theta_energy_calib_pions.json \
  --plot-dir calib/plots \
  --max-events 1 \
  --output calib/hadronic_closure_summary.json
  #--inputs /data/fmeloni/DataMuC_MAIA_v0/v6/reco/neutronGun_E_*/ \

