python3 scripts/make_hcal_theta_energy_calibration.py \
  --inputs /futurecolliders/gpenn/v8_pions/noBIB_hadCalibrations/ \
  --recursive \
  --energy-source clusters \
  --cluster-collection PandoraClusters \
  --skip-missing-subdet-split \
  --hcal-fraction-min 0.1 \
  --energy-basis hadronic \
  --ecal-to-had-gev 1.38 \
  --hcal-to-had-gev 1.25 \
  --theta-bins 0,0.35,0.7,1.05,1.4,1.75,2.1,2.45,2.8,3.14159 \
  --energy-bins 0,5,10,20,50,100,200,500,1000,5000 \
  --pdg-ids 211 \
  --output calib/hadronic_theta_energy_calib_pions.json
  #--ecal-to-had-gev 1.24223718397 \
  #--hcal-to-had-gev 1.01799349172 \
  #--inputs /data/fmeloni/DataMuC_MAIA_v0/v6/reco/neutronGun_E_*/ \



#python3 scripts/make_hcal_theta_energy_calibration.py \
#  --inputs /data/fmeloni/DataMuC_MAIA_v0/v6/reco/neutronGun_E_*/ \
#  --theta-bins 0,0.35,0.7,1.05,1.4,1.75,2.1,2.45,2.8,3.14159 \
#  --energy-bins 0,5,10,20,50,100,200,500,1000,5000 \
#  --pdg-ids 2112 \
#  --ecal-calibration calib/ecal_theta_energy_calib.json \
#  --output calib/hcal_theta_energy_calib.json \
#  --hcal-energy-axis measured 
#  #--hcal-barrel-collection HcalBarrelCollectionConed \
#  #--hcal-endcap-collection HcalEndcapCollectionConed \
