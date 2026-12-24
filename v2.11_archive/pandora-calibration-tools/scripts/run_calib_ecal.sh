python3 scripts/make_ecal_theta_energy_calibration.py \
  --inputs /data/fmeloni/DataMuC_MAIA_v0/v6/reco/photonGun_E_* \
  --theta-bins 0,0.35,0.7,1.05,1.4,1.75,2.1,2.45,2.8,3.14159 \
  --energy-bins 0,5,10,20,50,100,200,500,1000,5000 \
  --pdg-ids 22 \
  --energy-basis em \
  --ecal-to-em-gev 1.02373335516 \
  --output calib/ecal_theta_energy_calib.json
  #--ecal-barrel-collection EcalBarrelCollectionConed \
  #--ecal-endcap-collection EcalEndcapCollectionConed \
  #--inputs /scratch/trholmes/mucol/v2.11/reco/photonGun_E_* \
