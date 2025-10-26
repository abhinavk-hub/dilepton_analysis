import uproot
import awkward as ak
import numpy as np
import argparse

def invariant_mass(pt1, eta1, phi1, pt2, eta2, phi2):
    return np.sqrt(2*pt1*pt2*(np.cosh(eta1-eta2)-np.cos(phi1-phi2)))

parser = argparse.ArgumentParser(description="Simple dilepton analysis")
parser.add_argument("-r","--input",nargs="+", help="Input ROOT files")
parser.add_argument("-o", "--output", default="out.txt", help="Output txt file")
args = parser.parse_args()

input_file = args.input
output_file = args.output

with open(output_file, "w") as fout:
    if "/store/mc/" in input_file:
        fout.write("lep1_pt lep1_eta lep1_phi lep1_mass lep1_charge lep1_id lep1_iso "
                   "lep2_pt lep2_eta lep2_phi lep2_mass lep2_charge lep2_id lep2_iso "
                   "n_jets HT ST MET inv_mass channel "
                   "genWeight pu_mc Ngen\n")
    else:
        fout.write("lep1_pt lep1_eta lep1_phi lep1_mass lep1_charge lep1_id lep1_iso "
                   "lep2_pt lep2_eta lep2_phi lep2_mass lep2_charge lep2_id lep2_iso "
                   "n_jets HT ST MET inv_mass channel \n")
    for f in input_file:
        tree = uproot.open(f + ":Events")

        electrons = ak.zip({
            "pt": tree["Electron_pt"].array(),
            "eta": tree["Electron_eta"].array(),
            "phi": tree["Electron_phi"].array(),
            "mass": tree["Electron_mass"].array(),
            "charge": tree["Electron_charge"].array(),
            "Id": tree["Electron_cutBased"].array(),
            "isoe": tree["Electron_miniPFRelIso_all"].array(),
        })

        muons = ak.zip({
            "pt": tree["Muon_pt"].array(),
            "eta": tree["Muon_eta"].array(),
            "phi": tree["Muon_phi"].array(),
            "mass": tree["Muon_mass"].array(),
            "charge": tree["Muon_charge"].array(),
            "tight": tree["Muon_tightId"].array(),
            "isom": tree["Muon_miniPFRelIso_all"].array(),
        })

        jets = ak.zip({
            "pt": tree["Jet_pt"].array(),
            "eta": tree["Jet_eta"].array(),
            "phi": tree["Jet_phi"].array(),
            "mass": tree["Jet_mass"].array(),
            "btag": tree["Jet_btagDeepFlavB"].array(),
            "jetId": tree["Jet_jetId"].array(),
        })

        MET = ak.zip({
            "pt": tree["PuppiMET_pt"].array(),
            "phi": tree["PuppiMET_phi"].array(),
        })
        
        TRI = ak.zip({
            "eetri": tree["HLT_Ele23_Ele12_CaloIdL_TrackIdL_IsoVL"].array(),
            "mmtri": tree["HLT_Mu17_TrkIsoVVL_Mu8_TrkIsoVVL"].array(),
            "emtri": tree["HLT_Mu8_TrkIsoVVL_Ele23_CaloIdL_TrackIdL_IsoVL"].array(),
            "metri": tree["HLT_Mu23_TrkIsoVVL_Ele12_CaloIdL_TrackIdL_IsoVL"].array(),
        })
        
        if "/store/mc/" in input_file:
            genWeight = tree["genWeight"].array()
            pu_mc = tree["Pileup_nTrueInt"].array()
            Ngen = np.sum(genWeight)
        
        for i, (ele, mu, j, met, tri) in enumerate(zip(electrons, muons, jets, MET, TRI)):
            if tri.mmtri == True:
                if len(mu) >=2 and len(ele) ==0:
                    mu1, mu2 = mu[0], mu[1]
                    if mu1.tight and mu1.isom < 0.1 and mu1.pt > 30 and mu2.tight and mu2.isom < 0.1 and mu2.pt > 30 and abs(mu1.eta) < 2.4 and abs(mu2.eta) < 2.4:
                        bt = sum([1 for jet in j if (jet.btag > 0.8484 and jet.pt > 35 and abs(jet.eta) < 2.4 and jet.jetId >= 1)])
                        if bt == 0:
                            mass_mm = invariant_mass(mu1.pt, mu1.eta, mu1.phi, mu2.pt, mu2.eta, mu2.phi)
                            sum_jpt = sum([jet.pt for jet in j if (jet.pt > 35 and abs(jet.eta) < 2.4 and jet.jetId >= 1)])
                            sum_pt = sum_jpt + mu1.pt + mu2.pt
                            if "/store/mc/" in input_file:
                                line = (f"{mu1.pt} {mu1.eta} {mu1.phi} {mu1.mass} {mu1.charge} {mu1.tight} {mu1.isom} "
                                        f"{mu2.pt} {mu2.eta} {mu2.phi} {mu2.mass} {mu2.charge} {mu2.tight} {mu2.isom} "
                                        f"{len(j)} {sum_jpt} {sum_pt} {met.pt} {mass_mm} mm "
                                        f"{genWeight[i]} {pu_mc[i]} {Ngen}\n")
                                fout.write(line)
                            else:
                                line = (f"{mu1.pt} {mu1.eta} {mu1.phi} {mu1.mass} {mu1.charge} {mu1.tight} {mu1.isom} "
                                        f"{mu2.pt} {mu2.eta} {mu2.phi} {mu2.mass} {mu2.charge} {mu2.tight} {mu2.isom} "
                                        f"{len(j)} {sum_jpt} {sum_pt} {met.pt} {mass_mm} mm\n")
                                fout.write(line)
                elif len(mu) >=2 and len(ele) >=1:
                    ele1, mu1, mu2 = ele[0], mu[0], mu[1]
                    if ele1.Id >=4 and ele1.isoe < 0.1 and ele1.pt > 30 and mu1.tight and mu1.isom < 0.1 and mu1.pt > 30 and mu2.tight and mu2.isom < 0.1 and mu2.pt > 30 and abs(ele1.eta) < 2.4 and abs(mu1.eta) < 2.4 and abs(mu2.eta) < 2.4:
                        if mu2.pt > ele1.pt:
                            bt = sum([1 for jet in j if (jet.btag > 0.8484 and jet.pt > 35 and abs(jet.eta) < 2.4 and jet.jetId >= 1)])
                            if bt == 0:
                                mass_mm = invariant_mass(mu1.pt, mu1.eta, mu1.phi, mu2.pt, mu2.eta, mu2.phi)
                                sum_jpt = sum([jet.pt for jet in j if (jet.pt > 35 and abs(jet.eta) < 2.4 and jet.jetId >= 1)])
                                sum_pt = sum_jpt + mu1.pt + mu2.pt
                                if "/store/mc/" in input_file:
                                    line = (f"{mu1.pt} {mu1.eta} {mu1.phi} {mu1.mass} {mu1.charge} {mu1.tight} {mu1.isom} "
                                            f"{mu2.pt} {mu2.eta} {mu2.phi} {mu2.mass} {mu2.charge} {mu2.tight} {mu2.isom} "
                                            f"{len(j)} {sum_jpt} {sum_pt} {met.pt} {mass_mm} mm "
                                            f"{genWeight[i]} {pu_mc[i]} {Ngen}\n")
                                    fout.write(line)
                                else:
                                    line = (f"{mu1.pt} {mu1.eta} {mu1.phi} {mu1.mass} {mu1.charge} {mu1.tight} {mu1.isom} "
                                            f"{mu2.pt} {mu2.eta} {mu2.phi} {mu2.mass} {mu2.charge} {mu2.tight} {mu2.isom} "
                                            f"{len(j)} {sum_jpt} {sum_pt} {met.pt} {mass_mm} mm\n")
                                    fout.write(line)
                    elif mu1.tight and mu1.isom < 0.1 and mu1.pt > 30 and mu2.tight and mu2.isom < 0.1 and mu2.pt > 30 and abs(mu1.eta) < 2.4 and abs(mu2.eta) < 2.4:
                        bt = sum([1 for jet in j if (jet.btag > 0.8484 and jet.pt > 35 and abs(jet.eta) < 2.4 and jet.jetId >= 1)])
                        if bt == 0:
                            mass_mm = invariant_mass(mu1.pt, mu1.eta, mu1.phi, mu2.pt, mu2.eta, mu2.phi)
                            sum_jpt = sum([jet.pt for jet in j if (jet.pt > 35 and abs(jet.eta) < 2.4 and jet.jetId >= 1)])
                            sum_pt = sum_jpt + mu1.pt + mu2.pt
                            if "/store/mc/" in input_file:
                                line = (f"{mu1.pt} {mu1.eta} {mu1.phi} {mu1.mass} {mu1.charge} {mu1.tight} {mu1.isom} "
                                        f"{mu2.pt} {mu2.eta} {mu2.phi} {mu2.mass} {mu2.charge} {mu2.tight} {mu2.isom} "
                                        f"{len(j)} {sum_jpt} {sum_pt} {met.pt} {mass_mm} mm "
                                        f"{genWeight[i]} {pu_mc[i]} {Ngen}\n")
                                fout.write(line)
                            else:
                                line = (f"{mu1.pt} {mu1.eta} {mu1.phi} {mu1.mass} {mu1.charge} {mu1.tight} {mu1.isom} "
                                        f"{mu2.pt} {mu2.eta} {mu2.phi} {mu2.mass} {mu2.charge} {mu2.tight} {mu2.isom} "
                                        f"{len(j)} {sum_jpt} {sum_pt} {met.pt} {mass_mm} mm\n")
                                fout.write(line)                    
