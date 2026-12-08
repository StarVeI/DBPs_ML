"""Local inference against the frozen 20-endpoint formation bank."""

import argparse
import hashlib
import json
import math
import sys
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, Lipinski, rdMolDescriptors, rdPartialCharges
from rdkit.Chem.EState.EState import EStateIndices
from rdkit.Chem.MolStandardize import rdMolStandardize

if __package__:
    from . import learning
else:
    import learning

# The frozen joblib objects refer to the original top-level module name.
sys.modules.setdefault("learning", learning)

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "models" / "model_manifest.json"
CONDITION_BRANCH = "condition"
TRANSFER_BRANCH = "transfer"
EXTERNAL_PROPERTIES = ("pKa", "Solubility", "Polarizability")

SMARTS = {
    "C=C": "[CX3]=[CX3]",
    "C#C": "[CX2]#[CX2]",
    "Alcohol_OH": "[OX2H][CX4]",
    "Phenol_OH": "[OX2H][c]",
    "Ether": "[OD2]([#6])[#6]",
    "Aldehyde": "[CX3H1](=O)[#6]",
    "Ketone": "[#6][CX3](=O)[#6]",
    "Carboxylic_Acid": "[CX3](=O)[OX2H1]",
    "Ester": "[CX3](=O)[OX2][#6]",
    "Anhydride": "[CX3](=O)[OX2][CX3](=O)",
    "Peroxide": "[OX2][OX2]",
    "Primary_Amine": "[NX3;H2;!$(N-C=O);!$(N-S(=O)=O)]",
    "Secondary_Amine": "[NX3;H1;!$(N-C=O);!$(N-S(=O)=O)]",
    "Tertiary_Amine": "[NX3;H0;!$(N-C=O);!$(N-S(=O)=O);!$(N=*)]",
    "Amide": "[CX3](=[OX1])[NX3]",
    "Imide": "[NX3]([CX3](=O))[CX3](=O)",
    "Imine": "[CX3]=[NX2]",
    "Nitrile": "[NX1]#[CX2]",
    "Nitro": "[N+](=O)[O-]",
    "Azo": "[#6][NX2]=[NX2][#6]",
    "Hydroxylamine": "[NX3][OX2H]",
    "Thiol": "[SX2H]",
    "Thioether": "[#6][SX2][#6]",
    "Sulfoxide": "[#6][SX3](=[OX1])[#6]",
    "Sulfone": "[#6][SX4](=O)(=O)[#6]",
    "Sulfonic_Acid": "[SX4](=O)(=O)[OX2H]",
    "Thiourea": "[NX3][CX3](=[SX1])[NX3]",
    "Alkyl_Cl": "[CX4][Cl]",
    "Alkyl_Br": "[CX4][Br]",
    "Alkyl_I": "[CX4][I]",
    "Aryl_Cl": "[c][Cl]",
    "Aryl_Br": "[c][Br]",
    "Aryl_I": "[c][I]",
    "Phosphate_Ester": "[PX4](=O)([OX2])([OX2])[OX2][#6]",
    "Phosphonate": "[#6][PX4](=O)([OX2])[OX2]",
    "Epoxide": "[OX2;r3]1[CX4;r3][CX4;r3]1",
    "Lactone": "[CX3;R](=O)[OX2;R]",
    "Lactam": "[CX3;R](=O)[NX3;R]",
    "Enol": "[CX3]=[CX3][OX2H]",
}
QUERIES = {name: Chem.MolFromSmarts(pattern) for name, pattern in SMARTS.items()}
DISINFECTANTS = {
    "chlorine": "Chlorination",
    "chloramine": "Chloramination",
    "chlorine-dioxide": "Chlorine dioxide",
}
CONDITION_FEATURES = {
    "available_disinfectant": "Available_Cl2",
    "precursor_mg_l": "Sample_Con",
    "doc_mg_c_l": "DOC",
    "bromide_mg_l": "Bromide",
    "chloride_mg_l": "Chloride",
    "iodide_mg_l": "Iodide",
    "nitrate": "Nitrate",
    "ammonium": "Ammonium",
    "nitrite": "Nitrite",
    "temperature_c": "Temperature",
    "ph": "pH",
    "time_h": "Time",
}


def canonical_smiles(smiles):
    """Return the non-isomeric, standardized carbon-containing precursor graph."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None or not mol.GetNumAtoms():
        raise ValueError("Invalid or empty SMILES")
    parent = rdMolStandardize.LargestFragmentChooser().choose(mol)
    parent = rdMolStandardize.Uncharger().uncharge(parent)
    if not any(atom.GetAtomicNum() == 6 for atom in parent.GetAtoms()):
        raise ValueError("The standardized precursor must contain carbon")
    return Chem.MolToSmiles(parent, isomericSmiles=False)


def structure_features(graph):
    """Compute the 67 graph descriptors used in the trained 85-feature view."""
    mol = Chem.MolFromSmiles(graph)
    atoms = tuple(mol.GetAtoms())
    molar_mass = Descriptors.MolWt(mol)
    masses = {n: sum(a.GetMass() for a in atoms if a.GetAtomicNum() == n) for n in (6, 7, 8)}
    estate = EStateIndices(mol)
    rdPartialCharges.ComputeGasteigerCharges(mol)
    charges = np.array([float(a.GetProp("_GasteigerCharge")) for a in atoms])
    if not np.isfinite(charges).all() or not np.isfinite(estate).all():
        raise ValueError("The precursor has an undefined frozen graph descriptor")
    values = {
        "molar_mass": molar_mass,
        "Log_P": Crippen.MolLogP(mol),
        "HBD": Lipinski.NumHDonors(mol),
        "HBA": Lipinski.NumHAcceptors(mol),
        "C mass  ratio": 100 * masses[6] / molar_mass,
        "O mass ratio": 100 * masses[8] / molar_mass,
        "N mass ratio": 100 * masses[7] / molar_mass,
        "N/C": masses[7] / masses[6],
        "Aromatic_C": sum(a.GetAtomicNum() == 6 and a.GetIsAromatic() for a in atoms),
        "Alkane_C": sum(a.GetAtomicNum() == 6 and a.GetHybridization() == Chem.HybridizationType.SP3 for a in atoms),
        "HeteroAtom": Lipinski.NumHeteroatoms(mol),
        "Heavy_Halogen": sum(a.GetAtomicNum() in (17, 35, 53) for a in atoms),
        "MaxPosCharge": charges.max(),
        "MinNegCharge": charges.min(),
        "ChargeRange": np.ptp(charges),
        "MaxEState": estate.max(),
        "MinEState": estate.min(),
        "MeanEState": estate.mean(),
        "TPSA": rdMolDescriptors.CalcTPSA(mol),
        "LabuteASA": rdMolDescriptors.CalcLabuteASA(mol),
        "NumAromaticRings": rdMolDescriptors.CalcNumAromaticRings(mol),
        "FractionCSP3": rdMolDescriptors.CalcFractionCSP3(mol),
        "NumRotatableBonds": rdMolDescriptors.CalcNumRotatableBonds(mol),
        "Kappa1": rdMolDescriptors.CalcKappa1(mol),
        "Kappa2": rdMolDescriptors.CalcKappa2(mol),
        "Kappa3": rdMolDescriptors.CalcKappa3(mol),
    }
    values.update({name: len(mol.GetSubstructMatches(q)) for name, q in QUERIES.items()})
    aromatic = [ring for ring in mol.GetRingInfo().AtomRings() if all(atoms[i].GetIsAromatic() for i in ring)]
    values["Heteroaromatic"] = sum(any(atoms[i].GetAtomicNum() != 6 for i in ring) for ring in aromatic)
    values["Activated_Aromatic"] = sum(
        any(
            neighbor.GetIdx() not in ring
            and neighbor.GetAtomicNum() in (7, 8)
            and neighbor.GetFormalCharge() <= 0
            and mol.GetBondBetweenAtoms(i, neighbor.GetIdx()).GetBondType() == Chem.BondType.SINGLE
            for i in ring
            for neighbor in atoms[i].GetNeighbors()
        )
        for ring in aromatic
    )
    return {name: float(np.float32(value)) for name, value in values.items()}


def input_vector(smiles, disinfectant, conditions, properties=None):
    """Build a vector using declared conditions and independent property inputs."""
    if disinfectant not in DISINFECTANTS:
        raise ValueError(f"Disinfectant must be one of {', '.join(DISINFECTANTS)}")
    properties = properties or {}
    if set(conditions) - CONDITION_FEATURES.keys() or set(properties) - set(EXTERNAL_PROPERTIES):
        raise ValueError("Unknown condition or measured-property name")
    for name, value in {**conditions, **properties}.items():
        if value is None:
            continue
        if not math.isfinite(value):
            raise ValueError(f"Nonfinite input: {name}")
        if name not in {"temperature_c", "pKa"} and value < 0:
            raise ValueError(f"Negative input: {name}")
    if conditions.get("ph") is not None and not 0 <= conditions["ph"] <= 14:
        raise ValueError("pH must be in [0, 14]")
    if conditions.get("precursor_mg_l") is not None and conditions["precursor_mg_l"] <= 0:
        raise ValueError("Precursor concentration must be positive")
    graph = canonical_smiles(smiles)
    vector = structure_features(graph)
    vector.update({v: int(k == disinfectant) for k, v in DISINFECTANTS.items()})
    vector.update({field: conditions.get(key) for key, field in CONDITION_FEATURES.items()})
    vector.update({name: properties.get(name) for name in EXTERNAL_PROPERTIES})
    return graph, vector


class FormationBank:
    """Select a branch per endpoint using its frozen precursor membership."""

    def __init__(self, manifest=MANIFEST):
        self.manifest_path = Path(manifest).resolve()
        self.metadata = json.loads(self.manifest_path.read_text(encoding="utf-8"))
        self.models = {}

    def _load(self, endpoint, branch):
        key = endpoint, branch
        if key not in self.models:
            record = self.metadata["endpoints"][endpoint]["models"][branch]
            home = self.manifest_path.parent
            path = (home / record["file"]).resolve()
            if not path.is_relative_to(home):
                raise ValueError("Model path exits the verified bank")
            with path.open("rb") as handle:
                if hashlib.file_digest(handle, "sha256").hexdigest() != record["sha256"]:
                    raise ValueError(f"Frozen model hash mismatch: {endpoint} / {branch}")
            estimator = joblib.load(path)
            if list(estimator.columns) != self.metadata["feature_order"] or estimator.name != record["family"]:
                raise ValueError(f"Frozen model schema mismatch: {endpoint} / {branch}")
            self.models[key] = estimator
        return self.models[key]

    def predict_features(self, graph, features, endpoints=None):
        """Run the selected frozen estimator with an explicitly complete schema."""
        if set(features) != set(self.metadata["feature_order"]):
            raise ValueError("Expected exactly the frozen 85 input feature names")
        graph = canonical_smiles(graph)
        graph_id = hashlib.sha256(graph.encode()).hexdigest()
        frame = pd.DataFrame([features], columns=self.metadata["feature_order"], dtype=float)
        missing = sorted(name for name, value in features.items() if value is None or math.isnan(value))
        result = []
        for endpoint in (self.metadata["endpoints"] if endpoints is None else endpoints):
            item = self.metadata["endpoints"][endpoint]
            seen = graph_id in item["precursor_graph_sha256"]
            branch = CONDITION_BRANCH if seen else TRANSFER_BRANCH
            model = self._load(endpoint, branch)
            raw = float(model.predict(frame)[0])
            if not math.isfinite(raw):
                raise ValueError(f"Frozen model returned a nonfinite prediction: {endpoint}")
            out_of_range = []
            unavailable_bounds = []
            for key, value in features.items():
                if key in missing:
                    continue
                bound = item["marginal_feature_bounds"].get(key)
                if bound is None:
                    unavailable_bounds.append(key)
                elif value < bound[0] - 1e-8 or value > bound[1] + 1e-8:
                    out_of_range.append(key)
            domain = (
                "outside_marginal_range" if out_of_range else
                "incompletely_assessed" if missing or unavailable_bounds else
                "within_marginal_ranges"
            )
            result.append({
                "endpoint": endpoint,
                "branch": "Tweedie" if seen else "Extra Trees",
                "known_precursor_for_endpoint": seen,
                "raw_mol_per_mol": raw,
                "yield_mol_per_mol": max(raw, 0),
                "marginal_domain": domain,
                "outside_features": sorted(out_of_range),
                "missing_features": missing,
                "unavailable_bounds": sorted(unavailable_bounds),
            })
        return result

    def predict_smiles(self, smiles, disinfectant, conditions, properties=None, endpoints=None):
        """Build a molecular feature vector and run the requested endpoint models."""
        graph, vector = input_vector(smiles, disinfectant, conditions, properties)
        return {"canonical_smiles": graph, "predictions": self.predict_features(graph, vector, endpoints)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--smiles", required=True)
    parser.add_argument("--disinfectant", choices=DISINFECTANTS, required=True)
    parser.add_argument("--available-disinfectant", type=float, help="Frozen Available_Cl2 numeric field, using the legacy harmonized basis")
    for name in CONDITION_FEATURES:
        if name != "available_disinfectant":
            parser.add_argument("--" + name.replace("_", "-"), type=float, required=name in {"precursor_mg_l", "ph", "time_h"})
    parser.add_argument("--pka", type=float, help="Independently supplied strongest acidic pKa")
    parser.add_argument("--solubility-g-l", type=float, help="Independently supplied water solubility at pH 7")
    parser.add_argument("--polarizability-a3", type=float, help="Independently supplied polarizability in angstrom cubed")
    parser.add_argument("--endpoint", action="append", help="Repeat to request specific endpoints, or omit for all 20")
    args = parser.parse_args()
    props = {"pKa": args.pka, "Solubility": args.solubility_g_l, "Polarizability": args.polarizability_a3}
    try:
        value = FormationBank().predict_smiles(args.smiles, args.disinfectant,
                                               {key: getattr(args, key) for key in CONDITION_FEATURES}, props, args.endpoint)
    except (KeyError, ValueError) as err:
        parser.error(str(err))
    print(json.dumps(value, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
