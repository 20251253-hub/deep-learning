"""Audit the completed GNINA pilot and its native Vina comparator."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolAlign

from docking import ROOT, load_mol, table
from docking_gnina import read_gnina_poses


def read(path):
    with path.open(encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle))


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def contact_rows(cid, mol, receptor_atoms):
    """Minimum heavy-atom distance per contacting residue in the unaligned frame."""
    coords = mol.GetConformer().GetPositions()
    ligand_labels = [f"{a.GetSymbol()}{a.GetIdx()+1}" for a in mol.GetAtoms()]
    rows = []
    for (chain, resname, seqid), atoms in receptor_atoms.items():
        xx = np.asarray([point for name, point in atoms])
        distances = np.linalg.norm(coords[:, None, :] - xx[None, :, :], axis=2)
        i, j = np.unravel_index(np.argmin(distances), distances.shape)
        distance = distances[i, j]
        if distance <= 4:
            rows.append(dict(id=cid, chain=chain, residue=resname, residue_number=seqid,
                             ligand_atom=ligand_labels[i], receptor_atom=atoms[j][0],
                             min_heavy_distance_A=round(float(distance), 3)))
    return sorted(rows, key=lambda r: r["min_heavy_distance_A"])


def audit_pose_identity(run_dir, records, pilot):
    """Revalidate native SDFs; preserve receipts for an earlier, stricter unchecked-stereo comparison."""
    receipts = []
    changed = False
    inputs = {r["id"]: r["smiles"] for r in pilot}
    prior_error = "Docked pose changed input connectivity or stereochemistry"
    for row in records:
        cid = row["id"]
        if row["status"] != "success" and row["error"] != prior_error:
            continue
        pose = run_dir / "poses" / (cid + ".sdf")
        lig = run_dir / "ligands" / (cid + ".sdf")
        try:
            reread = read_gnina_poses(pose, lig)
        except ValueError:
            if row["status"] == "success":
                raise
            continue
        if row["error"] == prior_error:
            log_path = run_dir / "logs" / (cid + ".txt")
            if not log_path.is_file() or "mode |" not in log_path.read_text(encoding="utf-8"):
                raise ValueError(f"Missing GNINA execution log for {cid}")
            receipts.append(dict(id=cid, supplied_smiles=inputs[cid], embedded_smiles=Chem.MolToSmiles(load_mol(lig)),
                                 first_pose_smiles=Chem.MolToSmiles(load_mol(pose)), prior_error=prior_error,
                                 input_graph_and_all_specified_stereo_match=1, pose_sha256=digest(pose)))
            row.update(reread, error="", pose_sha256=digest(pose))
            changed = True
    if changed:
        table(run_dir / "pose_identity_recheck.csv", receipts)
        table(run_dir / "scores.csv", records)


def audit(run_dir, pilot_path):
    pilot = read(pilot_path)
    ids = [r["id"] for r in pilot]
    if len(ids) != len(set(ids)):
        raise ValueError("Duplicate pilot input IDs")
    settings = json.loads((run_dir / "gnina_protocol.json").read_text())
    receptor = run_dir / "inputs/2ILT_A_NAP_W1010.pdbqt"
    if digest(receptor) != settings["receptor_sha256"]:
        raise ValueError("Accepted GNINA receptor differs from frozen protocol")
    extra = run_dir.resolve() != ROOT.resolve()
    if extra:
        if settings != json.loads((ROOT / "gnina_protocol.json").read_text()):
            raise ValueError("Supplemental protocol differs from primary")
        primary = read(Path("experiment/selection/pilot.csv"))
        if set(ids) & {r["id"] for r in primary} or {r["smiles"] for r in pilot} & {r["smiles"] for r in primary}:
            raise ValueError("Supplemental batch overlaps with primary")
    native = load_mol(run_dir / "inputs/NN1_observed.sdf")
    receptor_atoms = {}
    for line in (run_dir / "inputs/2ILT.pdb").read_text().splitlines():
        if not line.startswith(("ATOM  ", "HETATM")) or line[21] != "A" or line[76:78].strip() in {"H", "D"}:
            continue
        res = line[17:20].strip()
        num = int(line[22:26])
        if not line.startswith("ATOM") and (res, num) not in {("NAP", 901), ("HOH", 1010)}:
            continue
        xyz = [float(line[start:start+8]) for start in [30, 38, 46]]
        receptor_atoms.setdefault((line[21], res, num), []).append((line[12:16].strip(), xyz))
    contacts = contact_rows("NN1_crystal", native, receptor_atoms)
    timings = []
    ligand_states = []
    for candidate in pilot:
        input_mol = Chem.MolFromSmiles(candidate["smiles"])
        # Input SMILES can leave a stereocentre undefined. The docked SDF then
        # represents one generated stereoisomer rather than an ensemble.
        unassigned = [i + 1 for i, label in Chem.FindMolChiralCenters(
            input_mol, includeUnassigned=True, useLegacyImplementation=False) if label == "?"]
        saved = run_dir / "ligands" / (candidate["id"] + ".sdf")
        embedded = load_mol(saved) if saved.is_file() else None
        ligand_states.append(dict(id=candidate["id"], input_smiles=candidate["smiles"],
                                  formal_charge=Chem.GetFormalCharge(input_mol),
                                  n_unassigned_tetrahedral_centres=len(unassigned),
                                  unassigned_input_atom_indices_1based="|".join(map(str, unassigned)),
                                  embedded_isomeric_smiles=Chem.MolToSmiles(embedded) if embedded is not None else ""))
    summary = {"pilot_input_sha256": digest(pilot_path), "receptor_sha256": digest(receptor),
               "attempt_history": "experiment/docking/redock_attempts/protocol_decision.md", "engines": {}}
    if extra:
        control_fields = ["affinity", "cnn_pose_score", "cnn_affinity", "top1_symmetry_rmsd_A", "nposes", "pass"]
        primary_control = read(ROOT / "redock.csv")[0]
        other_control = read(run_dir / "redock.csv")[0]
        deltas = {field: abs(float(primary_control[field]) - float(other_control[field])) for field in control_fields}
        if any(value > 1e-4 for value in deltas.values()):
            raise ValueError("Independent guest control differs from primary")
        summary["independent_guest_control"] = dict(
            absolute_differences=deltas,
            all_native_pose_bytes_identical=digest(Path(primary_control["pose_sdf"])) == digest(Path(other_control["pose_sdf"])),
        )
    engines = [("GNINA", False)] if extra else [("GNINA", False), ("AutoDock Vina", True)]
    for engine, baseline in engines:
        tag = "vina_" if baseline else ""
        controls = read(run_dir / (tag + "redock.csv"))
        records = read(run_dir / (tag + "scores.csv"))
        if len(controls) != 1 or controls[0]["pass"] != "1":
            raise ValueError(f"{engine} NN1 gate failed")
        control = controls[0]
        gate = rdMolAlign.CalcRMS(load_mol(Path(control["pose_sdf"])), native)
        if gate > 2.0 or abs(gate - float(control["top1_symmetry_rmsd_A"])) > 0.0001:
            raise ValueError(f"{engine} NN1 RMSD mismatch")
        if [r["id"] for r in records] != ids:
            raise ValueError(f"{engine} pilot ID coverage mismatch")
        if not baseline:
            audit_pose_identity(run_dir, records, pilot)
        failed = []
        for row in [control] + records:
            elapsed = float(row["elapsed_s"])
            if elapsed < 0:
                raise ValueError("Negative elapsed time")
            timings.append(dict(engine=engine, id=row["id"], stage="redock" if row is control else "pilot",
                                status=row["status"], elapsed_s=elapsed))
            score_column = "vina_kcal_mol" if baseline else "affinity"
            if row["status"] == "failed":
                if any([row[score_column], row["pose_sdf"]]) or not row["error"]:
                    raise ValueError(f"Inconsistent failure row {row['id']}")
                failed.append(row["id"])
                continue
            if row["status"] != "success":
                raise ValueError(f"Unknown status {row['status']}")
            pose_file = Path(row["pose_sdf"])
            mols = list(Chem.SDMolSupplier(str(pose_file), removeHs=True))
            if not mols or not all(mols) or len(mols) != int(row["nposes"]):
                raise ValueError(f"Pose count mismatch {row['id']}")
            energy_prop = "vina_kcal_mol" if baseline else "minimizedAffinity"
            if abs(mols[0].GetDoubleProp(energy_prop) - float(row[score_column])) > 1e-6:
                raise ValueError(f"First pose score mismatch {row['id']}")
            if not baseline:
                if row.get("pose_sha256") and digest(pose_file) != row["pose_sha256"]:
                    raise ValueError(f"Pose hash mismatch {row['id']}")
                cnn = [m.GetDoubleProp("CNNscore") for m in mols]
                if cnn[0] != max(cnn) or abs(cnn[0] - float(row["cnn_pose_score"])) > 1e-6:
                    raise ValueError(f"CNN pose order or score mismatch {row['id']}")
                contacts.extend(contact_rows(row["id"], mols[0], receptor_atoms))
        summary["engines"][engine] = dict(redock_rmsd_A=round(gate, 4), inputs=len(ids),
                                          successful=len(ids)-len(failed), failed_ids=failed,
                                          pilot_ligand_seconds=round(sum(float(r["elapsed_s"]) for r in records), 3))
    table(run_dir / "timing.csv", timings)
    table(run_dir / "top_pose_contacts.csv", contacts)
    table(run_dir / "ligand_states.csv", ligand_states)
    (run_dir / "verification.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, default=ROOT)
    parser.add_argument("--candidates", type=Path, default=Path("experiment/selection/pilot.csv"))
    arguments = parser.parse_args()
    audit(arguments.run_dir, arguments.candidates)
