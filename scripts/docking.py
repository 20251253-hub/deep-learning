"""Prepare 2ILT, redock NN1 and run a gated AutoDock Vina comparator.

Run from the repository root. The Windows Vina executable is installed separately.
"""
import argparse
import csv
import hashlib
import importlib.metadata
import json
import subprocess
import tempfile
import time
import urllib.request
from pathlib import Path

import numpy as np
from meeko import MoleculePreparation, PDBQTMolecule, PDBQTWriterLegacy, RDKitMolCreate
from openbabel import openbabel as ob
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolAlign


ROOT = Path("experiment/docking")
INPUT = ROOT / "inputs"
SEED = 20261203
SIZE = 22
SOURCES = {
    "2ILT.cif": "https://files.rcsb.org/download/2ILT.cif",
    "2ILT.pdb": "https://files.rcsb.org/download/2ILT.pdb",
    "NN1_observed.sdf": "https://models.rcsb.org/v1/2ilt/ligand?auth_asym_id=A&auth_seq_id=902&encoding=sdf",
    "NAP_observed.sdf": "https://models.rcsb.org/v1/2ilt/ligand?auth_asym_id=A&auth_seq_id=901&encoding=sdf",
    "NN1_ideal.sdf": "https://files.rcsb.org/ligands/download/NN1_ideal.sdf",
}


def table(path, rows):
    with tempfile.NamedTemporaryFile(dir=path.parent, prefix=path.name + ".", delete=False,
                                     mode="w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    Path(f.name).replace(path)


def load_mol(path):
    mol = Chem.MolFromMolFile(str(path), removeHs=True)
    if mol is None:
        raise ValueError(f"Malformed molecule {path}")
    return mol


def rigid_part(block, fmt):
    conv = ob.OBConversion()
    if not conv.SetInAndOutFormats(fmt, "pdbqt"):
        raise RuntimeError("Open Babel format plugin unavailable")
    mol = ob.OBMol()
    if not conv.ReadString(mol, block):
        raise ValueError(f"Could not read {fmt}")
    mol.AddHydrogens(False, True, 7.4)
    conv.AddOption("r", ob.OBConversion.OUTOPTIONS)
    atoms = [line for line in conv.WriteString(mol).splitlines() if line.startswith(("ATOM", "HETATM"))]
    if not atoms:
        raise ValueError("Missing receptor atom records")
    return atoms


def prepare():
    INPUT.mkdir(parents=True, exist_ok=True)
    provenance = []
    for name, url in SOURCES.items():
        path = INPUT / name
        if not path.exists():
            with urllib.request.urlopen(url, timeout=60) as response:
                path.write_bytes(response.read())
        provenance.append(dict(file=name, source=url, sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
    table(INPUT / "sources.csv", provenance)
    receptor_path = INPUT / "2ILT_A_NAP.pdbqt"
    metadata_path = INPUT / "preparation.json"
    source_hashes = {r["file"]: r["sha256"] for r in provenance
                     if r["file"] in {"2ILT.pdb", "NAP_observed.sdf", "NN1_observed.sdf"}}
    if metadata_path.exists() and receptor_path.exists():
        saved = json.loads(metadata_path.read_text())
        if "frozen_receptor_sha256" in saved:
            valid_hash = hashlib.sha256(receptor_path.read_bytes()).hexdigest() == saved["frozen_receptor_sha256"]
            if not valid_hash or source_hashes != saved["receptor_source_sha256"]:
                raise ValueError("Frozen receptor or source hashes changed")
            return saved
    native = load_mol(INPUT / "NN1_observed.sdf")
    xyz = native.GetConformer().GetPositions()
    raw = (INPUT / "2ILT.pdb").read_text().splitlines()
    protein = [l for l in raw if l.startswith("ATOM  ") and l[21] == "A" and l[16] in " A"]
    if len([l for l in raw if l.startswith("HETATM") and l[17:20] == "NN1"]) != native.GetNumHeavyAtoms():
        raise ValueError("Native NN1 heavy atom count differs from observed SDF")
    prot_atoms = rigid_part("\n".join(protein + ["TER", "END"]) + "\n", "pdb")
    cofactor = rigid_part((INPUT / "NAP_observed.sdf").read_text(), "sdf")
    out = []
    for idx, line in enumerate(prot_atoms + cofactor, 1):
        if idx > len(prot_atoms):
            line = line[:17] + "NAP A 901" + line[26:]
        out.append(line[:6] + f"{idx:5d}" + line[11:])
    receptor_path.write_text("\n".join(out) + "\n", encoding="ascii")
    native_smiles = Chem.MolToSmiles(native)
    if native_smiles != Chem.MolToSmiles(load_mol(INPUT / "NN1_ideal.sdf")):
        raise ValueError("Ligand identity or stereochemistry mismatch")
    metadata = dict(
        pdb="2ILT", chain="A", cofactor="NAP A901 retained rigidly", ligand="NN1 A902",
        removed="crystal waters and two remote nickel sites", receptor_pH=7.4,
        native_smiles=native_smiles, center_A=xyz.mean(0).tolist(), size_A=[SIZE] * 3,
        protein_pdbqt_atoms=len(prot_atoms), cofactor_pdbqt_atoms=len(cofactor),
        native_heavy_atoms=native.GetNumHeavyAtoms(), seed=SEED, vina_exhaustiveness=16,
        receptor_source_sha256=source_hashes, frozen_receptor_sha256=hashlib.sha256(receptor_path.read_bytes()).hexdigest(),
        packages={pkg: importlib.metadata.version(pkg) for pkg in ["rdkit", "numpy", "meeko", "openbabel-wheel", "gemmi", "scipy"]},
    )
    if sum(l[77:].strip() not in {"HD", "H", "HS"} for l in cofactor) != 48:
        raise ValueError("NADP heavy atoms were lost")
    (INPUT / "preparation.json").write_text(json.dumps(metadata, indent=2) + "\n")
    return metadata


def embed(smi, pdbqt, sdf):
    mol = Chem.AddHs(Chem.MolFromSmiles(smi))
    opts = AllChem.ETKDGv3()
    opts.randomSeed = SEED
    if AllChem.EmbedMolecule(mol, opts) != 0:
        opts.useRandomCoords = True
        if AllChem.EmbedMolecule(mol, opts) != 0:
            raise ValueError("RDKit embedding failed")
    if AllChem.MMFFHasAllMoleculeParams(mol):
        AllChem.MMFFOptimizeMolecule(mol, maxIters=500)
    else:
        AllChem.UFFOptimizeMolecule(mol, maxIters=500)
    mol.SetProp("_Name", sdf.stem)
    Chem.MolToMolFile(mol, str(sdf))
    setups = MoleculePreparation().prepare(mol)
    if len(setups) != 1:
        raise ValueError(f"Expected one Meeko setup, got {len(setups)}")
    block, success, err = PDBQTWriterLegacy.write_string(setups[0])
    if not success:
        raise ValueError(err)
    pdbqt.write_text(block, encoding="ascii")


def dock_one(cid, smiles, metadata, exe, cpu):
    ligand_dir, pose_dir, log_dir = [ROOT / folder for folder in ["ligands", "vina_poses", "vina_logs"]]
    for d in (ligand_dir, pose_dir, log_dir):
        d.mkdir(parents=True, exist_ok=True)
    ligand = ligand_dir / f"{cid}.pdbqt"
    result = pose_dir / f"{cid}.pdbqt"
    start = time.perf_counter()
    row = dict(id=cid, status="failed", vina_kcal_mol="", pose_sdf="", nposes=0, elapsed_s="", error="")
    try:
        embed(smiles, ligand, ligand.with_suffix(".sdf"))
        cmd = [str(exe), "--receptor", str(INPUT / "2ILT_A_NAP.pdbqt"), "--ligand", str(ligand),
               "--out", str(result), "--seed", str(SEED), "--cpu", str(cpu), "--exhaustiveness", "16", "--num_modes", "9"]
        for axis, val in zip("xyz", metadata["center_A"]):
            cmd.extend([f"--center_{axis}", f"{val:.6f}", f"--size_{axis}", str(SIZE)])
        run = subprocess.run(cmd, capture_output=True, text=True, errors="replace")
        (log_dir / f"{cid}.txt").write_text(run.stdout + run.stderr, encoding="utf-8")
        run.check_returncode()
        energies = [float(line.split()[3]) for line in result.read_text().splitlines() if line.startswith("REMARK VINA RESULT:")]
        pdbmol = PDBQTMolecule.from_file(str(result), skip_typing=True)
        mol = RDKitMolCreate.from_pdbqt_mol(pdbmol)[0]
        if mol is None or mol.GetNumConformers() != len(energies) or not energies:
            raise ValueError("Pose reconstruction count mismatch")
        with Chem.SDWriter(str(result.with_suffix(".sdf"))) as w:
            for i,e in enumerate(energies):
                mol.SetProp("_Name", cid)
                mol.SetIntProp("rank", i+1)
                mol.SetDoubleProp("vina_kcal_mol", e)
                w.write(mol, confId=i)
        row.update(status="success", vina_kcal_mol=energies[0], nposes=len(energies), pose_sdf=result.with_suffix(".sdf").as_posix())
    except Exception as exc:
        row["error"] = str(exc)
    row["elapsed_s"] = round(time.perf_counter() - start, 3)
    return row


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage", choices=["prepare", "redock", "pilot"])
    p.add_argument("--vina", type=Path, default=Path(".omx/docking-bin/vina.exe"))
    p.add_argument("--cpu", type=int, default=4)
    p.add_argument("--candidates", type=Path)
    args = p.parse_args()
    meta = prepare()
    if args.stage == "prepare":
        print(json.dumps(meta, indent=2))
        return
    if args.stage == "redock":
        row = dock_one("NN1", meta["native_smiles"], meta, args.vina.resolve(), args.cpu)
        row["top1_symmetry_rmsd_A"] = ""
        row["threshold_A"] = 2.0
        row["pass"] = 0
        if row["status"] == "success":
            estimated = load_mol(Path(row["pose_sdf"]))
            native = load_mol(INPUT / "NN1_observed.sdf")
            rmsd = rdMolAlign.CalcRMS(estimated, native)
            row.update(top1_symmetry_rmsd_A=round(rmsd, 4), **{"pass": int(rmsd <= 2)})
        table(ROOT / "vina_redock.csv", [row])
        print(row)
        if not row["pass"]:
            raise SystemExit(1)
    else:
        with (ROOT / "vina_redock.csv").open(encoding="utf-8") as f:
            if next(csv.DictReader(f))["pass"] != "1":
                raise SystemExit("Native redock did not pass")
        with args.candidates.open(encoding="utf-8-sig") as f:
            candidates = list(csv.DictReader(f))
        if len(candidates) != len({r["id"] for r in candidates}):
            raise ValueError("Candidate IDs must be unique")
        rows = []
        for r in candidates:
            rows.append(dock_one(r["id"], r["smiles"], meta, args.vina.resolve(), args.cpu))
            table(ROOT / "vina_scores.csv", rows)
            print(rows[-1], flush=True)


if __name__ == "__main__":
    main()
