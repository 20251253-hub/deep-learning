"""Run GNINA on 2ILT. Native Linux example: python scripts/docking_gnina.py redock --binary /opt/gnina.

The optional Python executable wrapper supplies a local virtual machine transport.
All input preparation, parameters, pose selection and output validation are shared.
"""
import argparse
import csv
import hashlib
import json
import shutil
import subprocess
import sys
import time
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import rdMolAlign

from docking import INPUT, ROOT, SEED, SIZE, embed, load_mol, prepare, table


def select_receptor(retain_site_water, inputs):
    dry = inputs / "2ILT_A_NAP.pdbqt"
    if not retain_site_water:
        return dry
    deposited = (inputs / "2ILT.pdb").read_text().splitlines()
    if not any(l.startswith("SITE") and "AC4" in l and "HOH A1010" in l for l in deposited):
        raise ValueError("Missing crystallographic NN1 pocket water annotation")
    water = next(l for l in deposited if l.startswith("HETATM") and l[17:26] == "HOH A1010")
    # The X-ray experiment locates the water oxygen. Keep a rigid oxygen acceptor
    # rather than adding an assumed hydrogen orientation to this ordered site.
    atoms = dry.read_text().splitlines()
    water_qt = f"ATOM  {len(atoms)+1:5d}" + water[11:54] + "  1.00 46.35    +0.000 OA"
    hydrated = inputs / "2ILT_A_NAP_W1010.pdbqt"
    expected = "\n".join(atoms + [water_qt]) + "\n"
    if hydrated.exists():
        if hydrated.read_text() != expected:
            raise ValueError("Frozen hydrated receptor differs from dry receptor + deposited water")
    else:
        hydrated.write_text(expected, encoding="ascii")
    return hydrated


def same_input_structure(source, pose):
    """Keep graph, isotopes, charge and input-specified stereo; allow an undefined centre to acquire a label."""
    graphs = []
    for mol in (source, pose):
        graph = Chem.Mol(mol)
        Chem.RemoveStereochemistry(graph)
        graphs.append(Chem.MolToSmiles(graph))
    return graphs[0] == graphs[1] and pose.HasSubstructMatch(source, useChirality=True)


def read_gnina_poses(pose_path, ligand_path):
    mols = list(Chem.SDMolSupplier(str(pose_path), removeHs=True))
    if not mols or any(m is None for m in mols):
        raise ValueError("Missing or unreadable docked poses")
    scores = [m.GetDoubleProp("CNNscore") for m in mols]
    if scores[0] != max(scores) or not all(0 <= s <= 1 for s in scores):
        raise ValueError("First pose must maximize CNNscore")
    source = load_mol(ligand_path)
    if not all(same_input_structure(source, m) for m in mols):
        raise ValueError("Docked pose changed input graph or specified stereochemistry")
    first = mols[0]
    return dict(status="success", affinity=first.GetDoubleProp("minimizedAffinity"),
                cnn_pose_score=scores[0], cnn_affinity=first.GetDoubleProp("CNNaffinity"),
                nposes=len(mols), pose_sdf=pose_path.as_posix())


def run_one(cid, smiles, meta, prefix, cpu, receptor, run_dir):
    if not cid.replace("_", "").isalnum():
        raise ValueError(f"Invalid compound ID {cid}")
    poses = run_dir / "poses"
    logs = run_dir / "logs"
    ligands = run_dir / "ligands"
    for directory in (poses, logs, ligands):
        directory.mkdir(exist_ok=True, parents=True)
    lig = ligands / (cid + ".sdf")
    pose = poses / (cid + ".sdf")
    row = dict(id=cid, engine="GNINA", status="failed", affinity="", cnn_pose_score="",
               cnn_affinity="", pose_sdf="", nposes=0, elapsed_s="", error="")
    start = time.perf_counter()
    try:
        embed(smiles, lig.with_suffix(".pdbqt"), lig)
        args = ["-r", str(receptor), "-l", str(lig), "-o", str(pose),
                "--seed", str(SEED), "--cpu", str(cpu), "--no_gpu",
                "--exhaustiveness", "4", "--num_modes", "5", "--cnn_scoring", "rescore",
                "--cnn", "crossdock_default2018", "--pose_sort_order", "CNNscore"]
        for axis, center in zip("xyz", meta["center_A"]):
            args.extend([f"--center_{axis}", f"{center:.6f}", f"--size_{axis}", str(SIZE)])
        run = subprocess.run(prefix + args, capture_output=True, text=True, errors="replace")
        (logs / (cid + ".txt")).write_text(run.stdout + run.stderr, encoding="utf-8")
        run.check_returncode()
        row.update(read_gnina_poses(pose, lig))
    except Exception as exc:
        row["error"] = str(exc)
    row["elapsed_s"] = round(time.perf_counter() - start, 3)
    return row


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage", choices=["redock", "pilot"])
    p.add_argument("--binary", default="gnina")
    p.add_argument("--cpu", type=int, default=4)
    p.add_argument("--retain-site-water", action="store_true", help="Retain the crystallographic NN1 pocket water HOH A1010")
    p.add_argument("--candidates", type=Path, default=Path("experiment/selection/pilot.csv"))
    p.add_argument("--run-dir", type=Path, default=ROOT, help="Isolate results for a separate, preselected batch")
    args = p.parse_args()
    inputs = args.run_dir / "inputs"
    if args.run_dir.resolve() == ROOT.resolve():
        meta = prepare()
    else:
        inputs.mkdir(parents=True, exist_ok=True)
        for source in INPUT.iterdir():
            target = inputs / source.name
            if source.is_file() and not target.exists():
                shutil.copyfile(source, target)
            if source.is_file() and source.read_bytes() != target.read_bytes():
                raise ValueError(f"Supplemental input differs from frozen primary source: {source.name}")
        meta = json.loads((inputs / "preparation.json").read_text())
        if hashlib.sha256((inputs / "2ILT_A_NAP.pdbqt").read_bytes()).hexdigest() != meta["frozen_receptor_sha256"]:
            raise ValueError("Supplemental dry receptor hash mismatch")
    prefix = [sys.executable, args.binary] if args.binary.endswith(".py") else [args.binary]
    version = subprocess.check_output(prefix + ["--version"], text=True).strip()
    receptor = select_receptor(args.retain_site_water, inputs)
    receptor_hash = hashlib.sha256(receptor.read_bytes()).hexdigest()
    settings = dict(version=version, seed=SEED, size_A=SIZE, center_A=meta["center_A"],
                    receptor_sha256=receptor_hash, exhaustiveness=4, cpu=args.cpu, gpu=False,
                    num_modes=5, cnn="crossdock_default2018", cnn_scoring="rescore",
                    pose_sort_order="CNNscore", representative_pose="rank 1", rmsd_threshold_A=2.0,
                    site_water="HOH A1010, rigid oxygen OA" if args.retain_site_water else "removed")
    protocol = args.run_dir / "gnina_protocol.json"
    if args.run_dir.resolve() != ROOT.resolve() and settings != json.loads((ROOT / "gnina_protocol.json").read_text()):
        raise SystemExit("Supplemental settings must equal validated primary GNINA settings")
    if args.stage == "redock":
        protocol.write_text(json.dumps(settings, indent=2) + "\n", encoding="utf-8")
        row = run_one("NN1", meta["native_smiles"], meta, prefix, args.cpu, receptor, args.run_dir)
        row.update(top1_symmetry_rmsd_A="", threshold_A=2.0, **{"pass": 0})
        if row["status"] == "success":
            rms = rdMolAlign.CalcRMS(load_mol(Path(row["pose_sdf"])), load_mol(inputs / "NN1_observed.sdf"))
            row.update(top1_symmetry_rmsd_A=round(rms, 4), **{"pass": int(rms <= 2.0)})
        table(args.run_dir / "redock.csv", [row])
        print(row, flush=True)
        if not row["pass"]:
            raise SystemExit(1)
        return
    if json.loads(protocol.read_text()) != settings:
        raise SystemExit("Redock and candidate settings must match")
    with (args.run_dir / "redock.csv").open(encoding="utf-8") as f:
        if next(csv.DictReader(f))["pass"] != "1":
            raise SystemExit("GNINA top-pose redocking gate failed")
    with args.candidates.open(encoding="utf-8-sig") as f:
        candidates = list(csv.DictReader(f))
    if len(candidates) != len({r["id"] for r in candidates}):
        raise ValueError("Duplicate candidate IDs")
    scores = args.run_dir / "scores.csv"
    existing = {}
    if scores.exists():
        with scores.open(encoding="utf-8") as f:
            existing = {r["id"]: r for r in csv.DictReader(f)}
    signatures = {}
    verified = {}
    for r in candidates:
        signature = hashlib.sha256(json.dumps([r["id"], r["smiles"], settings],
                                              sort_keys=True).encode()).hexdigest()
        signatures[r["id"]] = signature
        previous = existing.get(r["id"])
        if (previous and previous["status"] == "success" and previous.get("request_sha256") == signature
                and Path(previous["pose_sdf"]).is_file()
                and hashlib.sha256(Path(previous["pose_sdf"]).read_bytes()).hexdigest() == previous.get("pose_sha256")):
            verified[r["id"]] = previous
    rows = []
    for r in candidates:
        if r["id"] in verified:
            row = verified[r["id"]]
        else:
            row = run_one(r["id"], r["smiles"], meta, prefix, args.cpu, receptor, args.run_dir)
            row["request_sha256"] = signatures[r["id"]]
            row["pose_sha256"] = hashlib.sha256(Path(row["pose_sdf"]).read_bytes()).hexdigest() if row["pose_sdf"] else ""
        rows.append(row)
        # Preserve any valid later rows until their turn in a resumed pilot.
        remaining = [verified[item["id"]] for item in candidates[len(rows):] if item["id"] in verified]
        table(scores, rows + remaining)
        print(row, flush=True)


if __name__ == "__main__":
    main()
