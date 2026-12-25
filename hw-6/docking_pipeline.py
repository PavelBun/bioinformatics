import os
import sys
import json
import urllib.request
import subprocess
import math

WORK_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(WORK_DIR, "data")
PROT_DIR = os.path.join(DATA_DIR, "PROTEIN")
LIG_DIR = os.path.join(DATA_DIR, "LIGAND")
DOCK_DIR = os.path.join(DATA_DIR, "DOCKING")
INT_DIR = os.path.join(DATA_DIR, "INTERACTION")
IMG_DIR = os.path.join(WORK_DIR, "images")

for d in [PROT_DIR, LIG_DIR, DOCK_DIR, INT_DIR, IMG_DIR]:
    os.makedirs(d, exist_ok=True)

ACCESSION_ID = "1GQ4"
LIG_ID = "ALBT"
SMILES = "CC(C)(C)NCC(O)C1=CC(CO)=C(O)C=C1"
VINA_EXE = r"C:\Users\paxa_\.gemini\antigravity\brain\43f1812a-22f0-42a9-b34f-e00279da117c\scratch\vina.exe"
SCRIPTS_DIR = r"C:\Users\paxa_\AppData\Local\Python\pythoncore-3.13-64\Scripts"

# Step 1: Download 1GQ4.pdb
raw_pdb = os.path.join(PROT_DIR, f"{ACCESSION_ID}.pdb")
if not os.path.exists(raw_pdb):
    url = f"https://files.rcsb.org/download/{ACCESSION_ID}.pdb"
    urllib.request.urlretrieve(url, raw_pdb)
print(f"[1] Downloaded {raw_pdb}")

# Step 2: Clean protein structure (keep ATOM records, extract Chain A)
prot_pdb = os.path.join(PROT_DIR, f"{ACCESSION_ID}_prot.pdb")
prot_a_pdb = os.path.join(PROT_DIR, f"{ACCESSION_ID}_prot_A.pdb")
atom_lines = []
with open(raw_pdb, "r", encoding="utf-8") as f:
    for line in f:
        if line.startswith("ATOM") and line[21] == "A":
            atom_lines.append(line)

with open(prot_pdb, "w", encoding="utf-8") as f:
    f.writelines(atom_lines)

with open(prot_a_pdb, "w", encoding="utf-8") as f:
    f.writelines(atom_lines)
    last = atom_lines[-1]
    asn = f"{int(last[6:11]) + 1:>5}"
    resn = last[17:20]
    resi = last[22:26]
    f.write(f"TER   {asn}      {resn} A{resi:>4}\nEND\n")

print(f"[2] Cleaned protein: {len(atom_lines)} ATOM records -> {prot_a_pdb}")

# Step 3: Prepare ligand 3D SDF with RDKit (ETKDGv3 + UFF/MMFF94 minimization)
from rdkit import Chem
from rdkit.Chem import AllChem

mol = Chem.MolFromSmiles(SMILES)
mol = Chem.AddHs(mol)
params = AllChem.ETKDGv3()
params.randomSeed = 42
res_embed = AllChem.EmbedMolecule(mol, params)
if res_embed != 0:
    AllChem.EmbedMolecule(mol, randomSeed=42)

ff_props = AllChem.MMFFGetMoleculeProperties(mol, mmffVariant="MMFF94s")
if ff_props is not None:
    res_opt = AllChem.MMFFOptimizeMolecule(mol, mmffVariant="MMFF94s", maxIters=10000)
    ff_name = "MMFF94s"
else:
    res_opt = AllChem.UFFOptimizeMolecule(mol, maxIters=10000)
    ff_name = "UFF"

mol.SetProp("_Name", LIG_ID)
lig_sdf = os.path.join(LIG_DIR, f"{LIG_ID}.sdf")
lig_pdb = os.path.join(LIG_DIR, f"{LIG_ID}.pdb")
w = Chem.SDWriter(lig_sdf)
w.write(mol)
w.close()
Chem.MolToPDBFile(mol, lig_pdb)
print(f"[3] Ligand 3D generated ({ff_name}, converged={res_opt == 0}) -> {lig_sdf}, {lig_pdb}")

# Step 4: Prepare ligand PDBQT with Meeko
from meeko import MoleculePreparation, PDBQTWriterLegacy

lig_pdbqt = os.path.join(DOCK_DIR, f"{LIG_ID}.pdbqt")
preparator = MoleculePreparation()
mol_setups = preparator.prepare(mol)
pdbqt_string, is_ok, error_msg = PDBQTWriterLegacy.write_string(mol_setups[0])
assert is_ok, f"Meeko ligand prep failed: {error_msg}"
pdbqt_string = pdbqt_string.replace("  UNL  ", "  UNL A")
with open(lig_pdbqt, "w", encoding="utf-8") as f:
    f.write(pdbqt_string)
print(f"[4] Ligand PDBQT written -> {lig_pdbqt}")

# Step 5: Prepare receptor PDBQT with Meeko CLI (using pdb2pqr for clean protonation if needed)
prot_dock_pdb = os.path.join(DOCK_DIR, f"{ACCESSION_ID}_prot_A.pdb")
with open(prot_a_pdb, "r", encoding="utf-8") as src, open(prot_dock_pdb, "w", encoding="utf-8") as dst:
    dst.write(src.read())

prot_pdbqt_base = os.path.join(DOCK_DIR, f"{ACCESSION_ID}_prot_A")
prot_pdbqt = prot_pdbqt_base + ".pdbqt"

mk_rec = os.path.join(SCRIPTS_DIR, "mk_prepare_receptor.exe")
cmd_rec = [
    mk_rec,
    "-i", prot_dock_pdb,
    "-o", prot_pdbqt_base,
    "-p",
    "--default_altloc", "A",
    "--allow_bad_res",
]
p_rec = subprocess.run(cmd_rec, capture_output=True, text=True)
print("[5] mk_prepare_receptor rc:", p_rec.returncode)
if p_rec.returncode != 0 or not os.path.exists(prot_pdbqt):
    print("STDERR:", p_rec.stderr)
    print("STDOUT:", p_rec.stdout)
    # Fallback: add hydrogens with pdb2pqr first
    pqr_file = os.path.join(DOCK_DIR, f"{ACCESSION_ID}_prot_A.pqr")
    p_pqr = subprocess.run(
        [sys.executable, "-m", "pdb2pqr", "--ff=AMBER", "--with-ph=7.4", prot_dock_pdb, pqr_file],
        capture_output=True, text=True
    )
    print("pdb2pqr rc:", p_pqr.returncode)
    if p_pqr.returncode != 0:
        print("pdb2pqr stderr:", p_pqr.stderr)
    # Try mk_prepare_receptor again with PDB output from pdb2pqr
    pqr_pdb = os.path.join(DOCK_DIR, f"{ACCESSION_ID}_prot_A_h.pdb")
    with open(pqr_file, "r") as fin, open(pqr_pdb, "w") as fout:
        for line in fin:
            if line.startswith(("ATOM", "HETATM")):
                # Convert PQR-like spacing? Standardize columns using biopython if needed
                fout.write(line)
    sys.exit(1)

print(f"[5] Receptor PDBQT written -> {prot_pdbqt}")

# Step 6: Compute grid box (Defined-by-Res on PDZ1 canonical binding groove:
# GLY23-TYR24-GLY25-PHE26-HIS27-LEU28 and ARG40, SER77, ILE79, ARG80, plus C-term tail LEU98-LEU99)
# Plus check coverage vs full protein
pocket_res = {23, 24, 25, 26, 27, 28, 75, 76, 77, 78, 79, 80, 96, 97, 98, 99}
px, py, pz = [], [], []
ax, ay, az = [], [], []
for line in atom_lines:
    resi = int(line[22:26])
    x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
    ax.append(x); ay.append(y); az.append(z)
    if resi in pocket_res:
        px.append(x); py.append(y); pz.append(z)

cx = round((min(px) + max(px)) / 2, 3)
cy = round((min(py) + max(py)) / 2, 3)
cz = round((min(pz) + max(pz)) / 2, 3)
padding = 6.0
sx = round(max(20.0, (max(px) - min(px)) + padding), 3)
sy = round(max(20.0, (max(py) - min(py)) + padding), 3)
sz = round(max(20.0, (max(pz) - min(pz)) + padding), 3)

cfg_file = os.path.join(DOCK_DIR, "config_file")
with open(cfg_file, "w", encoding="utf-8") as f:
    f.write(f"center_x = {cx}\n")
    f.write(f"center_y = {cy}\n")
    f.write(f"center_z = {cz}\n\n")
    f.write(f"size_x = {sx}\n")
    f.write(f"size_y = {sy}\n")
    f.write(f"size_z = {sz}\n")

print(f"[6] Grid box center=({cx}, {cy}, {cz}), size=({sx}, {sy}, {sz}) -> {cfg_file}")

# Step 7: Run AutoDock Vina
out_pdbqt = os.path.join(DOCK_DIR, f"{LIG_ID}_output.pdbqt")
out_log = os.path.join(DOCK_DIR, f"{LIG_ID}_output.log")
cpu_cores = max(1, os.cpu_count() or 4)
cmd_vina = [
    VINA_EXE,
    "--receptor", prot_pdbqt,
    "--ligand", lig_pdbqt,
    "--out", out_pdbqt,
    "--config", cfg_file,
    "--cpu", str(cpu_cores),
    "--exhaustiveness", "16",
    "--num_modes", "9",
    "--seed", "42",
    "--verbosity", "2",
]
p_vina = subprocess.run(cmd_vina, capture_output=True, text=True)
with open(out_log, "w", encoding="utf-8") as f:
    f.write(p_vina.stdout)
    if p_vina.stderr:
        f.write("\n" + p_vina.stderr)
print("[7] AutoDock Vina rc:", p_vina.returncode)
print(p_vina.stdout)
if p_vina.returncode != 0:
    print("VINA STDERR:", p_vina.stderr)
    sys.exit(1)

# Step 8: Parse Vina PDBQT poses and convert to PDB + merged complex PDB
def pdbqt_models_to_pdb(pdbqt_path):
    with open(pdbqt_path, "r", encoding="utf-8") as f:
        text = f.read()
    blocks = []
    cur = []
    in_model = False
    for line in text.splitlines():
        if line.startswith("MODEL"):
            in_model = True
            cur = [line]
        elif line.startswith("ENDMDL"):
            cur.append(line)
            blocks.append(cur)
            in_model = False
        elif in_model:
            cur.append(line)
    if not blocks:
        blocks = [text.splitlines()]
    return blocks

def pdbqt_atom_to_pdb(line):
    # Convert AutoDock atom type (cols 77-79) to standard element symbol (cols 76-78)
    ad_type = line[77:79].strip()
    elem_map = {"OA": "O", "NA": "N", "HD": "H", "SA": "S", "A": "C", "Cl": "CL", "Br": "BR"}
    elem = elem_map.get(ad_type, ad_type[:1].upper() if ad_type else "C")
    prefix = line[:66].ljust(66)
    return f"{prefix}          {elem:>2}\n"

models = pdbqt_models_to_pdb(out_pdbqt)
print(f"[8] Parsed {len(models)} docked poses")

# Write best pose PDB, individual pose PDBs, and merged complex PDBs
pose_files = []
for idx, model_lines in enumerate(models, start=1):
    pose_pdb = os.path.join(DOCK_DIR, f"{LIG_ID}_{idx}.pdb")
    with open(pose_pdb, "w", encoding="utf-8") as f:
        for line in model_lines:
            if line.startswith(("ATOM", "HETATM")):
                f.write(pdbqt_atom_to_pdb(line))
        f.write("END\n")
    pose_files.append(pose_pdb)

    cmpx_pdb = os.path.join(INT_DIR, f"{LIG_ID}_{idx}_cmpx.pdb")
    with open(cmpx_pdb, "w", encoding="utf-8") as f:
        for line in atom_lines:
            f.write(line)
        f.write("TER\n")
        for line in model_lines:
            if line.startswith(("ATOM", "HETATM")):
                # Mark docked ligand as HETATM UNL chain B res 1
                p = pdbqt_atom_to_pdb(line)
                p = "HETATM" + p[6:17] + "ALB B   1" + p[26:]
                f.write(p)
        f.write("END\n")

# Also copy top-level convenience PDB for the homework requirement ("Полученный результат докинга в формате PDB")
top_cmpx = os.path.join(WORK_DIR, "1GQ4_albuterol_docked.pdb")
with open(os.path.join(INT_DIR, f"{LIG_ID}_1_cmpx.pdb"), "r", encoding="utf-8") as src, open(top_cmpx, "w", encoding="utf-8") as dst:
    dst.write(src.read())

# Save metadata summary JSON
summary = {
    "accession_id": ACCESSION_ID,
    "lig_id": LIG_ID,
    "smiles": SMILES,
    "force_field": ff_name,
    "grid_center": [cx, cy, cz],
    "grid_size": [sx, sy, sz],
    "pocket_residues": sorted(pocket_res),
    "num_poses": len(models),
    "top_cmpx_pdb": top_cmpx,
}
with open(os.path.join(DATA_DIR, "docking_summary.json"), "w", encoding="utf-8") as f:
    json.dump(summary, f, indent=2)
print(f"[8] Saved complex PDB -> {top_cmpx}")
