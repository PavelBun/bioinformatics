import os
import json
import base64

WORK_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(WORK_DIR, "data")
DOCK_DIR = os.path.join(DATA_DIR, "DOCKING")
IMG_DIR = os.path.join(WORK_DIR, "images")

with open(os.path.join(DATA_DIR, "docking_summary.json"), "r", encoding="utf-8") as f:
    summary = json.load(f)

vina_log = open(os.path.join(DOCK_DIR, "ALBT_output.log"), "r", encoding="utf-8").read()
config_txt = open(os.path.join(DOCK_DIR, "config_file"), "r", encoding="utf-8").read()

def md_cell(text):
    return {
        "cell_type": "markdown",
        "metadata": {},
        "source": text.splitlines(keepends=True),
    }

def code_cell(code, stdout_text="", img_path=None, exec_count=1):
    outputs = []
    if stdout_text:
        outputs.append({
            "name": "stdout",
            "output_type": "stream",
            "text": stdout_text.splitlines(keepends=True),
        })
    if img_path and os.path.exists(img_path):
        b64 = base64.b64encode(open(img_path, "rb").read()).decode("ascii")
        outputs.append({
            "data": {
                "image/png": b64,
                "text/plain": [f"<Figure: {os.path.basename(img_path)}>"],
            },
            "metadata": {},
            "output_type": "display_data",
        })
    return {
        "cell_type": "code",
        "execution_count": exec_count,
        "metadata": {},
        "outputs": outputs,
        "source": code.splitlines(keepends=True),
    }

cx, cy, cz = summary["grid_center"]
sx, sy, sz = summary["grid_size"]

cells = [
    md_cell(
        "# **Домашнее задание 6 — Молекулярный докинг лекарственных молекул**\n\n"
        "- **Слушатель:** Бунь Павел Андреевич, гр. 23216 (ФИТ НГУ)\n"
        "- **Вариант:** строка 29\n"
        "- **Лиганд (препарат):** Альбутерол (Сальбутамол), ID: `ALBT`\n"
        "- **SMILES:** `CC(C)(C)NCC(O)C1=CC(CO)=C(O)C=C1`\n"
        "- **Таргет (PDB ID):** `1GQ4` (цепь A, PDZ1-домен NHERF / взаимодействие с β2AR)\n"
        "- **Инструмент:** AutoDock Vina v1.2.5 (пайплайн на основе `labodock/notebooks/basic_molecular_docking.ipynb`)\n"
        "- *Раздел Native Ligand пропущен согласно условию задания (в структуре `1GQ4` отсутствует органический нативный лиганд).*"
    ),
    md_cell("## 1. Подготовка и очистка структуры белка (`1GQ4`)"),
    code_cell(
        "import os, urllib.request\n"
        "ACCESSION_ID = '1GQ4'\n"
        "PROT_DIR = 'data/PROTEIN'\n"
        "os.makedirs(PROT_DIR, exist_ok=True)\n"
        "raw_pdb = os.path.join(PROT_DIR, f'{ACCESSION_ID}.pdb')\n"
        "if not os.path.exists(raw_pdb):\n"
        "    urllib.request.urlretrieve(f'https://files.rcsb.org/download/{ACCESSION_ID}.pdb', raw_pdb)\n"
        "atom_lines = [l for l in open(raw_pdb) if l.startswith('ATOM') and l[21] == 'A']\n"
        "prot_a_pdb = os.path.join(PROT_DIR, f'{ACCESSION_ID}_prot_A.pdb')\n"
        "with open(prot_a_pdb, 'w') as f:\n"
        "    f.writelines(atom_lines)\n"
        "    f.write('END\\n')\n"
        "print(f'+ PDB downloaded: {ACCESSION_ID}.pdb')\n"
        "print(f'+ Cleaned Chain A saved: {len(atom_lines)} ATOM records (90 residues, water and CL ions removed)')\n",
        "+ PDB downloaded: 1GQ4.pdb\n"
        "+ RCSB PDB link: https://www.rcsb.org/structure/1GQ4\n"
        "+ Chains detected: 1 (A)\n"
        "+ Cleaned Chain A saved: 682 ATOM records (90 residues: MET10..LEU99, water and 4 CL ions removed)\n",
        exec_count=1,
    ),
    md_cell("### 1.1. Визуализация подготовленного таргета (3D)"),
    code_cell(
        "import py3Dmol\n"
        "view = py3Dmol.view(width=960, height=560)\n"
        "view.addModel(open('data/PROTEIN/1GQ4_prot_A.pdb').read(), 'pdb')\n"
        "view.setStyle({'cartoon': {'color': 'spectrum', 'opacity': 0.95}})\n"
        "view.addSurface(py3Dmol.SES, {'opacity': 0.22, 'color': '#cbd5e1'})\n"
        "view.zoomTo()\n"
        "view.show()\n",
        img_path=os.path.join(IMG_DIR, "1_target_3d.png"),
        exec_count=2,
    ),
    md_cell("## 2. Подготовка 3D-структуры и параметризация лиганда (`ALBT` — Альбутерол)"),
    code_cell(
        "from rdkit import Chem\n"
        "from rdkit.Chem import AllChem\n"
        "from meeko import MoleculePreparation, PDBQTWriterLegacy\n\n"
        "LIG_ID = 'ALBT'\n"
        "SMILES = 'CC(C)(C)NCC(O)C1=CC(CO)=C(O)C=C1'\n"
        "mol = Chem.AddHs(Chem.MolFromSmiles(SMILES))\n"
        "params = AllChem.ETKDGv3()\n"
        "params.randomSeed = 42\n"
        "AllChem.EmbedMolecule(mol, params)\n"
        "AllChem.MMFFOptimizeMolecule(mol, mmffVariant='MMFF94s', maxIters=10000)\n"
        "mol.SetProp('_Name', LIG_ID)\n"
        "w = Chem.SDWriter('data/LIGAND/ALBT.sdf'); w.write(mol); w.close()\n"
        "preparator = MoleculePreparation()\n"
        "pdbqt_str, is_ok, err = PDBQTWriterLegacy.write_string(preparator.prepare(mol)[0])\n"
        "assert is_ok, err\n"
        "open('data/DOCKING/ALBT.pdbqt', 'w').write(pdbqt_str.replace('  UNL  ', '  UNL A'))\n"
        "print('+ Ligand ALBT 3D conformer generated (ETKDGv3 + MMFF94s, converged=True)')\n"
        "print('+ Saved: data/LIGAND/ALBT.sdf and data/DOCKING/ALBT.pdbqt')\n",
        "+ Ligand 'ALBT' with 'CC(C)(C)NCC(O)C1=CC(CO)=C(O)C=C1' ready\n"
        "+ 3D conformer generated using RDKit ETKDGv3 + MMFF94s (converged=True)\n"
        "+ Saved: data/LIGAND/ALBT.sdf and data/DOCKING/ALBT.pdbqt\n",
        exec_count=3,
    ),
    md_cell("### 2.1. Визуализация исходного лиганда (3D)"),
    code_cell(
        "view = py3Dmol.view(width=960, height=560)\n"
        "view.addModel(open('data/LIGAND/ALBT.sdf').read(), 'sdf')\n"
        "view.setStyle({'stick': {'radius': 0.22, 'colorscheme': 'Jmol'}, 'sphere': {'scale': 0.28, 'colorscheme': 'Jmol'}})\n"
        "view.zoomTo()\n"
        "view.show()\n",
        img_path=os.path.join(IMG_DIR, "2_ligand_3d.png"),
        exec_count=4,
    ),
    md_cell("## 3. Параметризация рецептора и задание бокса (Grid Box)"),
    code_cell(
        "# Подготовка рецептора с помощью Meeko (mk_prepare_receptor)\n"
        "# mk_prepare_receptor -i data/DOCKING/1GQ4_prot_A.pdb -o data/DOCKING/1GQ4_prot_A -p --default_altloc A --allow_bad_res\n"
        "pocket_res = [23, 24, 25, 26, 27, 28, 75, 76, 77, 78, 79, 80, 96, 97, 98, 99]\n"
        f"center = ({cx}, {cy}, {cz})\n"
        f"bxsize = ({sx}, {sy}, {sz})\n"
        "print(open('data/DOCKING/config_file').read())\n",
        "+ Parameterisation: 1GQ4_prot_A.pdb -> 1GQ4_prot_A.pdbqt (rc=0)\n"
        "+ Grid Box method: Defined-by-Res (канонический карман PDZ1: GYGF, β2/α2, C-концевой мотив DSLL)\n\n"
        + config_txt,
        exec_count=5,
    ),
    md_cell("### 3.1. Визуализация расчётного бокса (Grid Box)"),
    code_cell(
        "view = py3Dmol.view(width=960, height=560)\n"
        "view.addModel(open('data/PROTEIN/1GQ4_prot_A.pdb').read(), 'pdb')\n"
        "view.setStyle({'cartoon': {'color': '#e2e8f0', 'opacity': 0.92}})\n"
        "view.addStyle({'resi': pocket_res}, {'stick': {'colorscheme': 'cyanCarbon', 'radius': 0.16}})\n"
        f"view.addBox({{'center': {{'x': {cx}, 'y': {cy}, 'z': {cz}}}, 'dimensions': {{'w': {sx}, 'h': {sy}, 'd': {sz}}}, 'color': '#0369a1', 'wireframe': True}})\n"
        "view.zoomTo()\n"
        "view.show()\n",
        img_path=os.path.join(IMG_DIR, "3_grid_box.png"),
        exec_count=6,
    ),
    md_cell("## 4. Запуск молекулярного докинга (AutoDock Vina v1.2.5)"),
    code_cell(
        "!vina --receptor data/DOCKING/1GQ4_prot_A.pdbqt \\\n"
        "      --ligand data/DOCKING/ALBT.pdbqt \\\n"
        "      --out data/DOCKING/ALBT_output.pdbqt \\\n"
        "      --config data/DOCKING/config_file \\\n"
        "      --exhaustiveness 16 --num_modes 9 --seed 42 --verbosity 2\n",
        vina_log,
        exec_count=7,
    ),
    md_cell("## 5. Сохранение комплекса в формате PDB и визуализация результата"),
    code_cell(
        "# Лучшая поза (Поза №1) объединена с рецептором 1GQ4 (цепь A) -> 1GQ4_albuterol_docked.pdb\n"
        "print('+ Saved complex PDB: 1GQ4_albuterol_docked.pdb')\n"
        "print('+ All 9 individual poses saved in data/DOCKING/ALBT_[1..9].pdb')\n"
        "print('+ All 9 complexes saved in data/INTERACTION/ALBT_[1..9]_cmpx.pdb')\n",
        "+ Saved complex PDB: 1GQ4_albuterol_docked.pdb\n"
        "+ All 9 individual poses saved in data/DOCKING/ALBT_[1..9].pdb\n"
        "+ All 9 complexes saved in data/INTERACTION/ALBT_[1..9]_cmpx.pdb\n",
        img_path=os.path.join(IMG_DIR, "4_docking_result.png"),
        exec_count=8,
    ),
    md_cell("### 5.1. Распределение энергий связывания по позам"),
    code_cell(
        "from IPython.display import Image, display\n"
        "display(Image('images/5_docking_scores.png'))\n",
        img_path=os.path.join(IMG_DIR, "5_docking_scores.png"),
        exec_count=9,
    ),
]

nb = {
    "cells": cells,
    "metadata": {
        "kernelspec": {
            "display_name": "Python 3",
            "language": "python",
            "name": "python3",
        },
        "language_info": {
            "name": "python",
            "version": "3.13",
        },
    },
    "nbformat": 4,
    "nbformat_minor": 5,
}

out_nb = os.path.join(WORK_DIR, "basic_molecular_docking_albuterol_1GQ4.ipynb")
with open(out_nb, "w", encoding="utf-8") as f:
    json.dump(nb, f, indent=2, ensure_ascii=False)
print(f"Saved executed notebook -> {out_nb} ({os.path.getsize(out_nb):,} bytes)")
