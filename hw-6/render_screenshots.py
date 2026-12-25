import os
import json
import py3Dmol
import matplotlib.pyplot as plt
from playwright.sync_api import sync_playwright

WORK_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(WORK_DIR, "data")
PROT_DIR = os.path.join(DATA_DIR, "PROTEIN")
LIG_DIR = os.path.join(DATA_DIR, "LIGAND")
DOCK_DIR = os.path.join(DATA_DIR, "DOCKING")
INT_DIR = os.path.join(DATA_DIR, "INTERACTION")
IMG_DIR = os.path.join(WORK_DIR, "images")
os.makedirs(IMG_DIR, exist_ok=True)

with open(os.path.join(DATA_DIR, "docking_summary.json"), "r", encoding="utf-8") as f:
    summary = json.load(f)

prot_pdb_path = os.path.join(PROT_DIR, f"{summary['accession_id']}_prot_A.pdb")
lig_sdf_path = os.path.join(LIG_DIR, f"{summary['lig_id']}.sdf")
pose1_pdb_path = os.path.join(DOCK_DIR, f"{summary['lig_id']}_1.pdb")
out_log_path = os.path.join(DOCK_DIR, f"{summary['lig_id']}_output.log")

prot_pdb = open(prot_pdb_path, "r", encoding="utf-8").read()
lig_sdf = open(lig_sdf_path, "r", encoding="utf-8").read()
pose1_pdb = open(pose1_pdb_path, "r", encoding="utf-8").read()

cx, cy, cz = summary["grid_center"]
sx, sy, sz = summary["grid_size"]
pocket_res = summary["pocket_residues"]

# Parse affinities from vina log for overlay badge & chart
modes = []
in_table = False
with open(out_log_path, "r", encoding="utf-8") as f:
    for line in f:
        s = line.strip()
        if s.startswith("-----+"):
            in_table = True
            continue
        if in_table:
            parts = s.split()
            if len(parts) >= 4 and parts[0].isdigit():
                modes.append({
                    "mode": int(parts[0]),
                    "affinity": float(parts[1]),
                    "rmsd_lb": float(parts[2]),
                    "rmsd_ub": float(parts[3]),
                })
            elif not s:
                break

best_aff = modes[0]["affinity"] if modes else None
print(f"Parsed {len(modes)} modes. Best affinity: {best_aff} kcal/mol")

def wrap_html(viewer_html, title, subtitle):
    return f"""<!DOCTYPE html>
<html lang="ru">
<head>
<meta charset="utf-8">
<style>
  * {{ box-sizing: border-box; margin: 0; padding: 0; }}
  body {{
    width: 1200px; height: 760px; overflow: hidden;
    background: #ffffff;
    font-family: 'Segoe UI', Arial, sans-serif;
    display: flex; flex-direction: column;
  }}
  .header {{
    padding: 12px 20px;
    background: #1e293b;
    color: #f8fafc;
    display: flex;
    justify-content: space-between;
    align-items: center;
    border-bottom: 3px solid #0ea5e9;
  }}
  .header h1 {{ font-size: 20px; font-weight: 600; }}
  .header span {{ font-size: 13px; color: #cbd5e1; }}
  .viewport {{
    position: relative;
    flex: 1;
    display: flex;
    justify-content: center;
    align-items: center;
    background: #ffffff;
  }}
  .badge {{
    position: absolute;
    bottom: 14px;
    left: 16px;
    background: rgba(15, 23, 42, 0.86);
    color: #f8fafc;
    padding: 8px 14px;
    border-radius: 8px;
    font-size: 13px;
    line-height: 1.4;
    z-index: 999;
  }}
</style>
</head>
<body>
  <div class="header">
    <h1>{title}</h1>
    <span>{subtitle}</span>
  </div>
  <div class="viewport">
    {viewer_html}
    <div class="badge">{subtitle}</div>
  </div>
</body>
</html>"""

def make_target_html():
    v = py3Dmol.view(width=1200, height=696)
    v.addModel(prot_pdb, "pdb")
    v.setStyle({"model": 0}, {"cartoon": {"color": "spectrum"}})
    v.setBackgroundColor("#ffffff")
    v.zoomTo()
    v.rotate(20, "y")
    v.rotate(-10, "x")
    return wrap_html(
        v._make_html(),
        "a) Подготовленный таргет (1GQ4, цепь A)",
        "PDZ1-домен NHERF (взаимодействие с β2AR) • 90 остатков • 682 атома (без H₂O и Cl⁻)"
    )

def make_ligand_html():
    v = py3Dmol.view(width=1200, height=696)
    v.addModel(lig_sdf, "sdf")
    v.setStyle({"model": 0}, {
        "stick": {"radius": 0.22, "colorscheme": "Jmol"},
        "sphere": {"scale": 0.28, "colorscheme": "Jmol"},
    })
    v.setBackgroundColor("#ffffff")
    v.zoomTo()
    v.rotate(25, "y")
    v.rotate(15, "x")
    return wrap_html(
        v._make_html(),
        "b) 3D-структура исходного лиганда (Альбутерол / ALBT)",
        f"SMILES: {summary['smiles']} • 3D-оптимизация: RDKit ETKDGv3 + {summary['force_field']}"
    )

def make_gridbox_html():
    v = py3Dmol.view(width=1200, height=696)
    v.addModel(prot_pdb, "pdb")
    v.setStyle({"model": 0}, {"cartoon": {"color": "#64748b"}})
    v.addModel(prot_pdb, "pdb")
    v.setStyle({"model": 1}, {})
    v.setStyle({"model": 1, "resi": pocket_res}, {"stick": {"colorscheme": "cyanCarbon", "radius": 0.14}})
    v.addBox({
        "center": {"x": cx, "y": cy, "z": cz},
        "dimensions": {"w": sx, "h": sy, "d": sz},
        "color": "#0284c7",
        "wireframe": True,
    })
    v.setBackgroundColor("#ffffff")
    v.zoomTo({"model": 0})
    v.rotate(30, "y")
    v.rotate(-12, "x")
    v.zoom(0.86)
    return wrap_html(
        v._make_html(),
        "c) Grid Box для AutoDock Vina (1GQ4, цепь A)",
        f"Центр: ({cx:.2f}, {cy:.2f}, {cz:.2f}) Å • Размер: ({sx:.2f} × {sy:.2f} × {sz:.2f}) Å • Остатки кармана GYGF/β2-α2/DSLL"
    )

def make_docking_html():
    v = py3Dmol.view(width=1200, height=696)
    v.addModel(prot_pdb, "pdb")
    v.setStyle({"model": 0}, {"cartoon": {"color": "#64748b"}})
    v.addModel(prot_pdb, "pdb")
    v.setStyle({"model": 1}, {})
    v.setStyle({"model": 1, "resi": pocket_res}, {"stick": {"colorscheme": "whiteCarbon", "radius": 0.12}})
    v.addModel(pose1_pdb, "pdb")
    v.setStyle({"model": 2}, {
        "stick": {"radius": 0.28, "colorscheme": "greenCarbon"},
        "sphere": {"scale": 0.24, "colorscheme": "greenCarbon"},
    })
    v.setBackgroundColor("#ffffff")
    v.zoomTo({"model": 0})
    v.rotate(25, "y")
    v.rotate(-10, "x")
    v.zoom(1.05)
    aff_str = f"{best_aff:.3f} ккал/моль" if best_aff is not None else "N/A"
    return wrap_html(
        v._make_html(),
        "d) Результат докинга (AutoDock Vina v1.2.5 — Поза №1)",
        f"Таргет: 1GQ4 (цепь A) • Лиганд: Альбутерол (ALBT) • Лучшая энергия связывания: {aff_str}"
    )

html_specs = [
    ("1_target_3d", make_target_html()),
    ("2_ligand_3d", make_ligand_html()),
    ("3_grid_box", make_gridbox_html()),
    ("4_docking_result", make_docking_html()),
]

html_paths = []
for name, content in html_specs:
    hp = os.path.join(IMG_DIR, f"{name}.html")
    with open(hp, "w", encoding="utf-8") as f:
        f.write(content)
    html_paths.append((name, hp))

with sync_playwright() as p:
    launch_args = [
        "--use-gl=angle",
        "--use-angle=swiftshader",
        "--enable-webgl",
        "--enable-unsafe-swiftshader",
        "--ignore-gpu-blocklist",
    ]
    browser = None
    for channel in ("msedge", "chrome", None):
        try:
            kwargs = {"headless": True, "args": launch_args}
            if channel:
                kwargs["channel"] = channel
            browser = p.chromium.launch(**kwargs)
            print(f"Launched Chromium via channel={channel}")
            break
        except Exception as e:
            print(f"channel={channel} failed: {e}")
    if browser is None:
        raise RuntimeError("No Chromium/Edge/Chrome browser found for Playwright")
    page = browser.new_page(viewport={"width": 1200, "height": 760})
    for name, hp in html_paths:
        url = "file:///" + hp.replace("\\", "/")
        page.goto(url, wait_until="networkidle")
        page.wait_for_timeout(1800)
        png_path = os.path.join(IMG_DIR, f"{name}.png")
        page.screenshot(path=png_path)
        print(f"Saved screenshot -> {png_path}")
    browser.close()

# Bonus: Affinity bar chart
if modes:
    plt.figure(figsize=(8, 4.5), dpi=150)
    labels = [f"Поза {m['mode']}" for m in modes]
    vals = [m["affinity"] for m in modes]
    colors = ["#0ea5e9" if i == 0 else "#94a3b8" for i in range(len(vals))]
    bars = plt.bar(labels, vals, color=colors, edgecolor="#1e293b", linewidth=0.7)
    plt.axhline(0, color="#1e293b", linewidth=0.8)
    for bar, v in zip(bars, vals):
        plt.text(bar.get_x() + bar.get_width() / 2, v - 0.18, f"{v:.2f}",
                 ha="center", va="top", fontsize=9, fontweight="bold", color="#0f172a")
    plt.ylabel("Энергия связывания (ккал/моль)", fontsize=10)
    plt.title("Результаты докинга AutoDock Vina: Альбутерол → 1GQ4 (цепь A)", fontsize=11, fontweight="bold")
    plt.ylim(min(vals) - 0.8, 0.2)
    plt.grid(axis="y", linestyle="--", alpha=0.4)
    plt.tight_layout()
    chart_path = os.path.join(IMG_DIR, "5_docking_scores.png")
    plt.savefig(chart_path)
    plt.close()
    print(f"Saved chart -> {chart_path}")
