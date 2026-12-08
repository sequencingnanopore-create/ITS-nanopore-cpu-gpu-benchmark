
#!/usr/bin/env python3

from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED
import csv

BASE = Path("/mnt/d/Documentos/Proyectos/Reproceso_MinION")
OUT_DIR = BASE / "results" / "sanger_comparison"
ZIP_PATH = OUT_DIR / "sanger_diagnostics.zip"

CPU_DIR = BASE / "results" / "CPU"
GPU_DIR = BASE / "results" / "GPU"
SANGER_DIR = BASE / "SANGER" / "pairwise"

BARCODES = [f"B{i}" for i in range(37, 57)]

SANGER_FILES = [
    "HPI23.fasta",
    "HP9.fasta",
    "HBAN19.fasta",
    "HPIÑ1.fasta",
    "HBAN8.fasta",
]

files = {}
manifest = []

def add_file(path, category):
    path = Path(path)

    if not path.is_file():
        return

    try:
        relative = path.relative_to(BASE).as_posix()
    except ValueError:
        relative = f"external/{path.name}"

    files[relative] = path
    manifest.append((category, relative, str(path)))

# 1. Consensos finales CPU: conservar TODOS los candidatos encontrados.
for barcode in BARCODES:
    for path in CPU_DIR.rglob("polished_best.fasta"):
        if barcode in str(path.parent.parent):
            if path.parent.name == "VSEARCH":
                add_file(path, f"{barcode}_CPU_final")

# 2. Consensos finales GPU: conservar TODOS los candidatos encontrados.
for barcode in BARCODES:
    for path in GPU_DIR.rglob("nonchimeras.fasta"):
        if barcode in str(path.parent):
            if path.parent.name == "UCHIME":
                add_file(path, f"{barcode}_GPU_final")

# 3. Secuencias Sanger originales.
for filename in SANGER_FILES:
    add_file(SANGER_DIR / filename, "Sanger")

# 4. Resultados previos de comparación.
for filename in [
    "barcode_level_results.tsv",
    "stage_summary.tsv",
]:
    add_file(OUT_DIR / filename, "comparison_results")

# 5. Código de comparación guardado en esta carpeta.
for path in OUT_DIR.glob("*.py"):
    add_file(path, "comparison_script")

# 6. Crear manifiesto y ZIP.
OUT_DIR.mkdir(parents=True, exist_ok=True)

with ZipFile(ZIP_PATH, "w", ZIP_DEFLATED) as z:
    for relative, path in sorted(files.items()):
        z.write(path, arcname=f"files/{relative}")

    lines = [
        "category\tarchive_path\toriginal_path",
        *[
            f"{category}\tfiles/{relative}\t{original}"
            for category, relative, original in manifest
        ],
    ]
    z.writestr("manifest.tsv", "\n".join(lines) + "\n")

print(f"Archivos recopilados: {len(files)}")
print(f"ZIP creado: {ZIP_PATH}")
print("\nArchivos por categoría:")

for category in sorted(set(item[0] for item in manifest)):
    count = sum(item[0] == category for item in manifest)
    print(f"  {category}: {count}")

print("\nConsensos que no se encontraron:")
for barcode in BARCODES:
    for pipeline, root, filename, parent in [
        ("CPU", CPU_DIR, "polished_best.fasta", "VSEARCH"),
        ("GPU", GPU_DIR, "nonchimeras.fasta", "UCHIME"),
    ]:
        found = any(
            barcode in str(p.parent.parent if pipeline == "CPU"
                           else p.parent)
            and p.parent.name == parent
            for p in root.rglob(filename)
        )
        if not found:
            print(f"  {barcode} {pipeline}")