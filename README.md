# ITS Nanopore CPU vs. GPU Benchmark

- Zenodo Archive (v1.1.0): https://doi.org/10.5281/zenodo.23217987 (`10.5281/zenodo.23217987`)
- `reproducibility_upload/results/cpu_optuna/`: `optuna_trials.json` y `best_params.json` de los 28 barcodes.
- `pipeline/`, `scripts/`, `taxonomy/` y `mappings/`: scripts de flujo, validación/Sanger, taxonomía (889 CPU / 171 GPU) y mapeos.
- `tables/`: tablas suplementarias y datos de figuras (incluidos R4 y R5 si aplican).
- `docs/`: documentación de comandos de basecalling (`HPC_basecalling_commands.md`).
- `archive/`: versiones archivadas (incluida la función normalizada con `seed=42` y pruebas `optuna_test*`).

Nota (Sección 4.8): La versión exacta del script optimizador que ejecutó los resultados reportados no se conservó idéntica en su forma final; la consistencia de los puntajes y resultados se verificó mediante los archivos JSON registrados y el script de validación incluido en el repositorio.
