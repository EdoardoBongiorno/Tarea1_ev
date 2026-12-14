# grupoEB-MB_tarea_evaluable_01

**Asignatura:** Bioinformática y Análisis Genómico (Curso 2026/2027)  
**Grupo:** EB-MB — Edoardo Bongiorno y Martina Bertolini  
**Lenguaje:** Python 3.11 (`PyDESeq2`, `gseapy`, `pandas`, `numpy`, `scipy`, `matplotlib`, `seaborn`) y `Snakemake`

## Estructura y datos de entrada
Antes de ejecutar el flujo, colocar los ficheros crudos en `data/raw/` (excluidos del repositorio mediante `.gitignore`):
- `data/raw/counts.csv.gz`
- `data/raw/metadata.csv.gz`

## Cómo ejecutar el flujo
```bash
conda env create -p ./.venv -f environment.yml
conda activate ./.venv
snakemake -n
snakemake
snakemake --rulegraph | dot -Tpng > results/rulegraph.png
```

## Dónde quedan los resultados
- `results/full/`: muestras, resultados completos de DESeq2 (`deseq2_results.tsv`), genes DE (`de_genes.tsv`), gráficos (`volcano_plot.png`, `ma_plot.png`) y tablas/figuras de enriquecimiento (`enrichr_*.tsv`, `enrichr_*.png`).
- `results/n{n}_s{seed}/`: muestras y resultados de expresión diferencial para cada tamaño `n` y semilla `seed` (y enriquecimiento para `n3_s1`).
- `results/summary/`: tabla agregada de genes DE (`n_de.tsv`), métricas de estabilidad (`metrics.tsv`, `metrics.png`) y tiempos de ejecución (`benchmark.png`).
- `benchmarks/` y `logs/`: métricas de rendimiento y registros de ejecución de cada regla.
- `informe.pdf`: informe científico con la metodología, resultados y discusión.
