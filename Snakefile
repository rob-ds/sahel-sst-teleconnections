# Pipeline reproducible: descarga -> preprocesado -> análisis -> figuras.
# Esqueleto inicial; las reglas se rellenan por fases.
#
#   snakemake -c4            # ejecuta todo
#   snakemake -n             # dry-run (muestra el plan)
#   snakemake figures        # objetivo concreto

configfile: "config/config.yaml"

# Objetivo final por defecto: las figuras del artículo.
rule all:
    input:
        "figures/Fig1_MCA1_sst_pcp_time_series_patterns.png",
        # Fig2 … Fig7 se añaden en la Fase 5.

# --- Fase 2: descarga (placeholder) ---
rule download:
    output:
        touch("data/raw/.downloaded")
    shell:
        "python scripts/01_download.py"

# --- Fase 3: preprocesado (placeholder) ---
rule preprocess:
    input:
        "data/raw/.downloaded"
    output:
        touch("data/processed/.preprocessed")
    shell:
        "python scripts/02_preprocess.py"

# --- Fase 4: análisis MCA (placeholder) ---
rule mca:
    input:
        "data/processed/.preprocessed"
    output:
        touch("data/processed/.mca")
    shell:
        "python scripts/03_run_mca.py"

# --- Fase 5: figuras (placeholder) ---
rule figures:
    input:
        "data/processed/.mca"
    output:
        "figures/Fig1_MCA1_sst_pcp_time_series_patterns.png"
    shell:
        "python scripts/04_make_figures.py"
