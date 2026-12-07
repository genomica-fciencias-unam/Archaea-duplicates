# Optimizaciones de Cómputo y Paralelización con SGE (Sun Grid Engine)

Este documento resume las decisiones de ingeniería computacional y paralelización que aplicamos para ejecutar el flujo completo de genómica comparativa sobre **1,829 genomas de Archaea** (**978 especies dereplicadas** y **2,939,253 proteínas**) y contra el universo taxonómico de **eggNOG v5** (**21.8 millones de proteínas** en 5,090 especies) en tiempos prácticos dentro de un clúster HPC con **Sun Grid Engine (SGE)**.

---

## 1. Mapa de trabajos SGE y asignación de recursos

En lugar de mandar trabajos monolíticos enormes que pasan horas esperando nodos desocupados, diseñamos cada etapa pesada como un **arreglo de tareas SGE (`#$ -t 1-N`)** con tareas "angostas" (2 núcleos y 8–14 GB de RAM por tarea). Esto aprovecha el *backfilling* del planificador SGE y evita cancelaciones por exceso de memoria (`h_vmem`).

| Plantilla SGE | Tarea en el pipeline | Arreglo SGE (`-t`) | Núcleos (`-pe smp`) | Memoria (`h_vmem`) | Estrategia de paralelización |
|---|---|---:|---:|---:|---|
| [`sge_05_eggnog_opt3.sh`](../scripts/sge_templates/sge_05_eggnog_opt3.sh) | Anotación funcional `eggNOG-mapper` (`-m diamond`) | `1-16` (16 tareas) | 2 | 14 GB | 16 bloques FASTA repartidos en *round-robin* (`egg_chunk_01..16.faa`) |
| [`sge_06_hgt_layer1_diamond.sh`](../scripts/sge_templates/sge_06_hgt_layer1_diamond.sh) | Capa 1 HGT: DIAMOND vs. eggNOG v5 (`75,246` prots) | `1-16` (16 tareas) | 2 | 14 GB | 16 bloques *round-robin* (`l1_chunk_01..16.faa`) con ajuste de RAM en DIAMOND |
| [`sge_07_hgt_layer3_iqtree.sh`](../scripts/sge_templates/sge_07_hgt_layer3_iqtree.sh) | Capa 3 HGT: 300 árboles ML (`MAFFT` + `trimAl` + `IQ-TREE 3`) | `1-30` (30 tareas) | 2 | 10 GB | Lotes de **10 familias por tarea** leídos por rango de líneas con `sed` |
| [`sge_11_tnp_bacteria_uncapped.sh`](../scripts/sge_templates/sge_11_tnp_bacteria_uncapped.sh) | Búsqueda sin tope (`--max-target-seqs 0`) de 2,086 Tnp vs. eggNOG v5 | 1 trabajo | 4 | 16 GB | 4 hilos + `--block-size 2.0 --index-chunks 2` sobre consulta compacta |
| [`sge_15_shared_tnp_iqtree.sh`](../scripts/sge_templates/sge_15_shared_tnp_iqtree.sh) | Top 12 árboles ML inter-dominio (Archaea + Bacteria) | `1-12` (12 tareas) | 2 | 10 GB | 1 tarea SGE dedicada por cada familia compartida |
| [`sge_16_sensitivity.sh`](../scripts/sge_templates/sge_16_sensitivity.sh) | Barrido MMseqs2 30%–95% (241 especies × 8 umbrales = 1,928 corridas) | `1-16` (16 tareas) | 2 | 8 GB | Reparto módulo `(i % 16)` directo en Python (`--task-id` / `--n-tasks`) |
| [`sge_99_postprocess.sh`](../scripts/sge_templates/sge_99_postprocess.sh) | Orquestador final (`08`, `09`, `10`, `12` y `13`) | 1 trabajo | 2 | 16 GB | Encadenamiento automático vía `-hold_jid` al terminar las colas previas |

---

## 2. Optimizaciones clave aplicadas

### 2.1. Reducción del espacio de búsqueda antes de paralelizar (~20× menos cómputo)
- **Anotación por representantes de clústeres globales al 40% (`04` → `sge_05`)**: correr `eggNOG-mapper` sobre las **2,939,253** proteínas individuales de las 978 especies habría requerido días de cómputo redundante. Como las proteínas dentro de un mismo clúster global al 40% (`-c 0.7 --cov-mode 0`) comparten arquitectura de dominios y COG, el script [`04_prep_eggnog_and_layer2.py`](../scripts/04_prep_eggnog_and_layer2.py) extrae únicamente los representantes de todos los clústeres con ≥ 2 proteínas más una muestra aleatoria de 20,000 huérfanos de control (~140k secuencias en total). Así logramos una reducción de **~20× en volumen de búsqueda** manteniendo una cobertura anotada del **94.2%** (`2,769,105` proteínas) y sin sesgar el fondo de copia única para las pruebas exactas de Fisher.
- **Muestreo taxonómicamente balanceado en Capa 1 HGT y sensibilidad 30%–95%**: en lugar de sobremuestrear linajes densos como Halobacteria, tanto Capa 1 (`197` especies: 100% de outliers + hasta 15 por clase) como el barrido de sensibilidad (`241` especies: hasta 18 por clase, tope de 40 en Halobacteria) cubren las **23 clases GTDB** en una fracción del tiempo de cómputo.

### 2.2. Balanceo de carga real (evitando nodos rezagados o *stragglers*)
- **División *round-robin* (`written % 16`)**: al particionar `egg_chunk_01..16.faa` y `l1_chunk_01..16.faa` en el script 04, las secuencias se asignan de manera alternada entre los 16 archivos. Como los archivos fuente suelen estar ordenados por tamaño de clúster o por genoma/clase (p. ej., proteomas grandes de Halobacteria al principio), cortar en bloques contiguos dejaría a un par de tareas tardando mucho más que el resto. El reparto *round-robin* iguala longitudes y tiempos de ejecución entre los 16 nodos.
- **Agrupamiento en lotes de 10 árboles (`sge_07`)**: lanzar 300 trabajos independientes de IQ-TREE 3 satura la cola de SGE y añade sobrecarga de activación de entornos Conda en cada tarea. Agruparlos en **30 tareas de 10 familias** (`START_LINE=$(( (SGE_TASK_ID - 1) * 10 + 2 ))`) mantiene alta paralelización con mínima sobrecarga del planificador.
- **Particionamiento sin colisiones de escritura (`sge_16`)**: cada tarea del barrido de sensibilidad escribe su propio archivo `sens_chunk_XX.tsv` procesando solo los índices `(i % n_tasks) == (task_id - 1)`, eliminando condiciones de carrera (*race conditions*) en disco compartido.

### 2.3. Control fino de RAM y caché en DIAMOND
Alinear contra los 21.8 millones de proteínas de `eggnog_proteins.dmnd` puede disparar el uso de RAM por encima de los límites del nodo SGE (`h_vmem`) si se dejan los valores por defecto:
- En [`sge_06_hgt_layer1_diamond.sh`](../scripts/sge_templates/sge_06_hgt_layer1_diamond.sh) ajustamos `--block-size 1.0 --index-chunks 4` con `--threads 2`, manteniendo el pico de memoria cómodamente por debajo de **14 GB** por tarea en las 16 tareas simultáneas.
- En [`sge_11_tnp_bacteria_uncapped.sh`](../scripts/sge_templates/sge_11_tnp_bacteria_uncapped.sh) usamos `--block-size 2.0 --index-chunks 2` con `--threads 4` y `h_vmem=16G`, acelerando la búsqueda sin tope (`--max-target-seqs 0`) de las 2,086 familias de transposasas.

### 2.4. Aislamiento de I/O en disco local (`/tmp`) y limpieza de intermedios
- **Temporales locales por tarea en `eggNOG-mapper` (`sge_05`)**: ejecutar 16 instancias simultáneas escribiendo temporales sobre un sistema de archivos en red (NFS) genera un cuello de botella severo de I/O. Cada tarea crea un directorio único local `TMP_BASE="/tmp/${USER}.${JOB_ID}.${SGE_TASK_ID}"` (con respaldo automático en `${WORK_DIR}` si `/tmp` no está disponible), exporta `TMPDIR`, `TMP`, `TEMP` y `--temp_dir`, y borra el directorio al finalizar.
- **Limpieza inmediata de intermedios filogenéticos (`sge_07` y `sge_15`)**: al concluir cada árbol de IQ-TREE 3 se eliminan los archivos temporales grandes (`.aln.faa`, `.bionj`, `.ckp.gz`, `.mldist`, `.splits.nex`), conservando los `.treefile` finales y evitando saturar la cuota de disco.
- **Directorios temporales efímeros en Python (`03`, `16`, `18`)**: todas las bases temporales de MMseqs2 y DIAMOND se crean dentro de `tempfile.TemporaryDirectory()`, garantizando limpieza automática incluso si ocurre un error.

### 2.5. Idempotencia y reanudación sin pérdida de cómputo
En un clúster compartido siempre puede reiniciarse un nodo o vencer un límite de cola. Por eso [`sge_05_eggnog_opt3.sh`](../scripts/sge_templates/sge_05_eggnog_opt3.sh), [`sge_06_hgt_layer1_diamond.sh`](../scripts/sge_templates/sge_06_hgt_layer1_diamond.sh) y [`sge_07_hgt_layer3_iqtree.sh`](../scripts/sge_templates/sge_07_hgt_layer3_iqtree.sh) comprueban antes de calcular si el archivo de salida ya existe y no está vacío (`if [[ -s "$OUT" ]]; then ...`). Así, relanzar un arreglo completo salta instantáneamente lo ya completado y ejecuta únicamente los bloques o árboles faltantes.

### 2.6. Procesamiento en flujo (*streaming*) y estructuras eficientes en Python
- **Una sola pasada por los 978 proteomas (`04_prep_eggnog_and_layer2.py`)**: en una única lectura de cada `.faa.gz` de Prodigal se calculan las estadísticas composicionales (`|Delta GC|`), la distancia mínima a transposasas mediante búsqueda binaria (`bisect.bisect_left`, complejidad `O(log k)` por ORF) y se escriben los 16 bloques FASTA de Capa 1, sin retener 2.9 millones de secuencias en RAM.
- **Streaming por consulta en Capa 1 (`09_analyze_hgt_layer1.py`)**: aprovecha que DIAMOND escribe todos los hits de cada proteína de forma contigua para procesar millones de alineamientos en flujo constante de memoria.
- **Extracción dirigida sin descomprimir eggNOG (`15_prep_shared_tnp_trees.py`)**: ejecuta `diamond getseq --db eggnog_proteins.dmnd` una sola vez leyendo por tubería (`stdout`) y reteniendo únicamente los IDs bacterianos de las Top 12 familias de transposasas.

---

## 3. Ejecución encadenada recomendada en SGE (`-hold_jid`)

Una de las ventajas más prácticas de SGE es poder encadenar el post-procesamiento para que arranque automáticamente en cuanto terminen los trabajos paralelos previos, sin intervención manual:

```bash
# 1. Preparar bloques para eggNOG, Capa 1 HGT y 300 familias Capa 3 (y calcular Capa 2)
python3 scripts/04_prep_eggnog_and_layer2.py "$ARCHAEA_DATA_DIR" "$WORK_DIR"

# 2. Lanzar en paralelo las cuatro colas pesadas de SGE
qsub -v WORK_DIR="$WORK_DIR",EGGNOG_DB_DIR="$EGGNOG_DB_DIR",EGGNOG_ENV=eggnog_env \
    scripts/sge_templates/sge_05_eggnog_opt3.sh

qsub -v WORK_DIR="$WORK_DIR",EGGNOG_DMND="$EGGNOG_DMND" \
    scripts/sge_templates/sge_06_hgt_layer1_diamond.sh

qsub -v WORK_DIR="$WORK_DIR",ARCHAEA_ENV=archaea-duplicates \
    scripts/sge_templates/sge_07_hgt_layer3_iqtree.sh

qsub -v ARCHAEA_DATA_DIR="$ARCHAEA_DATA_DIR",WORK_DIR="$WORK_DIR",EGGNOG_DMND="$EGGNOG_DMND" \
    scripts/sge_templates/sge_11_tnp_bacteria_uncapped.sh

# 3. Encadenar el post-procesamiento automático (08, 09, 10, 12 y 13) con -hold_jid
qsub -hold_jid eggnog_opt3,hgt_l1_dmd,hgt_l3_tree,tnp_bac_uncap \
    -v SCRIPTS=scripts,ARCHAEA_DATA_DIR="$ARCHAEA_DATA_DIR",WORK_DIR="$WORK_DIR",EGGNOG_TAXA_DB="$EGGNOG_TAXA_DB",ARCHAEA_ENV=archaea-duplicates \
    scripts/sge_templates/sge_99_postprocess.sh

# 4. Controles paralelos independientes (sensibilidad 30%-95% y árboles Top 12 Tnp)
qsub -v SCRIPTS=scripts,ARCHAEA_DATA_DIR="$ARCHAEA_DATA_DIR",WORK_DIR="$WORK_DIR",ARCHAEA_ENV=archaea-duplicates \
    scripts/sge_templates/sge_16_sensitivity.sh

# (Tras finalizar sge_11 y correr scripts/15_prep_shared_tnp_trees.py):
qsub -v WORK_DIR="$WORK_DIR",ARCHAEA_ENV=archaea-duplicates \
    scripts/sge_templates/sge_15_shared_tnp_iqtree.sh
```
