# Software environments

| Environment | Type | Used by |
|-------------|------|---------|
| `guenons` | conda (`guenons.yml`) | `minimap2_X_vs_Y.sh`, `lastz_self_alignment.sh`, `ampliconic_sequence_detection_winnowmap.sh`, `seq_class_annotation.ipynb`, `ampliconic_gene_detection.ipynb`, `scaffold_search_pipeline.ipynb` |
| `cattest` | conda (`cattest.yml`) | `run_cat.sh` |
| `tiberius` | conda (`tiberius.yml`) + Singularity | `run_tiberius.sh` |
| `agptpf` | conda (`agptpf.yml`) | `pretext-to-asm` |
| CACTUS | Singularity container | `run_cactus.sh`, `run_halsynteny.sh`, `run_halcoverage.sh`, `mash_distances.sh` |
| RepeatMasker | cluster module | `repeatmasker.sh` |
| pbmm2 | cluster module | `repeatmasker.sh` |
| pbmm2 | cluster module | `.` |

The conda environments can be recreated with `conda env create -f envs/<name>.yml`. See [Containers](#containers) for the Singularity images.


## Containers

Some tools were run inside Singularity containers: single files that contain the program and all its dependencies. The images are too large for GitHub, but can be downloaded with:

    singularity pull cactus_v2.9.0.sif docker://quay.io/comparative-genomics-toolkit/cactus:v2.9.0

Tiberius (v2.0.0) downloads its own container when run with `tiberius.py --singularity`.

Commands are run inside a container with `singularity exec --bind <data folder> <image.sif> <command>`; see `04_comparative/01_synteny_alignability/run_cactus.sh` for an example.
