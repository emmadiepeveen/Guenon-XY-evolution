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
