# Graph vs Linear SV Calling for ONT (GPU) — Nextflow Pipeline (Marauder’s Graph)

This repository contains a **GPU‑accelerated Nextflow pipeline** that compares **graph-based** read mapping (VG **giraffe**) against **linear** mapping (minimap2) for Oxford Nanopore (ONT) long reads, then performs **structural variant (SV)** calling with **Sniffles2**, and (optionally) evaluates results with **Truvari** against per‑sample truth sets.

> TL;DR: Point the pipeline at your ONT FASTQs, provide the graph indices (`.gbz`, `.dist`, `.min`, and path/dict) plus a linear reference FASTA, and it will produce SV calls for both branches and an optional Truvari benchmark.

---

## Features

- **Two alignment strategies in one run**
  - **Graph branch:** VG `giraffe` (GPU via a Parabricks/VG container), using GBZ graph + distance/minimizer indices.
  - **Linear branch:** `minimap2` (GPU build) to a standard linear reference.
- **SV calling** with **Sniffles2** on both branches.
- **Optional benchmarking** with **Truvari** (`--truth_dir`), producing precision/recall and summary reports.
- **Coverage ladders (optional):** if you provide subsampled reads (e.g., `*.cov10.fq.gz`, `*.cov5.fq.gz`) the pipeline will run those coverage tiers alongside **full** reads.
- **Nextflow DSL2** with Slurm + Apptainer/Singularity support out‑of‑the‑box.

---

## Requirements

- **GPU node** with recent NVIDIA drivers/CUDA.
- **Nextflow** ≥ 22.10 (DSL2).
- **Apptainer/Singularity** ≥ 1.1 (or compatible).
- **Containers / tools**
  - A Parabricks (or compatible) SIF that includes **vg giraffe** (GPU) and **minimap2** (GPU) binaries. Set via `params.parabricks_sif` in your `nextflow.config`.
  - **Sniffles2** and **Truvari** available on the host (e.g., micromamba/conda env), or containerize them if you prefer. The pipeline can activate `params.sniffles_env` before running Sniffles.
- **Scheduler** (recommended): **Slurm**. You can adapt to other executors if needed.

---

## Inputs

- **`--fastq_dir`**: Directory with ONT FASTQs. Filenames should encode the **sample ID** (e.g., `SAMPLE123.fastq.gz` or `SAMPLE123.fq.gz`).  
  _Optional coverage sets:_ if you include `subsampled/*.cov10.fq.gz` and/or `subsampled/*.cov5.fq.gz`, those will be run too.
- **`--samples`**: A text file with **one sample ID per line** (matching the FASTQ prefix). Example:
  ```text
  HG00106
  HG00250
  HG00733
  ```
- **Graph indices** (required for the graph branch):
  - **`--gbz`**: GBZ graph (`.gbz`)
  - **`--dist`**: distance index (`.dist`)
  - **`--min`**: minimizer index (`.min`)
  - **`--ref_paths`** (or `--paths` in some setups): reference path dictionary/index (e.g., `.dict` or `.paths` corresponding to the GBZ build)
- **Linear reference FASTA** (for linear alignment and benchmarking):
  - **`--linear_ref_fa`**: FASTA used by minimap2 for the linear branch
  - **`--ref_fa`**: FASTA used by Truvari benchmarking (often the same as `--linear_ref_fa`)
- **`--truth_dir`** (optional): folder containing per‑sample truth VCFs named `<sample>.truth.sv.vcf.gz` (and index). Enables the Truvari benchmark step.
- **`--outdir`**: Output directory (created if not present). Defaults to a sibling of `--fastq_dir` if not provided.

> Example run command (paths shown **only as an example**—replace with your own):  
> `nextflow run main.nf -profile slurm \`  
> `  --fastq_dir /path/to/fastq \`  
> `  --truth_dir /path/to/truth_vcfs \`  
> `  --samples   /path/to/samples.txt \`  
> `  --gbz       /path/to/graph.gbz \`  
> `  --dist      /path/to/graph.dist \`  
> `  --min       /path/to/graph.min \`  
> `  --ref_paths /path/to/graph.dict \`  
> `  --ref_fa    /path/to/ref.fa \`  
> `  --linear_ref_fa /path/to/ref.fa \`  
> `  --outdir    /path/to/outdir`

_A command similar to the above was used during development._ fileciteturn0file0

---

## How it works (Workflow)

1. **Preflight checks & channel building**
   - Validates required params, reads the `--samples` list, and discovers FASTQs under `--fastq_dir`.
   - If coverage‑tier FASTQs exist (e.g., `*.cov10.fq.gz`, `*.cov5.fq.gz`), the pipeline creates **full**, **cov10**, and **cov5** tracks per sample.
2. **Alignment (two parallel branches)**
   - **Graph/GPU (VG giraffe)**: uses the provided `--gbz`, `--dist`, `--min`, and `--ref_paths` to map reads and produce a coordinate‑sorted **BAM** + **BAI** (ONT semantics via `ont2bam`).
   - **Linear/GPU (minimap2)**: maps reads to `--linear_ref_fa`, producing a coordinate‑sorted **BAM** + **BAI**.
3. **SV calling (Sniffles2)**
   - Runs **Sniffles2** per `{sample, coverage, branch}` to produce `*.sv.vcf.gz` (+ index).
   - The pipeline can auto‑tune minimal support thresholds by coverage tier (you may override via params; see “Tuning” below).
4. **Benchmarking (optional, Truvari)**
   - If `--truth_dir` is given and `<sample>.truth.sv.vcf.gz` exists, runs **Truvari** with typical long‑read SV settings (e.g., `--sizemin 50`, similarity/size thresholds, `--refdist 500`, `--passonly`) and writes a per‑branch report folder.
5. **Collect & organize outputs**
   - Results are grouped by sample and coverage under `--outdir`.

---

## Output structure (example)

```
outdir/
  HG00106/
    full/
      graph/
        HG00106.full.graph.bam
        HG00106.full.graph.bam.bai
        HG00106.full.graph.sniffles.vcf.gz
        HG00106.full.graph.sniffles.vcf.gz.tbi
        HG00106.full.graph.truvari/           # if truth provided
      linear/
        HG00106.full.linear.bam
        HG00106.full.linear.bam.bai
        HG00106.full.linear.sniffles.vcf.gz
        HG00106.full.linear.sniffles.vcf.gz.tbi
        HG00106.full.linear.truvari/          # if truth provided
    cov10/ ... (same layout if cov10 FASTQs exist)
    cov5/  ... (same layout if cov5 FASTQs exist)
  HG00250/
  HG00733/
```

Exact filenames may vary slightly, but the **directory hierarchy** and artifacts (BAM/BAI, SV VCF/Index, optional Truvari directory) will match the pattern above.

---

## Configuration & profiles

Edit `nextflow.config` for your system. A minimal Slurm + Apptainer sketch:

```groovy
process.executor = 'slurm'

apptainer {
  enabled    = true
  autoMounts = true
  // add your site‑specific binds, e.g. shared data mounts
  runOptions = '--nv --bind /data --bind /ref'
}

params {
  // Container with GPU builds of vg/minimap2 (Parabricks or equivalent)
  parabricks_sif = '/path/to/parabricks_or_vg_gpu.sif'

  // Environment name for Sniffles2 (if using micromamba/conda on host)
  sniffles_env = 'sniffles2'
}

process {
  withName: 'GIRAFFE_GPU' { cpus = 32; memory = '240 GB'; time = '24h'; clusterOptions = '--gres=gpu:1' }
  withName: 'MM2_GPU'     { cpus = 32; memory = '240 GB'; time = '24h'; clusterOptions = '--gres=gpu:1' }
  withName: 'SNIFFLES2_CALL' { cpus = 32; memory = '128 GB'; time = '8h' }
  withName: 'TRUVARI_BENCH_*' { cpus = 8; memory = '24 GB'; time = '6h' }
}

profiles {
  slurm { params {} }  // add site‑specific account/queue if needed
}
```

> **Mask your site‑specific paths and accounts.** Keep cluster account flags (e.g., `-A ...`) and private mount points **out** of the public repo, or place them in a private profile not committed to Git.

---

## Usage

### Basic run (both branches + optional Truvari)
```bash
nextflow run main.nf -profile slurm \
  --fastq_dir /path/to/fastq \
  --samples /path/to/samples.txt \
  --gbz /path/to/graph.gbz \
  --dist /path/to/graph.dist \
  --min /path/to/graph.min \
  --ref_paths /path/to/graph.dict \
  --ref_fa /path/to/ref.fa \
  --linear_ref_fa /path/to/ref.fa \
  --truth_dir /path/to/truth_vcfs \   # optional
  --outdir /path/to/outdir
```

### Tips
- Add Nextflow reports:
  ```bash
  -with-report report.html -with-timeline timeline.html -with-dag flowchart.dot
  ```
- If your graph and linear reference are the **same assembly**, you can point `--ref_fa` and `--linear_ref_fa` to the same FASTA.
- If you only want **one branch**, you can comment out the other branch in `main.nf` or add a param flag and wrap that branch with `when:` guards.

---

## Tuning & parameters

- **Sniffles2 thresholds**: the pipeline sets sensible defaults and may vary by coverage tier (e.g., a lower support for `cov5` than for `full`). You can expose params like `--support.full 10 --support.cov10 6 --support.cov5 3` in `main.nf` or override internally to suit your data.
- **Truvari criteria**: commonly used long‑read SV settings are applied (e.g., `--sizemin 50`, similarity/size thresholds, `--refdist 500`, `--passonly`). Adjust inside the Truvari process if your truth set demands different criteria.
- **Resources**: increase `cpus`, `memory`, and walltime in `nextflow.config` if your datasets are larger or if you enable more coverage tiers.

---

## Reproducibility

- All steps are containerized or pinned to environments (`params.parabricks_sif`, `params.sniffles_env`).
- Nextflow manages work directories and caches successful steps automatically.
- Consider publishing a manifest in `nextflow.config` (name, version) for clarity.

---

## Troubleshooting

- **“Cannot find GBZ/DIST/MIN/PATHS”** → verify the four graph index files match and were built from the same graph.
- **GPU not visible inside container** → ensure `--nv` is enabled and drivers/CUDA match your container.
- **Sniffles/Truvari not found** → either (a) install via micromamba/conda on the host and set `params.sniffles_env`, or (b) wrap them in containers.
- **No cov10/cov5 runs** → the pipeline only enables coverage tiers if matching FASTQs exist under `fastq_dir/subsampled/`.

---

## Citation / Credits

- **VG giraffe**, **minimap2**, **Sniffles2**, **Truvari** — please cite the respective tools in any publications.
- If you use a Parabricks/VG GPU container, follow NVIDIA’s licensing/citation guidance.

---

## License

Choose a license (e.g., MIT) and add `LICENSE` to the repo.

---

## Acknowledgements

Thanks to contributors and upstream tool authors. This pipeline was tested on ONT human data; feedback and PRs are welcome.
