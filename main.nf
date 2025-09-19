
// =============================================================
// GPU-ONLY main.nf — Graph (giraffe) vs Linear (minimap2) SV pipeline
// - Mapping: Parabricks GPU (giraffe + ont2bam)
// - SV calling: Sniffles2 (CPU) on both BAMs
// - Benchmark: Truvari (CPU) for both branches
// - Fast preflight checks for required params (fixes `val gbz` null)
// =============================================================

nextflow.enable.dsl = 2

// ---------------- Params ----------------
params.fastq_dir       = ".../1KG_ONT_OUT/fastq_merged"
params.samples         = ".../1KG_ONT_OUT/samples2.txt"
params.outdir          = "${params.fastq_dir}/../graphSV_saga"
params.truth_dir       = "${params.fastq_dir}/../truth_vcf"   // expects <sample>.truth.sv.vcf.gz

// Linear reference (CHM13/T2T recommended)
params.linear_ref_fa   = ".../1KG_ONT_VIENNA_t2t.fa"

// Test mode: reuse one FASTQ for all coverages (full, cov10, cov5)
params.test_fastq      = null

// Graph resources — Parabricks giraffe requires GBZ + indexes
params.gbz             = null
params.min             = null
params.dist            = null
params.paths           = null

// Parabricks SIF (GPU container)
params.parabricks_sif  = "..../4.5.1.sif"

// coverage-aware minsupport for Sniffles
params.support         = [ full:5, cov10:3, cov5:2, default:3 ]

// Micromamba env names you already created (CPU post-steps)
params.sniffles_env    = "sniffle_env"
params.truvari_env     = "truvari"

// ---------------- Preflight checks ----------------
// Fail early with a helpful message instead of null-channel errors
if( !params.gbz )   error "Required: --gbz /path/to/graph.gbz (Parabricks giraffe)"
if( !params.min )   error "Required: --min /path/to/graph.min (Parabricks giraffe)"
if( !params.dist )  error "Required: --dist /path/to/graph.dist (Parabricks giraffe)"
if( !params.paths ) error "Required: --paths /path/to/graph.paths (Parabricks giraffe)"
if( !file(params.parabricks_sif).exists() ) error "Parabricks SIF not found: ${params.parabricks_sif}"
if( !file(params.linear_ref_fa).exists() )  error "linear_ref_fa not found: ${params.linear_ref_fa}"

workflow {
  // 1) optional sample list
  def sample_list = file(params.samples).exists() ? file(params.samples).text.readLines().findAll{ it } : []

  // 2) Build reads_all
  def reads_all
  if (params.test_fastq) {
    def fq = file(params.test_fastq)
    if (!fq.exists()) error "test_fastq not found: ${fq}"

    def sid = sample_list ? sample_list[0] : fq.getBaseName().replaceFirst(/\.(fastq|fq)(\.gz)?$/, '')
    def full  = Channel.of( tuple(sid, 'full',  fq) )
    def cov10 = Channel.of( tuple(sid, 'cov10', fq) )
    def cov5  = Channel.of( tuple(sid, 'cov5',  fq) )
    reads_all = full.mix(cov10).mix(cov5)
  }
  else {
    def full  = Channel.fromPath("${params.fastq_dir}/*.union.fq.gz")
                       .map{ f -> tuple(f.name.replace('.union.fq.gz',''),'full',  file(f)) }
    def cov10 = Channel.fromPath("${params.fastq_dir}/subsampled/*.cov10.fq.gz")
                       .map{ f -> tuple(f.name.replace('.cov10.fq.gz',''),'cov10', file(f)) }
    def cov5  = Channel.fromPath("${params.fastq_dir}/subsampled/*.cov5.fq.gz")
                       .map{ f -> tuple(f.name.replace('.cov5.fq.gz',''), 'cov5', file(f)) }
    reads_all = full.mix(cov10).mix(cov5)
  }
  if (sample_list) reads_all = reads_all.filter { s, c, f -> sample_list.contains(s) }

  // 3) GPU mappings
  graph_bam  = GIRAFFE_GPU(reads_all, params.gbz, params.dist, params.min, params.paths)
  linear_bam = MM2_GPU(reads_all, params.linear_ref_fa)

  // 4) SV calling with Sniffles2 on both branches
  def sniff_linear = linear_bam.map { s, c, _, bam, bai -> tuple(s, c, 'linear', bam, bai, (params.support[(c as String)] ?: params.support.default)) }
  def sniff_graph  = graph_bam .map { s, c, _, bam, bai -> tuple(s, c, 'graph',  bam, bai, (params.support[(c as String)] ?: params.support.default)) }

  linear_calls = SNIFFLES2_CALL( sniff_linear, params.linear_ref_fa )
  graph_calls  = SNIFFLES2_CALL( sniff_graph,  params.linear_ref_fa )

  // 5) Benchmarking
  bench_linear = TRUVARI_BENCH_LINEAR( linear_calls, params.truth_dir, params.linear_ref_fa )
  bench_graph  = TRUVARI_BENCH_GRAPH(  graph_calls,  params.truth_dir, params.linear_ref_fa )
}

// ---------------- Processes ----------------

// GPU giraffe via Parabricks (GBZ)
process GIRAFFE_GPU {
  tag "${sample}.${cov}"
  cpus 32
  memory '240 GB'
  time '24h'
  errorStrategy 'terminate'
  container "${params.parabricks_sif}"
  containerOptions '--nv'

  input:
    tuple val(sample), val(cov), path(fq)
    val gbz
    val dist
    val min
    val paths

  output:
    tuple val(sample), val(cov), val('graph'),
          path("${sample}.${cov}.giraffe.bam"),
          path("${sample}.${cov}.giraffe.bam.bai")

  script:
  """
  set -euo pipefail
  pbrun giraffe \
    --in-se-fq ${fq} \
    --gbz-name ${gbz} \
    --dist-name ${dist} \
    --minimizer-name ${min} \
    --ref-paths ${paths} \
    --read-group ${sample}_${cov} --sample ${sample} \
    --read-group-library ${cov} --read-group-platform ONT --read-group-pu ${sample}_${cov} \
    --no-markdups \
    --out-bam ${sample}.${cov}.giraffe.bam

  samtools index -@ ${task.cpus} ${sample}.${cov}.giraffe.bam
  """
}

// GPU Minimap2 (ONT) via Parabricks ont2bam
process MM2_GPU {
  tag "${sample}.${cov}"
  cpus 32
  memory '120 GB'
  time '24h'
  errorStrategy 'terminate'
  container "${params.parabricks_sif}"
  containerOptions '--nv'

  input:
    tuple val(sample), val(cov), path(fq)
    val ref_fa

  output:
    tuple val(sample), val(cov), val('linear'),
          path("${sample}.${cov}.mm2.bam"),
          path("${sample}.${cov}.mm2.bam.bai")

  script:
  """
  set -euo pipefail
  pbrun ont2bam \
    --ref ${ref_fa} \
    --in-se-fq ${fq} \
    --out-bam ${sample}.${cov}.mm2.bam \
    --rg-id ${sample}_${cov} --rg-sm ${sample} --rg-lb ${cov} --rg-pl ONT

  samtools index -@ ${task.cpus} ${sample}.${cov}.mm2.bam
  """
}

// Sniffles2 on BAM (for both branches)
process SNIFFLES2_CALL {
  tag "${sample}.${cov}.${branch}"
  cpus 32
  memory '128 GB'
  time '8h'
  errorStrategy 'retry'
  maxRetries 1

  beforeScript '''
    source ~/.bashrc
    micromamba activate ${params.sniffles_env}
  '''

  input:
    tuple val(sample), val(cov), val(branch), path(bam), path(bai), val(minsup)
    val ref_fa

  output:
    tuple val(sample), val(cov), val(branch),
          path("${sample}.${cov}.${branch}.sniffles.vcf.gz"),
          path("${sample}.${cov}.${branch}.sniffles.vcf.gz.tbi")

  script:
  """
  set -euo pipefail
  sniffles \
    --input ${bam} \
    --vcf ${sample}.${cov}.${branch}.sniffles.vcf \
    --reference ${ref_fa} \
    --threads ${task.cpus} \
    --minsvlen 50 \
    --minsupport ${minsup} \
    --genotype \
    --allow-overwrite

  bgzip -f ${sample}.${cov}.${branch}.sniffles.vcf
  tabix -f ${sample}.${cov}.${branch}.sniffles.vcf.gz
  """
}

// Truvari benchmarking (linear)
process TRUVARI_BENCH_LINEAR {
  tag "${sample}.${cov}.${branch}"
  cpus 8
  memory '24 GB'
  time '6h'

  beforeScript '''
    source ~/.bashrc
    micromamba activate ${params.truvari_env}
  '''

  input:
    tuple val(sample), val(cov), val(branch), path(vcfgz), path(tbi)
    val truth_dir
    val ref_fa

  output:
    tuple val(sample), val(cov), val(branch), path("${sample}.${cov}.${branch}.truvari/summary.txt")

  script:
  """
  set -euo pipefail
  mkdir -p ${sample}.${cov}.${branch}.truvari
  truvari bench \
    -b ${truth_dir}/${sample}.truth.sv.vcf.gz \
    -c ${vcfgz} \
    -o ${sample}.${cov}.${branch}.truvari \
    --passonly \
    --sizemin 50 \
    --pctsim 0.70 --pctsize 0.70 --refdist 500 \
    -f ${ref_fa}
  """
}

// Truvari benchmarking (graph)
process TRUVARI_BENCH_GRAPH {
  tag "${sample}.${cov}.${branch}"
  cpus 8
  memory '24 GB'
  time '6h'

  beforeScript '''
    source ~/.bashrc
    micromamba activate ${params.truvari_env}
  '''

  input:
    tuple val(sample), val(cov), val(branch), path(vcfgz), path(tbi)
    val truth_dir
    val ref_fa

  output:
    tuple val(sample), val(cov), val(branch), path("${sample}.${cov}.${branch}.truvari/summary.txt")

  script:
  """
  set -euo pipefail
  mkdir -p ${sample}.${cov}.${branch}.truvari
  truvari bench \
    -b ${truth_dir}/${sample}.truth.sv.vcf.gz \
    -c ${vcfgz} \
    -o ${sample}.${cov}.${branch}.truvari \
    --passonly \
    --sizemin 50 \
    --pctsim 0.70 --pctsize 0.70 --refdist 500 \
    -f ${ref_fa}
  """
}
