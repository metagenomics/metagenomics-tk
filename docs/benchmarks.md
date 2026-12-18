# Release Benchmarks

Selected releases of the Metagenomics-Toolkit are benchmarked by processing a set of datasets with the full pipeline on a Slurm cluster,
using the configuration `default/fullPipeline_illumina_nanpore.yml`. The results are publicly available.

## Datasets

Public datasets, identified by their SRA accession:

```
---8<--- "test_data/fullPipeline/production.tsv"
```

Additional paired-end test samples:

```
---8<--- "test_data/fullPipeline/production_interleaved.tsv"
```

## Results

The table lists the releases for which benchmark results are available. It links the Nextflow report, timeline and trace
of the most recent run of each of these releases.

<div id="benchmark-table">Loading benchmark results...</div>

## Downloading the Output

The pipeline output of a release can be accessed with [s5cmd](https://github.com/peak/s5cmd) without credentials.
The complete output of one release is several hundred gigabytes large, so list it first and download only what you need.
Replace `0.15.0-rc.3` with the release and `DRR066656` with the dataset you are interested in.

```BASH
s5cmd --no-sign-request --endpoint-url https://openstack.cebitec.uni-bielefeld.de:8080 \
  ls s3://toolkit-dev-benchmark/0.15.0-rc.3/output/

s5cmd --no-sign-request --endpoint-url https://openstack.cebitec.uni-bielefeld.de:8080 \
  cp "s3://toolkit-dev-benchmark/0.15.0-rc.3/output/DRR066656/*" DRR066656/
```
