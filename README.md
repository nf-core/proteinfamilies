<h1>
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/images/nf-core-proteinfamilies_logo_dark.png">
    <img alt="nf-core/proteinfamilies" src="docs/images/nf-core-proteinfamilies_logo_light.png">
  </picture>
</h1>

[![Open in GitHub Codespaces](https://img.shields.io/badge/Open_In_GitHub_Codespaces-black?labelColor=grey&logo=github)](https://github.com/codespaces/new/nf-core/proteinfamilies)
[![GitHub Actions CI Status](https://github.com/nf-core/proteinfamilies/actions/workflows/nf-test.yml/badge.svg)](https://github.com/nf-core/proteinfamilies/actions/workflows/nf-test.yml)
[![GitHub Actions Linting Status](https://github.com/nf-core/proteinfamilies/actions/workflows/linting.yml/badge.svg)](https://github.com/nf-core/proteinfamilies/actions/workflows/linting.yml)[![AWS CI](https://img.shields.io/badge/CI%20tests-full%20size-FF9900?labelColor=000000&logo=Amazon%20AWS)](https://nf-co.re/proteinfamilies/results)[![Cite with Zenodo](http://img.shields.io/badge/DOI-10.5281/zenodo.14881993-1073c8?labelColor=000000)](https://doi.org/10.5281/zenodo.14881993)
[![nf-test](https://img.shields.io/badge/unit_tests-nf--test-337ab7.svg)](https://www.nf-test.com)

[![Nextflow](https://img.shields.io/badge/version-%E2%89%A526.04.0-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://www.nextflow.io/)
[![nf-core template version](https://img.shields.io/badge/nf--core_template-4.2.2-green?style=flat&logo=nfcore&logoColor=white&color=%2324B064&link=https%3A%2F%2Fnf-co.re)](https://github.com/nf-core/tools/releases/tag/4.2.2)
[![run with conda](http://img.shields.io/badge/run%20with-conda-3EB049?labelColor=000000&logo=anaconda)](https://docs.conda.io/en/latest/)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?labelColor=000000&logo=docker)](https://www.docker.com/)
[![run with singularity](https://img.shields.io/badge/run%20with-singularity-1d355c.svg?labelColor=000000)](https://sylabs.io/docs/)
[![Launch on Seqera Platform](https://img.shields.io/badge/Launch%20%F0%9F%9A%80-Seqera%20Platform-%234256e7)](https://cloud.seqera.io/launch?pipeline=https://github.com/nf-core/proteinfamilies)

[![Get help on Slack](http://img.shields.io/badge/slack-nf--core%20%23proteinfamilies-4A154B?labelColor=000000&logo=slack)](https://nfcore.slack.com/channels/proteinfamilies)[![Follow on Bluesky](https://img.shields.io/badge/bluesky-%40nf__core-1185fe?labelColor=000000&logo=bluesky)](https://bsky.app/profile/nf-co.re)[![Follow on Mastodon](https://img.shields.io/badge/mastodon-nf__core-6364ff?labelColor=FFFFFF&logo=mastodon)](https://mstdn.science/@nf_core)[![Watch on YouTube](http://img.shields.io/badge/youtube-nf--core-FF0000?labelColor=000000&logo=youtube)](https://www.youtube.com/c/nf-core)

## Introduction

**nf-core/proteinfamilies** is a bioinformatics pipeline that generates protein families from amino acid sequences and/or updates existing families with new sequences.
It takes a protein fasta file as input, clusters the sequences and then generates protein family Hidden Markov Models (HMMs) along with their multiple sequence alignments (MSAs).
Optionally, existing family HMMs (and their seed and/or full MSAs) can be given in order to update those families with new sequences in case of matching hits.

<p>
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/images/proteinfamilies_workflow_dark.png">
    <img alt="nf-core/proteinfamilies workflow overview" src="docs/images/proteinfamilies_workflow_light.png">
  </picture>
</p>

### Check quality and pre-process

Generate input amino acid sequence statistics with [`SeqFu`](https://github.com/telatin/seqfu2/) and pre-process them with [`SeqKit`](https://github.com/shenwei356/seqkit/): remove gaps, convert to upper case, validate, filter by length, replace special characters such as `/`, and remove duplicate sequences.

### Create families

1. Cluster sequences ([`MMseqs2`](https://github.com/soedinglab/MMseqs2/))
2. Perform multiple sequence alignment (MSA) ([`FAMSA`](https://github.com/refresh-bio/FAMSA/) or [`mafft`](https://github.com/GSLBiotech/mafft/))
3. Optionally, clip gap parts of the seed MSA ([`ClipKIT`](https://github.com/JLSteenwyk/ClipKIT/)), recalculating the sequence coordinates
4. Generate family HMMs and fish additional sequences into the family ([`hmmer`](https://github.com/EddyRivasLab/hmmer/))
5. Optionally, remove redundant and/or merge similar families by comparing family representative sequences against family models with [`hmmer`](https://github.com/EddyRivasLab/hmmer/)
6. Optionally (on by default), from the remaining families, remove in-family redundant sequences by strictly clustering with [`MMseqs2`](https://github.com/soedinglab/MMseqs2/), and re-align the cluster representatives into the final full MSAs with [`FAMSA`](https://github.com/refresh-bio/FAMSA/) or [`mafft`](https://github.com/GSLBiotech/mafft/)
7. If in-family redundancy removal is skipped, reformat the `.sto` full MSAs to `.fas`, for downstream analyses compatibility, with [`HH-suite3`](https://github.com/soedinglab/hh-suite)
8. Optionally, infer sequence phylogeny, by calculating the maximum parsimonious likelihood estimation trees for the final full MSAs with [`CMAPLE`](https://github.com/iqtree/cmaple)
9. Present family generation statistics (the same sections for both algorithms and for updates), redundancy removal counts, and the final families with their representatives ([`MultiQC`](http://multiqc.info/))

The `iterative` family generation algorithm (`mgnifam`) can be used in place of steps 2-4 (alignment, trimming, model building and recruitment).
In 3.0.0 it is experimental: not yet benchmarked against the `standard` algorithm, with either MMseqs2 clustering version (`--linclust-version 1` or Linclust2).
In a nutshell, `mgnifam` iterates through these steps to refine the protein family alignments and models,
for up to three rounds, or until the family model has converged. For more information, see [usage.md](docs/usage.md#iterative).

### Update families

1. Pool the input sequences with the members of existing full MSAs, if given, and find which families to update by comparing them against existing family models with [`hmmer`](https://github.com/EddyRivasLab/hmmer/)
2. Optionally, remove in-family redundant hits by strictly clustering with [`MMseqs2`](https://github.com/soedinglab/MMseqs2/) and keeping cluster representatives
3. Rebuild each hit family like a new one, following steps 2-4 of [`Create families`](#create-families) with the `standard` algorithm (always used for updates): new seed MSA and HMM, and new full MSA recruited from the same pool. With `--skip_update_refinement`, the existing HMMs are kept and only align their hits into the new full MSAs
4. Continue with the created families through steps 5-8 of [`Create families`](#create-families); existing families without hits, or whose rebuilt HMM recruits nothing, pass through unchanged
5. Input fasta sequences that no updated family holds (including those recruited by a rebuilt HMM) continue in the [`Create families`](#create-families) paragraph above; members of existing full MSAs never do

### Prepare downstream samplesheet

Write a samplesheet of the family representatives (`families/samplesheet.csv`), the input for the downstream [nf-core/proteinfold](https://nf-co.re/proteinfold) and [nf-core/proteinannotator](https://nf-co.re/proteinannotator) pipelines.

## Usage

> [!NOTE]
> If you are new to Nextflow and nf-core, please refer to [this page](https://nf-co.re/docs/get_started/environment_setup/overview) on how to set-up Nextflow. Make sure to [test your setup](https://nf-co.re/docs/get_started/run-your-first-pipeline) with `-profile test` before running the workflow on actual data.

First, prepare a samplesheet with your input data that looks as follows:

`samplesheet.csv`:

```csv
id,fasta,existing_hmms,existing_seed_msas,existing_full_msas
CONTROL_REP1,input/mgnifams_input_small.faa,,,
```

Each row contains a fasta file with amino acid sequences (gzipped or uncompressed).
Optionally, a row may contain existing families' HMMs (a tar.gz archive, or one HMM library such as a previous run's `<id>.lib.gz`), and optionally tar.gz archives of their seed and/or full MSAs, in order to be updated.
Each HMM `NAME` is a family (unique, case-sensitive), and each seed or full MSA file must be named after one (same base filename, not the extension).
Hit families will be updated, while input fasta sequences in no updated family will create new families (members of existing full MSAs never do).
Every run also writes each sample's final families under `families/<id>/` (HMM library, and seed MSA, full MSA and FASTA archives); the library and the two MSA archives have the shape of the `existing_*` columns, so the families can be updated again later.

Now, you can run the pipeline using:

```bash
nextflow run nf-core/proteinfamilies \
   -profile <docker/singularity/.../institute> \
   --input samplesheet.csv \
   --outdir <OUTDIR>
```

> [!WARNING]
> Please provide pipeline parameters via the CLI or Nextflow `-params-file` option. Custom config files including those provided by the `-c` Nextflow option can be used to provide any configuration _**except for parameters**_; see [docs](https://nf-co.re/docs/running/run-pipelines#using-parameter-files).

For more details and further functionality, please refer to the [usage documentation](https://nf-co.re/proteinfamilies/usage) and the [parameter documentation](https://nf-co.re/proteinfamilies/parameters).

## Pipeline output

To see the results of an example test run with a full size dataset refer to the [results](https://nf-co.re/proteinfamilies/results) tab on the nf-core website pipeline page.
For more details about the output files and reports, please refer to the
[output documentation](https://nf-co.re/proteinfamilies/output).

## Credits

nf-core/proteinfamilies was originally written by Evangelos Karatzas.

We thank the following people for their extensive assistance in the development of this pipeline:

- [Martin Beracochea](https://github.com/mberacochea)

## Contributions and Support

If you would like to contribute to this pipeline, please see the [contributing guidelines](docs/CONTRIBUTING.md).

For further information or help, don't hesitate to get in touch on the [Slack `#proteinfamilies` channel](https://nfcore.slack.com/channels/proteinfamilies) (you can join with [this invite](https://nf-co.re/join/slack)).

## Citations

If you use nf-core/proteinfamilies for your analysis, please cite the article as follows:

> **nf-core/proteinfamilies: A scalable pipeline for the generation of protein families.**
>
> Evangelos Karatzas, Martin Beracochea, Fotis A. Baltoumas, Eleni Aplakidou, Lorna Richardson, James A. Fellows Yates, Daniel Lundin, nf-core community, Aydin Buluç, Nikos C. Kyrpides, Ilias Georgakopoulos-Soares, Georgios A. Pavlopoulos & Robert D. Finn
>
> _GigaScience._ 2026 Jan. doi: [10.1093/gigascience/giag009](https://doi.org/10.1093/gigascience/giag009).

You can cite the nf-core/proteinfamilies zenodo record for a specific version using the following doi: [10.5281/zenodo.14881993](https://doi.org/10.5281/zenodo.14881993).

An extensive list of references for the tools used by the pipeline can be found in the [`CITATIONS.md`](CITATIONS.md) file.

You can cite the `nf-core` publication as follows:

> **The nf-core framework for community-curated bioinformatics pipelines.**
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> _Nat Biotechnol._ 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).
