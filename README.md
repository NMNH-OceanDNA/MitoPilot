
<!-- README.md is generated from README.Rmd. Please edit that file -->

# MitoPilot <a href="https://nmnh-oceandna.github.io/MitoPilot/"><img src="man/figures/logo.png" align="right" height="138" /></a>

<!-- badges: start -->

[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
[![R-CMD-check](https://github.com/NMNH-OceanDNA/MitoPilot/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/NMNH-OceanDNA/MitoPilot/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

Please see the [documentation
website](https://nmnh-oceandna.github.io/MitoPilot/) for more details.

# Overview

MitoPilot is a package for the assembly and annotation of mitochondrial
genomes from genome skimming data. The core application consists of a
[Nextflow](https://www.nextflow.io/docs/latest/index.html) pipeline that
is wrapped in an R package, which includes an R-Shiny graphical
interface to monitor and interact with processing parameters and
outputs. Currently the pipeline expects paired-end Illumina reads as the
raw input and performs the following steps.

1.  Mitogenome assembly
      - [fastp](https://github.com/OpenGene/fastp) for quality control
        and adapter trimming
      - [GetOrganelle](https://github.com/Kinggerm/GetOrganelle)
        (default),
        [MitoFinder](https://github.com/RemiAllio/MitoFinder), or
        MapToRef for mitogenome assembly (see [choosing an assembly
        method](https://nmnh-oceandna.github.io/MitoPilot/articles/Assembly-Methods.html))
      - [bowtie2](https://github.com/BenLangmead/bowtie2) for read
        mapping to calculate coverage and error rates.
      - [NCBI BLAST](https://blast.ncbi.nlm.nih.gov/Blast.cgi) against a
        local database of all annotated metazoan mitogenomes in GenBank,
        packaged in the MitoPilot container, to find the closest
        reference for automatic and manual curation
2.  Mitogenome annotation
      - [MITOS2](https://gitlab.com/Bernt/MITOS) for rRNA, PCG, and tRNA
        annotation
      - [tRNAscan-SE](https://github.com/UCSC-LoweLab/tRNAscan-SE) for
        tRNA annotation
      - [MitoFinder](https://github.com/RemiAllio/MitoFinder) for rRNA
        and PCG annotation (optional)
      - [ARWEN](https://doi.org/10.1093/bioinformatics/btm573) for tRNA
        annotation (optional)
      - [ARAGORN](https://doi.org/10.1093/nar/gkh152) for tRNA
        annotation (optional)
      - [ORFfinder](https://www.ncbi.nlm.nih.gov/orffinder/) identify
        additional open reading frames (ORFs) (optional)
      - Custom scripts for gene boundary refinement and annotation file
        formatting
      - Validation to flag possible issues or known errors that would be
        rejected by NCBI GenBank
      - Manual curation of annotations using the integrated Shiny App
3.  Data export
      - Custom scripts to export data in a format suitable for
        submission to NCBI GenBank

Optionally, MitoPilot can proceed straight to annotation and curation if
the user supplies mitogenome assemblies with the
`new_project_userAsmb()` function.

![](man/figures/workflow_overview.png)

# Installation

MitoPilot needs R (\>= 4.4.0), Java 17+, Nextflow (24.10.x - 25.10.x),
and a container runtime (Docker locally, or Singularity/Apptainer on a
cluster). Clusters that forbid containers can use the [native
install](https://nmnh-oceandna.github.io/MitoPilot/articles/Native-Install.html)
instead.

``` r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}
BiocManager::install("NMNH-OceanDNA/MitoPilot")
```

See [Installation and
Requirements](https://nmnh-oceandna.github.io/MitoPilot/articles/Installation.html)
for the full requirements, disk space, updating and version pinning, and
container cache setup. Cluster-specific instructions are available for
[Smithsonian
Hydra](https://nmnh-oceandna.github.io/MitoPilot/articles/NMNH-Hydra.html)
and [NOAA
SEDNA](https://nmnh-oceandna.github.io/MitoPilot/articles/NOAA-SEDNA.html);
for any other cluster see [HPC cluster
support](https://nmnh-oceandna.github.io/MitoPilot/articles/Custom-HPC.html).

# Quick start

MitoPilot ships a small pre-filtered test dataset. Running it end to end
is the recommended way to verify your installation and learn the
interface before using your own data.

The [test
project](https://nmnh-oceandna.github.io/MitoPilot/articles/MitoPilot.html)
tutorial walks the whole pipeline using this test project.

Want to skip straight to using MitoPilot with your own data? Head on
over to [Starting Your Own
Project](https://nmnh-oceandna.github.io/MitoPilot/articles/Your-Own-Project.html).

Sample metadata can be imported directly from GEOME, GBIF, or NCBI
BioSample records; see [Sample
Metadata](https://nmnh-oceandna.github.io/MitoPilot/articles/Specimen-Metadata.html).

# Taxonomic Scope

MitoPilot was initially built for fish mitogenomes, but It has since
been extended with curation and validation rulesets for the groups
below.

<table class="clade-table">
<thead>
<tr><th>Clade</th><th>Common name</th><th>curate_target</th><th>Status</th></tr>
</thead>
<tbody>
<tr><td><a href="https://www.ncbi.nlm.nih.gov/datasets/taxonomy/7898/">Actinopterygii</a></td><td>Ray-finned fishes</td><td><code>fish_mito</code></td><td>Tested</td></tr>
<tr><td><a href="https://www.ncbi.nlm.nih.gov/datasets/taxonomy/6340/">Annelida</a></td><td>Annelids</td><td><code>annelid_mito</code></td><td>Testing in progress</td></tr>
<tr><td><a href="https://www.ncbi.nlm.nih.gov/datasets/taxonomy/7713/">Ascidiacea</a></td><td>Sea squirts</td><td><code>ascidiacea_mito</code></td><td>Untested</td></tr>
<tr><td><a href="https://www.ncbi.nlm.nih.gov/datasets/taxonomy/7588/">Asteroidea</a></td><td>Sea stars</td><td><code>starfish_mito</code></td><td>Tested</td></tr>
<tr><td><a href="https://www.ncbi.nlm.nih.gov/datasets/taxonomy/8782/">Aves</a></td><td>Birds</td><td><code>bird_mito</code></td><td>Untested</td></tr>
<tr><td><a href="https://www.ncbi.nlm.nih.gov/datasets/taxonomy/6544/">Bivalvia</a></td><td>Bivalves</td><td><code>bivalvia_mito</code></td><td>Untested</td></tr>
<tr><td><a href="https://www.ncbi.nlm.nih.gov/datasets/taxonomy/10205/">Bryozoa</a></td><td>Bryozoans</td><td><code>bryozoa_mito</code></td><td>Untested</td></tr>
<tr><td><a href="https://www.ncbi.nlm.nih.gov/datasets/taxonomy/6830/">Copepoda</a></td><td>Copepods</td><td><code>copepod_mito</code></td><td>Testing in progress</td></tr>
<tr><td><a href="https://www.ncbi.nlm.nih.gov/datasets/taxonomy/35069/">Crinoidea</a></td><td>Crinoids</td><td><code>crinoidea_mito</code></td><td>Untested</td></tr>
<tr><td><a href="https://www.ncbi.nlm.nih.gov/datasets/taxonomy/10197/">Ctenophora</a></td><td>Ctenophores</td><td><code>ctenophore_mito</code></td><td>Testing in progress</td></tr>
<tr><td><a href="https://www.ncbi.nlm.nih.gov/datasets/taxonomy/6042/">Demospongiae</a></td><td>Demosponges</td><td><code>demospongiae_mito</code></td><td>Untested</td></tr>
<tr><td><a href="https://www.ncbi.nlm.nih.gov/datasets/taxonomy/7147/">Diptera</a></td><td>True flies</td><td><code>diptera_mito</code></td><td>Tested</td></tr>
<tr><td><a href="https://www.ncbi.nlm.nih.gov/datasets/taxonomy/7625/">Echinoidea</a></td><td>Sea urchins</td><td><code>echinoidea_mito</code></td><td>Untested</td></tr>
<tr><td><a href="https://www.ncbi.nlm.nih.gov/datasets/taxonomy/6448/">Gastropoda</a></td><td>Gastropods</td><td><code>gastropoda_mito</code></td><td>Testing in progress</td></tr>
<tr><td><a href="https://www.ncbi.nlm.nih.gov/datasets/taxonomy/6102/">Hexacorallia</a></td><td>Hexacorals</td><td><code>hexacoral_mito</code></td><td>Tested</td></tr>
<tr><td><a href="https://www.ncbi.nlm.nih.gov/datasets/taxonomy/7705/">Holothuroidea</a></td><td>Sea cucumbers</td><td><code>holothuroidea_mito</code></td><td>Untested</td></tr>
<tr><td><a href="https://www.ncbi.nlm.nih.gov/datasets/taxonomy/80999/">Homoscleromorpha</a></td><td>Homoscleromorph sponges</td><td><code>homoscleromorpha_mito</code></td><td>Untested</td></tr>
<tr><td><a href="https://www.ncbi.nlm.nih.gov/datasets/taxonomy/6074/">Hydrozoa</a></td><td>Hydrozoans</td><td><code>hydrozoa_mito</code></td><td>Testing in progress</td></tr>
<tr><td><a href="https://www.ncbi.nlm.nih.gov/datasets/taxonomy/8504/">Lepidosauria</a></td><td>Lepidosaurs</td><td><code>lepidosaur_mito</code></td><td>Untested</td></tr>
<tr><td><a href="https://www.ncbi.nlm.nih.gov/datasets/taxonomy/6681/">Malacostraca</a></td><td>Malacostracans</td><td><code>malacostraca_mito</code></td><td>Testing in progress</td></tr>
<tr><td><a href="https://www.ncbi.nlm.nih.gov/datasets/taxonomy/40674/">Mammalia</a></td><td>Mammals</td><td><code>mammal_mito</code></td><td>Untested</td></tr>
<tr><td><a href="https://www.ncbi.nlm.nih.gov/datasets/taxonomy/6217/">Nemertea</a></td><td>Ribbon worms</td><td><code>nemertea_mito</code></td><td>Testing in progress</td></tr>
<tr><td><a href="https://www.ncbi.nlm.nih.gov/datasets/taxonomy/6132/">Octocorallia</a></td><td>Octocorals</td><td><code>octocoral_mito</code></td><td>Tested</td></tr>
<tr><td><a href="https://www.ncbi.nlm.nih.gov/datasets/taxonomy/7618/">Ophiuroidea</a></td><td>Brittle stars</td><td><code>ophiuroidea_mito</code></td><td>Untested</td></tr>
<tr><td><a href="https://www.ncbi.nlm.nih.gov/datasets/taxonomy/6157/">Platyhelminthes</a></td><td>Flatworms</td><td><code>platyhelminthes_mito</code></td><td>Untested</td></tr>
<tr><td><a href="https://www.ncbi.nlm.nih.gov/datasets/taxonomy/6341/">Polychaeta</a></td><td>Polychaetes</td><td><code>polychaeta_mito</code></td><td>Testing in progress</td></tr>
<tr><td><a href="https://www.ncbi.nlm.nih.gov/datasets/taxonomy/57294/">Pycnogonida</a></td><td>Sea spiders</td><td><code>pycnogonida_mito</code></td><td>Untested</td></tr>
<tr><td><a href="https://www.ncbi.nlm.nih.gov/datasets/taxonomy/6142/">Scyphozoa</a></td><td>True jellyfishes</td><td><code>scyphozoa_mito</code></td><td>Testing in progress</td></tr>
<tr><td><a href="https://www.ncbi.nlm.nih.gov/datasets/taxonomy/6433/">Sipuncula</a></td><td>Peanut worms</td><td><code>sipuncula_mito</code></td><td>Untested</td></tr>
<tr><td><a href="https://www.ncbi.nlm.nih.gov/datasets/taxonomy/8459/">Testudines</a></td><td>Turtles</td><td><code>turtle_mito</code></td><td>Tested</td></tr>
<tr><td><a href="https://www.ncbi.nlm.nih.gov/datasets/taxonomy/30304/">Thaliacea</a></td><td>Salps</td><td><code>thaliacea_mito</code></td><td>Testing in progress</td></tr>
<tr><td><a href="https://www.ncbi.nlm.nih.gov/datasets/taxonomy/116172/">Thecostraca</a></td><td>Barnacles</td><td><code>thecostraca_mito</code></td><td>Untested</td></tr>

</tbody>
</table>

See the [curation ruleset
browser](https://nmnh-oceandna.github.io/MitoPilot/articles/Ruleset-Browser.html)
for details about each curation ruleset. The curation ruleset can be set
individually for each sample in the `Curate Opts.` window in the
MitoPilot app.

All curation rulesets ship inside the Docker image
([macguigand/MitoPilot](https://hub.docker.com/repository/docker/macguigand/mitopilot)).
If MitoPilot doesn’t have a curation ruleset for your taxonomic group,
please open an
[issue](https://github.com/NMNH-OceanDNA/MitoPilot/issues) or contact
Dan MacGuigan at <macguigand@si.edu>.

For groups other than fishes, make sure you build or pick the
appropriate reference databases. There are three independent kinds of
databases:

  - **Assembly** references for GetOrganelle, MitoFinder, or MapToRef.
    `MitoPilot::custom_assembly_db()` builds a clade-wide database for
    GetOrganelle and MitoFinder automatically, with no external tools
    required; MapToRef instead uses a single reference mitogenome you
    supply yourself. Each sample can use a different one: add a
    `Reference` column to your mapping CSV, or call
    `MitoPilot::set_maptoref_refs()`. A reference may be a file path, a
    URL, or an NCBI accession. See [building custom
    databases](https://nmnh-oceandna.github.io/MitoPilot/articles/custom_dbs.html).
  - **Annotation** references for MITOS2. MitoPilot includes Chordata
    and Metazoa databases, selectable in the `Annotate Opts.` window.
  - **Curation** references, chosen independently of the annotation
    database. The bundled database is `Metazoa_RefSeq235`; a custom
    database can be chosen in the `Curate Opts.` window. MitoPilot also
    folds each sample’s assembly BLAST results into the curation
    references automatically.

# Documentation

| Page                                                                                                                                                              | What it covers                                             |
| ----------------------------------------------------------------------------------------------------------------------------------------------------------------- | ---------------------------------------------------------- |
| [Tutorial](https://nmnh-oceandna.github.io/MitoPilot/articles/MitoPilot.html)                                                                                     | Full walkthrough, then starting your own project           |
| [Installation and Requirements](https://nmnh-oceandna.github.io/MitoPilot/articles/Installation.html)                                                             | Prerequisites, installing, updating, container cache       |
| [HPC cluster support](https://nmnh-oceandna.github.io/MitoPilot/articles/Custom-HPC.html)                                                                         | Executors, cluster profiles, SSH tunnel, submitting runs   |
| [Curation ruleset browser](https://nmnh-oceandna.github.io/MitoPilot/articles/Ruleset-Browser.html)                                                               | What each clade ruleset enforces                           |
| [Building custom databases](https://nmnh-oceandna.github.io/MitoPilot/articles/custom_dbs.html)                                                                   | Assembly and curation reference databases                  |
| [Handling difficult assemblies](https://nmnh-oceandna.github.io/MitoPilot/articles/Difficult-Assemblies.html)                                                     | Resolving competing assemblies and fragmented scaffolds    |
| [Handling difficult annotations](https://nmnh-oceandna.github.io/MitoPilot/articles/Difficult-Annotations.html)                                                   | Missing genes, wrong strand, and other annotation problems |
| [FAQ](https://nmnh-oceandna.github.io/MitoPilot/articles/FAQ.html) and [Troubleshooting](https://nmnh-oceandna.github.io/MitoPilot/articles/Troubleshooting.html) | Common questions and pipeline failures                     |
| [Reference](https://nmnh-oceandna.github.io/MitoPilot/reference/index.html)                                                                                       | All functions                                              |
| [Changelog](https://nmnh-oceandna.github.io/MitoPilot/news/index.html)                                                                                            | Release notes and container tags                           |

# Citations

MitoPilot does not have its own publication yet. It builds on the
published tools below, so please cite the ones your project used. Each
sample’s assembly and annotation options show which tools were run.

**Pipeline**

  - **Nextflow.** Di Tommaso P, Chatzou M, Floden EW, Barja PP, Palumbo
    E, Notredame C (2017). Nextflow enables reproducible computational
    workflows. *Nature Biotechnology* 35(4):316-319.
    <https://doi.org/10.1038/nbt.3820>
  - **Singularity** (when running on a cluster with Singularity or
    Apptainer). Kurtzer GM, Sochat V, Bauer MW (2017). Singularity:
    Scientific containers for mobility of compute. *PLoS ONE*
    12(5):e0177459. <https://doi.org/10.1371/journal.pone.0177459>

**Read preprocessing**

  - **fastp.** Chen S, Zhou Y, Chen Y, Gu J (2018). fastp: an ultra-fast
    all-in-one FASTQ preprocessor. *Bioinformatics* 34(17):i884-i890.
    <https://doi.org/10.1093/bioinformatics/bty560>

**Assembly**

  - **GetOrganelle.** Jin J-J, Yu W-B, Yang J-B, Song Y, dePamphilis CW,
    Yi T-S, Li D-Z (2020). GetOrganelle: a fast and versatile toolkit
    for accurate de novo assembly of organelle genomes. *Genome Biology*
    21:241. <https://doi.org/10.1186/s13059-020-02154-5>
  - **SPAdes** (used by GetOrganelle). Prjibelski A, Antipov D, Meleshko
    D, Lapidus A, Korobeynikov A (2020). Using SPAdes de novo assembler.
    *Current Protocols in Bioinformatics* 70(1):e102.
    <https://doi.org/10.1002/cpbi.102>
  - **Bowtie 2** (used by GetOrganelle, by MapToRef, for coverage, and
    for circularization). Langmead B, Salzberg SL (2012). Fast
    gapped-read alignment with Bowtie 2. *Nature Methods* 9(4):357-359.
    <https://doi.org/10.1038/nmeth.1923>
  - **MitoFinder.** Allio R, Schomaker-Bastos A, Romiguier J, Prosdocimi
    F, Nabholz B, Delsuc F (2020). MitoFinder: Efficient automated
    large-scale extraction of mitogenomic data in target enrichment
    phylogenomics. *Molecular Ecology Resources* 20(4):892-905.
    <https://doi.org/10.1111/1755-0998.13160>
  - **MEGAHIT** (used by MitoFinder). Li D, Liu C-M, Luo R, Sadakane K,
    Lam T-W (2015). MEGAHIT: an ultra-fast single-node solution for
    large and complex metagenomics assembly via succinct de Bruijn
    graph. *Bioinformatics* 31(10):1674-1676.
    <https://doi.org/10.1093/bioinformatics/btv033>
  - **BWA** (optional MapToRef aligner). For bwa-aln: Li H, Durbin R
    (2009). Fast and accurate short read alignment with Burrows-Wheeler
    transform. *Bioinformatics* 25(14):1754-1760.
    <https://doi.org/10.1093/bioinformatics/btp324> For bwa-mem: Li H
    (2013). Aligning sequence reads, clone sequences and assembly
    contigs with BWA-MEM. arXiv:1303.3997.
    <https://doi.org/10.48550/arXiv.1303.3997>

**Coverage, reference search, and scaffold joining**

  - **SAMtools.** Danecek P, Bonfield JK, Liddle J, Marshall J, Ohan V,
    Pollard MO, Whitwham A, Keane T, McCarthy SA, Davies RM, Li H
    (2021). Twelve years of SAMtools and BCFtools. *GigaScience*
    10(2):giab008. <https://doi.org/10.1093/gigascience/giab008>
  - **bam-readcount.** Khanna A, Larson DE, Srivatsan SN, Mosior M,
    Abbott TE, Kiwala S, Ley TJ, Duncavage EJ, Walter MJ, Walker JR,
    Griffith OL, Griffith M, Miller CA (2022). Bam-readcount: rapid
    generation of basepair-resolution sequence metrics. *Journal of Open
    Source Software* 7(69):3722. <https://doi.org/10.21105/joss.03722>
  - **BLAST+.** Camacho C, Coulouris G, Avagyan V, Ma N, Papadopoulos J,
    Bealer K, Madden TL (2009). BLAST+: architecture and applications.
    *BMC Bioinformatics* 10:421.
    <https://doi.org/10.1186/1471-2105-10-421>
  - **GenBank** (reference mitogenomes). Sayers EW, Cavanaugh M, Frisse
    L, Pruitt KD, Schneider VA, Underwood BA, Yankie L, Karsch-Mizrachi
    I (2025). GenBank 2025 update. *Nucleic Acids Research*
    53(D1):D56-D61. <https://doi.org/10.1093/nar/gkae1114>
  - **minimap2** (scaffold joining). Li H (2018). Minimap2: pairwise
    alignment for nucleotide sequences. *Bioinformatics*
    34(18):3094-3100. <https://doi.org/10.1093/bioinformatics/bty191>

**Annotation**

  - **MITOS2.** Donath A, Juhling F, Al-Arab M, Bernhart SH, Reinhardt
    F, Stadler PF, Middendorf M, Bernt M (2019). Improved annotation of
    protein-coding genes boundaries in metazoan mitochondrial genomes.
    *Nucleic Acids Research* 47(20):10543-10552.
    <https://doi.org/10.1093/nar/gkz833>
  - **MITOS.** Bernt M, Donath A, Juhling F, Externbrink F, Florentz C,
    Fritzsch G, Putz J, Middendorf M, Stadler PF (2013). MITOS: Improved
    de novo metazoan mitochondrial genome annotation. *Molecular
    Phylogenetics and Evolution* 69(2):313-319.
    <https://doi.org/10.1016/j.ympev.2012.08.023>
  - **tRNAscan-SE.** Chan PP, Lin BY, Mak AJ, Lowe TM (2021).
    tRNAscan-SE 2.0: improved detection and functional classification of
    transfer RNA genes. *Nucleic Acids Research* 49(16):9077-9096.
    <https://doi.org/10.1093/nar/gkab688>
  - **MitoFinder** (optional). See Assembly.
  - **ARWEN** (optional). Laslett D, Canback B (2008). ARWEN: a program
    to detect tRNA genes in metazoan mitochondrial nucleotide sequences.
    *Bioinformatics* 24(2):172-175.
    <https://doi.org/10.1093/bioinformatics/btm573>
  - **ARAGORN** (optional). Laslett D, Canback B (2004). ARAGORN, a
    program to detect tRNA genes and tmRNA genes in nucleotide
    sequences. *Nucleic Acids Research* 32(1):11-16.
    <https://doi.org/10.1093/nar/gkh152>
  - **ORFfinder** (optional). No publication; cite as NCBI ORFfinder,
    <https://www.ncbi.nlm.nih.gov/orffinder/>.

**Curation and review**

  - **DECIPHER** (sequence alignments and distances). Wright ES (2016).
    Using DECIPHER v2.0 to analyze big biological sequence data in R.
    *The R Journal* 8(1):352-359. <https://doi.org/10.32614/RJ-2016-025>
  - **Bioconductor** (sequence handling through the Biostrings, pwalign,
    and Rsamtools packages). Huber W, Carey VJ, Gentleman R, Anders S,
    Carlson M, Carvalho BS, Bravo HC, Davis S, Gatto L, Girke T,
    Gottardo R, Hahne F, Hansen KD, Irizarry RA, Lawrence M, Love MI,
    MacDonald J, Obenchain V, Oles AK, Pages H, Reyes A, Shannon P,
    Smyth GK, Tenenbaum D, Waldron L, Morgan M (2015). Orchestrating
    high-throughput genomic analysis with Bioconductor. *Nature Methods*
    12(2):115-121. <https://doi.org/10.1038/nmeth.3252>
  - **MSAViewer** (alignment viewer, through the msaR package). Yachdav
    G, Wilzbach S, Rauscher B, Sheridan R, Sillitoe I, Procter J, Lewis
    SE, Rost B, Goldberg T (2016). MSAViewer: interactive JavaScript
    visualization of multiple sequence alignments. *Bioinformatics*
    32(22):3501-3503. <https://doi.org/10.1093/bioinformatics/btw474>

**Sample metadata**

  - **GEOME.** Deck J, Gaither MR, Ewing R, Bird CE, Davies N, Meyer C,
    Riginos C, Toonen RJ, Crandall ED (2017). The Genomic Observatories
    Metadatabase (GeOMe): A new repository for field and sampling event
    metadata associated with genetic samples. *PLoS Biology*
    15(8):e2002925. <https://doi.org/10.1371/journal.pbio.2002925>
  - **GEOME** (current system). Riginos C, Crandall ED, Liggins L,
    Gaither MR, Ewing RB, Meyer C, Andrews KR, Euclide PT, Titus BM,
    Therkildsen NO, Salces-Castellano A, Stewart LC, Toonen RJ, Deck J
    (2020). Building a global genomics observatory: Using GEOME (the
    Genomic Observatories Metadatabase) to expedite and improve
    deposition and retrieval of genetic data and metadata for
    biodiversity research. *Molecular Ecology Resources*
    20(6):1458-1469. <https://doi.org/10.1111/1755-0998.13269>
  - **NCBI BioSample.** Barrett T, Clark K, Gevorgyan R, Gorelenkov V,
    Gribov E, Karsch-Mizrachi I, Kimelman M, Pruitt KD, Resenchuk S,
    Tatusova T, Yaschenko E, Ostell J (2012). BioProject and BioSample
    databases at NCBI: facilitating capture and organization of
    metadata. *Nucleic Acids Research* 40(D1):D57-D63.
    <https://doi.org/10.1093/nar/gkr1163>
  - **GBIF.** No publication; follow the [GBIF citation
    guidelines](https://www.gbif.org/citation-guidelines).
