.. methylartist documentation master file, created by
   sphinx-quickstart on Mon Nov 17 13:35:36 2025.

Methylartist: a suite of tools for visualising nanopore-derived modified base data
==================================================================================

Methylartist is a Python-based toolkit for processing, visualising and analysing
modified base calls from nanopore sequencing. It creates plots, including strip,
violin and ridge plots, locus- and region-level methylation profiles and
composite plots, from sequence alignment files (BAM) for the whole genome or for
regions of interest. It also produces bedMethyl and DSS-compatible genome-wide
tables and builds modification databases (``.db``) from older callers.

All detectable modification types (e.g. 5mCpG, 5hmC, 6mA, and direct RNA
modifications such as m6A and pseudouridine) are supported.

Key features
------------

- Locus-specific methylation plots with gene models, read-level modification
  calls and smoothed methylation profiles (:ref:`locus <cmd-locus>`)
- Direct RNA mode for per-site modification plots (``locus --rna``)
- Windowed methylation plots for large regions and whole chromosomes
  (:ref:`region <cmd-region>`)
- Aggregate methylation over BED intervals, with strip, violin and ridge plots
  (:ref:`segmeth <cmd-segmeth>` and :ref:`segplot <cmd-segplot>`)
- Haplotype-aware (phased) and variant-aware plotting
- Composite plots of repeat families aligned to a consensus sequence
  (:ref:`composite <cmd-composite>`)
- Genome-wide bedMethyl or DSS output (:ref:`wgmeth <cmd-wgmeth>`)
- Support for modified-base BAMs (``MM``/``ML`` tags), bedMethyl, C/T
  substitution data (WGBS, EM-seq), and databases from nanopolish, megalodon,
  guppy and custom tables
- IUPAC motifs (e.g. ``CG``, ``GATC``, ``DRACH``)
- Simple command line interface

Getting started
---------------

1. :ref:`Install methylartist <installation>`.
2. Prepare sorted, indexed BAM files (see :ref:`input-data`).
3. Pick the :ref:`subcommand <commands>` that fits the question.

Contents
--------

.. toctree::
   :maxdepth: 2

   installation
   commands
   citation

License
-------

This project is licensed under the MIT License.

----

Documentation by Halimat Chisom Atanda. Covers methylartist |release|. Supported by Claude Code.
