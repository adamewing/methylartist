.. _commands:

.. role:: req

Commands
========

The ``methylartist`` command-line suite provides a collection of tools for
exploring nanopore-derived modified base data. It is written in Python and
builds on:

- **pysam**: parsing alignment (BAM), tabix-indexed and FASTA files
- **matplotlib** and **seaborn**: plotting
- **sqlite3**: methylartist modification databases (``.db``)

To view all available subcommands, run:

.. code-block:: console

   methylartist -h

.. code-block:: text

   usage: methylartist [-h] [-v]
                       {db-nanopolish,db-megalodon,db-custom,db-guppy,db-sub,segmeth,segplot,locus,region,composite,wgmeth,adjustcutoffs,scoredist}
                       ...

   methylartist: tools for exploring nanopore modified base data

   options:
     -h, --help            show this help message and exit
     -v, --version         show program's version number and exit

   tool:
     {db-nanopolish,db-megalodon,db-custom,db-guppy,db-sub,segmeth,segplot,locus,region,composite,wgmeth,adjustcutoffs,scoredist}

The options for any subcommand can be listed with
``methylartist <subcommand> -h``.

Subcommand overview
-------------------

``methylartist`` currently includes **13 subcommands**:

.. list-table::
   :header-rows: 1
   :widths: 22 78

   * - Subcommand
     - Purpose
   * - :ref:`segmeth <cmd-segmeth>`
     - Aggregate modified / unmodified call counts over BED intervals
   * - :ref:`segplot <cmd-segplot>`
     - Strip, violin or ridge plots of ``segmeth`` output
   * - :ref:`locus <cmd-locus>`
     - Detailed, read-level plot of a single locus (including direct RNA mode)
   * - :ref:`region <cmd-region>`
     - Windowed plot of large regions, up to whole chromosomes
   * - :ref:`composite <cmd-composite>`
     - Per-element profiles of a repeat family aligned to a consensus sequence
   * - :ref:`wgmeth <cmd-wgmeth>`
     - Genome-wide per-site output in bedMethyl or DSS format
   * - :ref:`scoredist <cmd-scoredist>`
     - Distribution of modified base scores
   * - :ref:`adjustcutoffs <cmd-adjustcutoffs>`
     - Change modified / unmodified call cut-offs in a methylartist database
   * - :ref:`db-nanopolish <cmd-db-nanopolish>`
     - Build a database from nanopolish output
   * - :ref:`db-megalodon <cmd-db-megalodon>`
     - Build a database from megalodon per-read text output
   * - :ref:`db-guppy <cmd-db-guppy>`
     - Build a database from guppy basecalled FAST5 files
   * - :ref:`db-custom <cmd-db-custom>`
     - Build a database from an arbitrary per-read table
   * - :ref:`db-sub <cmd-db-sub>`
     - Build a database from a C/T substitution BAM (``MD`` tag)

.. note::
   The five ``db-`` subcommands build methylartist SQLite databases from older
   or non-standard modified base callers. They are only needed when your BAM
   files lack ``MM`` and ``ML`` tags.


.. _input-data:

Input data
----------

**Alignments.** BAM files must be coordinate-sorted and indexed
(``samtools index``), and should use the same read names as any associated
methylation database.

**Sample data file** (``-d/--data``). ``segmeth``, ``locus``, ``region`` and
``composite`` accept a whitespace-delimited text file with one sample per line:
a BAM file and its methylation database. ``locus``, ``region`` and
``composite`` also read an optional third column holding a sample colour:

.. code-block:: text

   MCF7_ATCC.haplotag.bam   MCF7_ATCC.megalodon.db   #FC766A
   MCF7_ECACC.haplotag.bam  MCF7_ECACC.megalodon.db  #184A45

.. note::
   GTF chromosome names must match the BAM and reference, e.g. ``chr10``
   rather than ``10`` for hg38-style references.


.. _cmd-segmeth:

.. rst-class:: subcommand

segmeth
-------

``segmeth`` creates aggregate modified / unmodified call counts over intervals.
Its output is the required input for :ref:`segplot <cmd-segplot>`.

The intervals file (``-i``) is a whitespace-delimited BED file with at least
chromosome, start and end. Optional fourth and fifth columns give a label
(``seg_name``, used as the category by ``segplot``) and strand. One or more BAM
files can be supplied with ``-b`` (comma-delimited), or BAM/database pairs with
``-d`` (see :ref:`input-data`).

The intervals can be any annotation, e.g. ENCODE functional elements (promoters,
enhancers), repeat families, or genome-wide windows made with
``bedtools makewindows``:

.. code-block:: console

   cat /path/to/ref.fasta.fai | awk '$2>10e6 {print $1"\t"$2}' > hg38.genome
   bedtools makewindows -g hg38.genome -w 10000 > hg38.10kbp_windows.bed

The output is a table giving, per region and sample, the number of modified,
unmodified and no-call sites and the modified fraction
(modified / (modified + unmodified)):

.. code-block:: text

   seg_id            seg_chrom  seg_start  seg_end  seg_name  seg_strand  MCF7_ATCC.haplotag_m_meth_calls  MCF7_ATCC.haplotag_m_unmeth_calls  MCF7_ATCC.haplotag_m_no_calls  MCF7_ATCC.haplotag_m_methfrac  ...
   chr1:10000-20000  chr1       10000      20000    WG_10kbp  .           4836                             1205                               893                            0.8005297136235723             ...
   chr1:20000-30000  chr1       20000      30000    WG_10kbp  .           1923                             2641                               802                            0.42134092900964065            ...

.. program:: methylartist segmeth

.. rubric:: Input

.. option:: -i <bed>, --intervals <bed>

   :req:`required` BED file of intervals (BED3, optionally with label and
   strand columns).

.. option:: -b <bams>, --bams <bams>

   One or more BAMs (or bedMethyl files with ``--bedmethyl``) with ``MM``/``ML``
   tags. Comma-delimited for more than one.

.. option:: -d <file>, --data <file>

   Text file with a BAM filename and corresponding methylation database per
   line (whitespace-delimited).

.. option:: --bedmethyl

   Input is (tabix-indexed) bedMethyl. Not compatible with ``--phased``.

.. option:: --ctbam <bams>

   Which BAM(s) are C/T substitution data (comma-delimited).

.. option:: --ref <fasta>

   Reference genome FASTA, indexed with ``samtools faidx``. Required for
   modified-base BAMs.

.. option:: --motif <motif>

   Expected modification motif; required for modified-base BAMs. IUPAC codes
   allowed, e.g. ``CG``, ``GATC`` or ``DRACH``;
   bracket the modified base if ambiguous, e.g. ``C[C]WGG``.

.. option:: -m <mods>, --mods <mods>

   Modifications to count, comma-delimited (default: all available).

.. rubric:: Read filtering and calling

.. option:: -q <int>, --min_mapq <int>

   Minimum mapping quality. Default: ``10``.

.. option:: --meth_thresh <float>

   Modified base probability threshold. Default: ``0.8``.

.. option:: --can_thresh <float>

   Canonical base probability threshold. Default: ``0.8``.

.. option:: --max_read_density <float>

   Filter out reads with call density >= this value; can be helpful for
   footprinting assays. Default: none.

.. option:: --excl_ambig

   Do not consider reads that align entirely within the segment.

.. option:: --spanning_only

   Only consider reads that span the whole segment.

.. option:: --primary_only

   Ignore non-primary alignments.

.. option:: --lowmeth_thresh <float>

   Per-read modified fraction at or below which a read is counted in the
   low-methylation read count column. Default: ``0.1``.

.. option:: --highmeth_thresh <float>

   Per-read modified fraction at or above which a read is counted in the
   high-methylation read count column. Default: ``0.9``.

.. rubric:: Phasing and DMR prediction

.. option:: --phased

   Split counts by haplotype (``HP`` tag, e.g. from whatshap). Currently only
   two phases (diploid) are considered.

.. option:: --predict_dmr

   Enable DMR prediction in unphased data. A two-component mixture model is fit
   to per-read modified fractions in each segment. The ``--dmr_*`` options
   below set the thresholds a segment must pass.

.. option:: --dmr_minreads <int>

   Minimum reads per group. Default: ``8``.

.. option:: --dmr_minratio <float>

   Minimum read ratio between groups. Default: ``0.3``.

.. option:: --dmr_maxoverlap <float>

   Maximum overlap between the two distributions. Default: ``0.0``.

.. option:: --dmr_mindiff <float>

   Minimum difference between group means. Default: ``0.4``.

.. option:: --dmr_minmotifs <int>

   Minimum motif count in the segment. Default: ``20``.

.. rubric:: Output and performance

.. option:: -o <file>, --outfile <file>

   Output file name (default: generated from the input names).

.. option:: -p <int>, --procs <int>

   Number of processes. Strongly recommended for large interval sets.
   Default: ``1``.

**Example usage:**

.. code-block:: console

   methylartist segmeth -b first.bam,second.bam -i hg38.10kbp_windows.bed \
       --ref /path/to/ref.fasta --motif CG -p 32

Using a sample data file of BAM / database pairs:

.. code-block:: console

   methylartist segmeth -d MCF7_data_megalodon.txt -i MCF7_megalodon_annotations.bed -p 32


.. _cmd-segplot:

.. rst-class:: subcommand

segplot
-------

``segplot`` makes strip (default), violin (``-v``) or ridge (``-g``) plots from
a ``segmeth`` output table. ``-c/--categories`` selects which interval labels
(the ``seg_name`` column, e.g. promoters, enhancers, repeat families) to plot.

.. program:: methylartist segplot

.. rubric:: Input and selection

.. option:: -s <file>, --segmeth <file>

   :req:`required` Output table from ``methylartist segmeth``.

.. option:: -m <samples>, --samples <samples>

   Samples to plot, comma-delimited (default: all).

.. option:: -d <mods>, --mods <mods>

   Modifications to plot, comma-delimited (default: all).

.. option:: -c <categories>, --categories <categories>

   Categories to plot, comma-delimited; must match the ``seg_name`` column.

.. option:: -n <int>, --mincalls <int>

   Minimum number of calls (modified + unmodified) to include a segment.
   Default: ``10``.

.. option:: -r <int>, --minreads <int>

   Minimum reads in the interval. Default: ``1``.

.. option:: -q <int>, --min_mapq <int>

   Minimum mapping quality. Default: ``10``.

.. option:: --metadata <file>

   Sample metadata (tab-delimited with header, sample name as first column).

.. option:: --usemeta <columns>

   Metadata columns to append to the annotation (comma-delimited).

.. rubric:: Plot type

.. option:: -v, --violin

   Draw violin plots.

.. option:: -g, --ridge

   Draw ridge plots.

.. option:: -a, --group_by_annotation

   Group plots by annotation rather than by sample.

.. option:: --ridge_alpha <float>

   Transparency of ridge plot fills. Default: ``1.0``.

.. option:: --ridge_spacing <float>

   Ridge plot spacing (generally negative). Default: ``-0.25``.

.. option:: --ridge_smoothing <float>

   Ridge plot smoothing; bigger is smoother. Default: ``0.5``.

.. rubric:: Appearance and output

.. option:: --width <inches>

   Figure width (default: automatic).

.. option:: --height <inches>

   Figure height. Default: ``6``.

.. option:: --pointsize <float>

   Point size for strip plots. Default: ``1``.

.. option:: --min <float>

   Y-axis minimum. Default: ``-0.15``.

.. option:: --max <float>

   Y-axis maximum. Default: ``1.15``.

.. option:: --ylabel <text>

   Y-axis label. Default: ``pct methylation``.

.. option:: --tiltlabel

   Rotate x-axis labels by 45°.

.. option:: --vertlabel

   Rotate x-axis labels by 90°.

.. option:: --palette <name>

   Colour palette. Default: ``tab10``. See the
   `seaborn palettes <https://seaborn.pydata.org/tutorial/color_palettes.html>`__
   for alternatives, e.g. ``magma``.

.. option:: -o <file>, --outfile <file>

   Output file name (default: generated from input).

.. option:: --svg

   Write an editable SVG instead of PNG (e.g. for Illustrator or Inkscape).
   Strip plots with many points can make very large files.

**Example usage:**

Strip plot of whole-genome CpG methylation in 10 kbp bins, promoters (EPD), and
L1HS and SVA retrotransposons:

.. code-block:: console

   methylartist segplot -s MCF7_megalodon_annotations.segmeth.tsv

The same data as violin plots:

.. code-block:: console

   methylartist segplot -s MCF7_megalodon_annotations.segmeth.tsv -v

Ridge plot of selected L1 subfamilies:

.. code-block:: console

   methylartist segplot -s L1_FL.MCF7_data_megalodon.segmeth.tsv \
       -c L1HS,L1PA2,L1PA3,L1PA4,L1PA5,L1PA6,L1PA7,L1PA8 -g --palette magma

.. figure:: L1_FL.MCF7_data_megalodon.segmeth.mc10.mr1.ridge.segplot.png
   :width: 80%

   Ridge plot (``-g``). Add ``-a`` to group by annotation rather than sample.


.. _cmd-locus:

.. rst-class:: subcommand

locus
-----

``locus`` plots a detailed methylation profile of one interval
(``chrom:start-end``) for one or more samples. It takes BAM files (``-b``) or a
sample data file (``-d``). From top to bottom, the figure shows:

1. genome coordinates and gene models (with ``-g/--gtf``)
2. read alignments, with modified (filled) and unmodified (open) calls
3. the translation from genome coordinates to modification ("mod") space
4. raw per-call statistics (only with ``--include_raw_plot``)
5. the smoothed modified fraction for each sample
6. optional coverage (``-c``) and phase-difference (``--phasediff``) panels

Gene names are labelled by default when a GTF is supplied. ``--genes``
restricts the gene track to named genes. Haplotagged BAMs (e.g. from whatshap)
enable phased plots, and a VCF enables variant highlighting and splitting
reads by allele.

.. program:: methylartist locus

.. rubric:: Input and interval

.. option:: -i <chrom:start-end>, --interval <chrom:start-end>

   :req:`required` Interval to plot, e.g. ``chr7:1072064-1101499``. Commas in
   coordinates are allowed (``chr12:6,517,169-6,555,718``).

.. option:: -b <bams>, --bams <bams>

   One or more BAMs with ``MM``/``ML`` tags (comma-delimited).

.. option:: -d <file>, --data <file>

   Text file with a BAM filename, methylation database and optional colour per
   line (whitespace-delimited).

.. option:: -r <fasta>, --ref <fasta>

   Reference genome FASTA (``samtools faidx`` indexed). Required for
   modified-base BAMs.

.. option:: -n <motif>, --motif <motif>

   Expected modification motif; required for modified-base BAMs (optional with
   ``--rna``). IUPAC codes allowed.

.. option:: -m <mods>, --mods <mods>

   Modifications to plot, comma-delimited (default: all available). With more
   than one, each read is drawn once and its calls are coloured by
   modification. Where two modifications share a base (e.g. 5mC and 5hmC), one
   dot is drawn per position and a modified call takes precedence.

.. option:: --ctbam <bams>

   Which BAM(s) are C/T substitution data (comma-delimited).

.. option:: --motifsize <int>

   Modification motif size, used with ``-b/--bams``. Default: ``2`` (for
   ``CG``); set to ``1`` for single-base modifications such as 6mA. ``--rna``
   implies ``1``.

.. rubric:: Annotation

.. option:: -g <gtf>, --gtf <gtf>

   Genes or intervals to display, in (tabix-indexed) GTF format.

.. option:: -C <csi>, --csi <csi>

   CSI index for the GTF (optional).

.. option:: --genes <genes>

   Only show these genes (comma-delimited).

.. option:: --hidegenelabels

   Do not label genes in the gene track.

.. option:: --show_transcripts

   Plot all transcripts (uses ``transcript_id`` / ``transcript_name``
   attributes).

.. option:: --exonheight <float>

   Exon height. Default: ``0.8``.

.. option:: --bed <bed>

   BED file of extra annotations (BED3+3: chrom, start, end, label, strand,
   colour).

.. option:: --hidebedlabel

   Hide labels on the ``--bed`` track.

.. option:: -l <start-end>, --highlight <start-end>

   Region(s) to highlight, ``start-end``; comma-delimited for several. A
   ``chrom:`` prefix is accepted and ignored.

.. option:: --highlight_bed <bed>

   Highlight regions from a BED3+1 file (chrom, start, end, optional colour
   understood by matplotlib).

.. option:: --highlight_subplot

   Draw sub-plots of the smoothed profile for each highlighted region, grouped
   by colour map (including the ``--phasediff`` plot). Requires
   ``--highlight`` and ``--colormap``.

.. option:: --unambig_highlight

   Exclude reads that lie entirely within the highlighted region(s).

.. rubric:: Read and call filtering

.. option:: -q <int>, --min_mapq <int>

   Minimum mapping quality. Default: ``10``.

.. option:: --meth_thresh <float>

   Modified base probability threshold. Default: ``0.8``.

.. option:: --can_thresh <float>

   Canonical base probability threshold. Default: ``0.8``.

.. option:: --mincalls <int>

   Drop mod-space positions with fewer calls (modified + unmodified) than this.
   Default: ``0``, or ``3`` with ``--rna``.

.. option:: --max_read_density <float>

   Filter out reads with call density >= this value (footprinting assays).
   Default: none.

.. option:: --excl_ambig

   Only use reads that extend beyond the interval on at least one side.

.. option:: --primary_only

   Ignore non-primary alignments.

.. option:: --allreads

   Show all alignments (secondary/supplementary alignments are hidden by
   default).

.. option:: --readmask <intervals>

   Hide reads in interval(s): ``start-end`` or ``chrom:start-end`` (chrom
   ignored), comma-delimited.

.. rubric:: Coverage and masking

.. option:: -c <bams>, --plot_coverage <bams>

   Add a coverage panel from BAM(s) (comma-delimited).

.. option:: --logcover

   Apply log2(count + 1) to coverage.

.. option:: --coverprocs <int>

   Processes for the coverage calculation. Default: ``1``.

.. option:: --cover_ymin <float>

   Y-axis minimum for the coverage plot. Default: ``0``.

.. option:: --maskcutoff <int>

   Read-count masking cutoff for the smoothed plot. Default: ``1``.

.. option:: --maxmaskedfrac <float>

   Skip a sample's smoothed plot if the masked fraction exceeds this value.
   Default: ``1.0``.

.. option:: --nomask

   Do not draw segment masks.

.. rubric:: Smoothing

.. option:: -s <int>, --smoothwindowsize <int>

   Smoothing window size (default: automatic).

.. option:: -t <int>, --slidingwindowstep <int>

   Step size of the initial sliding window. Default: ``1``.

.. option:: --slidingwindowsize <int>

   Size of the initial sliding window used for the coverage check. Default:
   ``2``.

.. option:: --smoothfunc <name>

   Smoothing function: ``flat``, ``hanning``, ``hamming``, ``bartlett`` or
   ``blackman``. Default: ``hanning``.

.. option:: --smoothalpha <float>

   Transparency of the smoothed lines. Default: ``1.0``.

.. option:: --smoothlinewidth <float>

   Width of the smoothed lines. Default: ``4.0``.

.. option:: --shuffle

   Shuffle sample order in the smoothed plot (may reduce visual bias from
   drawing order).

.. option:: --smoothed_csv <file|auto>

   Write the smoothed values to CSV, to a given filename or ``auto``.

.. option:: --modspace <int>

   Spacing between links in the mod-space panel (default: automatic).

.. rubric:: Phasing and variants

.. option:: --phased

   Split samples into phases (``HP`` tag).

.. option:: --phasediff

   Add a panel with the absolute difference between phases. Requires
   ``--phased``.

.. option:: --ignore_ps

   Ignore the phase set (``PS``) tag when plotting phased data (use ``HP``
   only).

.. option:: --include_unphased

   With ``--phased``, add an "unphased" category.

.. option:: --color_by_hp

   Colour samples by ``HP`` value. Requires ``--phased``.

.. option:: --color_by_phase

   Colour samples by phase. Requires ``--phased``.

.. option:: --phase_labels <labels>

   With ``--color_by_hp``, replace HP values with labels, e.g.
   ``1:Father,2:Mother``.

.. option:: --variants <vcf>

   Variants to highlight on reads (bgzipped, tabix-indexed VCF).

.. option:: --splitvar <id>

   Split reads by allele of the variant with this ID (``ID`` field of the
   ``--variants`` VCF).

.. option:: --variantpalette <name>

   Palette for variant ticks. Default: ``Set1``.

.. option:: --variantsize <float>

   Size of variant ticks. Default: ``6``.

.. rubric:: Direct RNA mode

See :ref:`locus-rna` below for how these options interact.

.. option:: --rna

   Direct RNA mode. Plot each modification as bars against genome coordinates,
   with no smoothing and no mod-space translation. Implies ``--motifsize 1``
   and makes ``--motif`` optional.

.. option:: --rnabars

   Keep bars where more than one series shares a panel, instead of dots joined
   by their spread.

.. option:: --nocaps

   Do not mark the top of each bar with a dot.

.. option:: --norings

   Do not ring sites where every series has the same value.

.. option:: --dotsize <float>

   Marker area for site dots. Default: ``22``.

.. option:: --dumbbellcolor <colour>

   Colour of the line joining a site's lowest and highest series. Default:
   ``#8c8c8c``.

.. option:: --dumbbellwidth <float>

   Width of that line. Default: ``1.2``.

.. rubric:: Panels and layout

.. option:: -p <ratios>, --panelratios <ratios>

   Relative panel heights as comma-separated integers, in the panel order
   listed above. Default: ``1,5,1,3,3``. Six values are required with
   ``-c/--plot_coverage`` or ``--phasediff``.

.. option:: --skip_align_plot

   Do not plot read alignments.

.. option:: --include_raw_plot

   Include the raw per-call statistic panel (hidden by default).

.. option:: --statname <text>

   Label for the raw statistic panel.

.. option:: --samplebox

   Draw a box with sample labels next to the alignments.

.. option:: --width <inches>

   Image width. Default: ``16``.

.. option:: --height <inches>

   Image height. Default: ``8``, or scaled to the panel count with ``--rna``.

.. option:: --ymin <float>

   Y-axis minimum for the smoothed plot. Default: ``-0.05``.

.. option:: --ymax <float>

   Y-axis maximum for the smoothed plot. Default: ``1.05``.

.. option:: --nticks <int>

   Number of axis ticks. Default: ``10``.

.. option:: --hidelegend

   Hide legends.

.. option:: --notext

   Remove all text from the figure.

.. rubric:: Read glyphs

.. option:: --readmarker <marker>

   Marker for (un)modified calls in the read panel (any matplotlib marker).
   Default: ``o``.

.. option:: --readmarkersize <float>

   Marker size. Default: ``2.0``.

.. option:: --markeralpha <float>

   Marker transparency. Default: ``1.0``.

.. option:: --readopenmarkeredgecolor <colour>

   Edge colour of open (unmodified) markers (default: sample colour).

.. option:: --readlinewidth <float>

   Width of read alignment lines. Default: ``1.0``.

.. option:: --readlinealpha <float>

   Transparency of read alignment lines. Default: ``0.25``.

.. option:: --readlinelight <float>

   With more than one modification shown, lighten read lines toward white by
   this fraction so the modification dots stay legible. Default: ``0.45``.

.. rubric:: Colours

.. option:: --samplepalette <name>

   Palette for samples. Default: ``tab10``.

.. option:: --colormap <file|auto>

   Map annotations to colours, from a mapping file or ``auto``.

.. option:: --coverpalette <name>

   Palette for the coverage plot. Default: ``mako``.

.. option:: --highlightpalette <name>

   Palette for highlights. Default: ``Blues``.

.. option:: --highlight_alpha <float>

   Highlight transparency (0–1). Default: ``0.25``.

.. option:: --genepalette <name>

   Palette for gene models. Default: ``viridis``.

.. rubric:: Output

.. option:: -o <file>, --outfile <file>

   Output file name (default: generated from input).

.. option:: --svg

   Write SVG instead of PNG.

Examples
~~~~~~~~

GPER1 locus in hg38, highlighting the GeneHancer element ``GH07J001085``:

.. code-block:: console

   methylartist locus -d MCF7_data_megalodon.txt -i chr7:1072064-1101499 \
       -g Homo_sapiens.GRCh38.97.chr.sorted.gtf.gz --genes GPER1 \
       -l 1085667-1089471

.. figure:: GPER1.MCF7_data_megalodon.chr7_1072064-1101499.m.ms1.smw38.locus.meth.png
   :width: 100%

   ``--genes GPER1`` restricts the gene track. Leave it out to show all genes
   in the window.

With modified-base BAMs, supply the reference and motif:

.. code-block:: console

   methylartist locus -b bam1.bam,bam2.bam -i chr7:1072339-1107779 \
       -l 1100000-1101234 -g Homo_sapiens.GRCh38.97.chr.sorted.gtf.gz \
       --motif CG --ref Homo_sapiens_assembly38.fasta --width 18

Custom sample colours (third column of the ``-d`` file) and highlights from a
BED file:

.. code-block:: console

   methylartist locus -d MCF7_data_megalodon.colours.txt -i chr17:39677914-39738361 \
       -g Homo_sapiens.GRCh38.97.chr.sorted.gtf.gz --genes ERBB2 \
       --highlight_bed erbb2.highlights.txt --highlightpalette viridis

.. figure:: ERBB2.MCF7_data_megalodon.colours.chr17_39677914-39738361.m.ms1.smw38.locus.meth.png
   :width: 100%

   ERBB2 (HER2) locus with user-defined sample colours.

Short-read C/T substitution data (EM-seq / WGBS):

.. code-block:: console

   methylartist locus -b NA12878.EMSEQ.GAPDH.bam --ctbam NA12878.EMSEQ.GAPDH.bam \
       -i chr12:6,517,169-6,555,718 -g Homo_sapiens.GRCh38.97.chr.sorted.gtf.gz \
       --ref Homo_sapiens_assembly38.fasta.gz --motif CG

Phased plot of the PEG3 imprinted region (haplotagged BAMs):

.. code-block:: console

   methylartist locus -d MCF7_data_megalodon.txt -i chr19:56810076-56870725 \
       -l 56835376-56840476 -g Homo_sapiens.GRCh38.97.chr.sorted.gtf.gz \
       --genes PEG3 --slidingwindowsize 20 -s 36 --samplepalette viridis --phased

.. figure:: PEG3.MCF7_data_megalodon.chr19_56810076-56870725.m.phased.ms1.smw36.locus.meth.png
   :width: 100%

   Phased profiles of the ATCC and ECACC MCF7 lines.

Splitting reads by the alleles of one variant:

.. code-block:: console

   methylartist locus -b sample.bam -i chr19:56800082-56860726 -m m --motif CG \
       --ref hg38.fasta --nomask --gtf Homo_sapiens.GRCh38.97.chr.sorted.gtf.gz \
       --variants example_variant.vcf.gz --splitvar mysnpid

.. figure:: sample.chr19_56800082_56860726.m.split_mysnpid.ms1.smw30.locus.meth.png
   :width: 100%

   Reads split by allele of variant ``mysnpid``.

.. _locus-rna:

Direct RNA mode
~~~~~~~~~~~~~~~

``--rna`` plots each modification as bars at its own positions against genome
coordinates, showing the fraction modified at each site. It does not smooth
values or translate positions into mod space. Smoothing assumes that values
between neighbouring sites form a real gradient. That holds for CpG
methylation domains, but not for modifications along a transcript.

In RNA mode:

- **One panel per modification.** RNA modifications sit on different bases
  (m6A on A, 5mC on C, pseudouridine on U), so they do not share positions.
  Samples and phases share a modification's panel. The figure grows taller with
  the number of modifications. ``--height`` overrides this and
  ``--panelratios`` is honoured.
- The mod-space panel is dropped and ``--motifsize`` defaults to ``1``.
- ``--motif`` is optional. ``--ref`` is still required.
- ``--mincalls`` defaults to ``3``. The right value depends on depth: too low
  gives spikes (e.g. 2/3 reads modified draws a 0.67 bar), and too high can
  hide real sites.
- Sites below ``--maskcutoff`` are drawn as outlines rather than filled.
- **Several series in one panel** (samples or phases) are drawn as a dot per
  series, joined by a line from the lowest to the highest value ("dumbbell").
  Series that land on the same value are ringed (``--norings`` turns this off),
  and ``--rnabars`` brings back the bars. ``--dotsize``, ``--dumbbellcolor``,
  ``--dumbbellwidth`` and ``--nocaps`` adjust the marks.
- With more than one modification, read lines are lightened
  (``--readlinelight``) so the modification dots stand out.

Example, m6A in a single sample:

.. code-block:: console

   methylartist locus -b HPDE6c7.RNA.bam -i chr19:47722400-47763300 -m a --rna \
       -r hg38.fasta --mincalls 20 -g Homo_sapiens.GRCh38.97.chr.sorted.gtf.gz

Adding pseudouridine (``-m a,17802``) gives one panel per modification, and
supplying several samples replaces the bars with dumbbells.


.. _cmd-region:

.. rst-class:: subcommand

region
------

``region`` is like ``locus`` but uses binned (windowed) methylation, which
scales to large regions up to whole chromosomes (e.g. ``chr1:1-<length>``;
chromosome lengths are in the ``.fai`` index). Windows are normalised to motif
content (``-n``, e.g. ``CG``), and the window count and smoothing are set
automatically unless overridden with ``-w`` and ``-s``.

The read alignment panel is disabled automatically for intervals over 5 Mbp;
use ``--force_align_plot`` to keep it.

.. program:: methylartist region

.. rubric:: Input and interval

.. option:: -i <chrom:start-end>, --interval <chrom:start-end>

   :req:`required` Interval to plot.

.. option:: -n <motif>, --motif <motif>

   :req:`required` Motif used to normalise window sizes (e.g. ``CG``).

.. option:: -r <fasta>, --ref <fasta>

   :req:`required` Reference genome FASTA.

.. option:: -b <bams>, --bams <bams>

   One or more BAMs with ``MM``/``ML`` tags (comma-delimited).

.. option:: -d <file>, --data <file>

   Text file with a BAM filename, methylation database and optional colour per
   line (whitespace-delimited).

.. option:: --bedmethyl

   Input is (tabix-indexed) bedMethyl.

.. option:: --ctbam <bams>

   Which BAM(s) are C/T substitution data (comma-delimited).

.. option:: -m <mods>, --mods <mods>

   Modifications to consider (comma-delimited, default: all available).

.. option:: --motifsize <int>

   Modification motif size, used with ``-b/--bams``. Default: ``2``; set to
   ``1`` for e.g. 6mA.

.. option:: --eff <sample:eff,...>

   Conversion efficiency (e.g. for bisulfite- or EM-seq), as comma-delimited
   ``sample:efficiency``, e.g. ``MySample1.m:0.9,MySample2.m:0.8``.

.. rubric:: Read and call filtering

.. option:: -q <int>, --min_mapq <int>

   Minimum mapping quality. Default: ``10``.

.. option:: --meth_thresh <float>

   Modified base probability threshold. Default: ``0.8``.

.. option:: --can_thresh <float>

   Canonical base probability threshold. Default: ``0.8``.

.. option:: --max_read_density <float>

   Filter out reads with call density >= this value. Default: none.

.. option:: --primary_only

   Ignore non-primary alignments.

.. option:: --allreads

   Show all alignments (secondary/supplementary hidden by default).

.. option:: --readmask <intervals>

   Hide reads in interval(s): ``start-end`` or ``chrom:start-end``,
   comma-delimited.

.. rubric:: Windows and smoothing

.. option:: -w <int>, --windows <int>

   Number of windows (default: automatic).

.. option:: --maxuncovered <float>

   Maximum percentage of uncovered windows tolerated. Default: ``50.0``.

.. option:: --min_window_calls <int>

   Minimum reads per window to include it. Default: ``1``.

.. option:: -s <int>, --smoothwindowsize <int>

   Smoothing window size (default: automatic).

.. option:: --smoothfunc <name>

   ``flat``, ``hanning``, ``hamming``, ``bartlett`` or ``blackman``. Default:
   ``hanning``.

.. option:: --smoothalpha <float>

   Transparency of the smoothed lines. Default: ``1.0``.

.. option:: --smoothlinewidth <float>

   Width of the smoothed lines. Default: ``4.0``.

.. option:: --shuffle

   Shuffle sample order in the smoothed plot.

.. option:: --segment_csv <file>

   Write smoothed segment values to this CSV file.

.. rubric:: Annotation

.. option:: -g <gtf>, --gtf <gtf>

   Genes or intervals to display, in (tabix-indexed) GTF format.

.. option:: -C <csi>, --csi <csi>

   CSI index for the GTF (optional).

.. option:: --genes <genes>

   Only show these genes (comma-delimited).

.. option:: --labelgenes

   Label genes. Unlike ``locus``, gene labels are off by default here.

.. option:: --show_transcripts

   Plot all transcripts (uses ``transcript_id`` / ``transcript_name``).

.. option:: --exonheight <float>

   Exon height. Default: ``0.8``.

.. option:: --gene_track_height <int>

   Maximum number of gene track layers.

.. option:: --bed <bed>

   BED file of extra annotations (BED3+3).

.. option:: --hidebedlabel

   Hide labels on the ``--bed`` track.

.. option:: -l <start-end>, --highlight <start-end>

   Region(s) to highlight, comma-delimited; a ``chrom:`` prefix is ignored.

.. option:: --highlight_bed <bed>

   Highlights from a BED3+1 file (optional matplotlib colour in column 4).

.. option:: --highlight_centerline <width>

   Draw highlights as a centre line of this width.

.. rubric:: Coverage

.. option:: -c <bams>, --plot_coverage <bams>

   Add a coverage panel from BAM(s) (comma-delimited).

.. option:: --logcover

   Apply log2(count + 1) to coverage.

.. option:: --cover_ymin <float>

   Y-axis minimum for the coverage plot. Default: ``0``.

.. rubric:: Phasing and DMRs

.. option:: --phased

   Split by haplotype; currently two phases (diploid).

.. option:: --color_by_hp

   Colour samples by ``HP`` value. Requires ``--phased``.

.. option:: --write_dmrs

   Record differentially methylated windows to a file.

.. option:: --dmr_minreads <int>

   Minimum reads per group. Default: ``8``.

.. option:: --dmr_minratio <float>

   Minimum read ratio. Default: ``0.3``.

.. option:: --dmr_maxoverlap <float>

   Maximum overlap between distributions. Default: ``0.0``.

.. option:: --dmr_mindiff <float>

   Minimum difference between means. Default: ``0.4``.

.. option:: --dmr_minmotifs <int>

   Minimum motif count. Default: ``20``.

.. note::
   In methylartist |release|, ``region`` accepts ``--write_dmrs`` and the
   ``--dmr_*`` options, but its code never reads them, so they have no effect.
   Use ``segmeth --predict_dmr`` for DMR prediction.

.. rubric:: Panels and layout

.. option:: --panelratios <ratios>

   Relative panel heights: 4 comma-separated integers (5 with
   ``--plot_coverage``). Default: ``1,5,3,3``. A ``0`` hides a panel, e.g.
   ``1,0,1,4`` with ``--skip_align_plot``.

.. option:: --skip_align_plot

   Blank the alignment panel (useful for long regions or to save time).

.. option:: --force_align_plot

   Keep the alignment panel over regions > 5 Mbp.

.. option:: --modspace <int>

   Spacing between links in the top panel (default: automatic).

.. option:: --width <inches>

   Image width. Default: ``16``.

.. option:: --height <inches>

   Image height. Default: ``8``, or ``4.5`` with ``--skip_align_plot``.

.. option:: --scale_fullwidth <length>

   Scale the plot width relative to this length (e.g. the length of chr1), so
   that plots of several chromosomes share a scale.

.. option:: --ymin <float>

   Y-axis minimum for the smoothed plot. Default: ``-0.05``.

.. option:: --ymax <float>

   Y-axis maximum for the smoothed plot. Default: ``1.05``.

.. option:: --nticks <int>

   Number of axis ticks. Default: ``10``.

.. rubric:: Colours

.. option:: --samplepalette <name>

   Palette for samples. Default: ``tab10``.

.. option:: --colormap <file|auto>

   Map annotations to colours, from a mapping file or ``auto``.

.. option:: --coverpalette <name>

   Palette for the coverage plot. Default: ``mako``.

.. option:: --highlightpalette <name>

   Palette for highlights. Default: ``Blues``.

.. option:: --highlight_alpha <float>

   Highlight transparency (0–1). Default: ``0.25``.

.. option:: --genepalette <name>

   Palette for gene models. Default: ``viridis``.

.. rubric:: Output and performance

.. option:: -o <file>, --outfile <file>

   Output file name (default: generated from input).

.. option:: -p <int>, --procs <int>

   Number of processes. Default: ``1``.

.. option:: --svg

   Write SVG instead of PNG.

Examples
~~~~~~~~

The PGR region on chr11 in MCF7 cells, with a highlighted GeneHancer element:

.. code-block:: console

   methylartist region -i chr11:100956822-101228191 -d MCF7_data_megalodon.txt \
       -g Homo_sapiens.GRCh38.97.chr.sorted.gtf.gz -p 32 -n CG \
       -r Homo_sapiens_assembly38.fasta --samplepalette magma \
       -l 101126888-101129371 --highlightpalette viridis

.. figure:: MCF7_data_megalodon.chr11_100956822-101228191.m.s10.w500.m1.region.meth.png
   :width: 100%

   ``region`` plot of a ~270 kbp interval.

A whole chromosome, with the alignment panel turned off:

.. code-block:: console

   methylartist region -i chr22:1-50818468 -d MCF7_data_megalodon.txt -p 32 \
       -g Homo_sapiens.GRCh38.97.chr.sorted.gtf.gz -n CG \
       -r Homo_sapiens_assembly38.fasta --skip_align_plot --panelratios 1,0,1,4 \
       --genepalette viridis --samplepalette viridis

.. figure:: MCF7_data_megalodon.chr22_1-50818468.m.s406.w40059.m67.region.meth.png
   :width: 100%

   Whole-chromosome view of chr22.


.. _cmd-composite:

.. rst-class:: subcommand

composite
---------

``composite`` aligns each element of a repeat family (e.g. L1HS) to a
consensus sequence and plots the per-element profiles and their mean. Elements
come from a BED file with strand (``-s``), and the consensus is a single-sequence
FASTA (``-t``), e.g. L1.3
(`L19088.1 <https://www.ncbi.nlm.nih.gov/nuccore/L19088.1>`__).

Example ``-s`` input (derived from RepeatMasker):

.. code-block:: text

   chr1    34566056    34572105    L1HS    -
   chr1    67078892    67084915    L1HS    -
   chr1    71513699    71519742    L1HS    +

Example ``--blocks`` file (start, end, name, hex colour, in consensus
coordinates):

.. code-block:: text

   910 1926 ORF1 #bcbddc
   1990 5817 ORF2 #756bb1

.. program:: methylartist composite

.. rubric:: Input

.. option:: -s <bed>, --segdata <bed>

   :req:`required` Elements to align: chrom, start, end and strand. The
   strand (``+``/``-``) may be in column 4, or in column 5 after a name column
   (as in the example above).

.. option:: -r <fasta>, --ref <fasta>

   :req:`required` Reference genome FASTA.

.. option:: -t <fasta>, --teref <fasta>

   :req:`required` Consensus (e.g. transposable element) FASTA.

.. option:: -b <bams>, --bams <bams>

   One or more BAMs with ``MM``/``ML`` tags (comma-delimited).

.. option:: -d <file>, --data <file>

   Text file with a BAM filename, methylation database and optional colour per
   line (whitespace-delimited).

.. option:: --mod <mod>

   Modification to plot (default: inferred from the sample name; available codes
   are listed in the output).

.. option:: --motif <motif>

   Modified motif. Default: ``CG``.

.. rubric:: Filtering

.. option:: -q <int>, --min_mapq <int>

   Minimum mapping quality. Default: ``10``.

.. option:: --meth_thresh <float>

   Modified base probability threshold. Default: ``0.8``.

.. option:: --can_thresh <float>

   Canonical base probability threshold. Default: ``0.8``.

.. option:: -l <float>, --lenfrac <float>

   Fraction of the consensus length that must align. Default: ``0.95``.

.. option:: --mincalls <int>

   Minimum call count to include an element. Default: ``100``.

.. option:: --minelts <int>

   Minimum number of output elements. Default: ``1``.

.. option:: --maxelts <int>

   Maximum number of output elements; if exceeded, elements are randomly
   sampled. Default: ``200``.

.. option:: --max_read_density <float>

   Filter out reads with call density >= this value. Default: none.

.. option:: --excl_ambig

   Only use reads that extend beyond the element on at least one side.

.. option:: --primary_only

   Ignore non-primary alignments.

.. option:: --phased

   Split by haplotype; currently two phases (diploid).

.. option:: --color_by_phase

   Colour samples by phase. Requires ``--phased``.

.. rubric:: Smoothing and range

.. option:: --slidingwindowsize <int>

   Sliding window size for the modified fraction. Default: ``10``.

.. option:: --slidingwindowstep <int>

   Sliding window step. Default: ``1``.

.. option:: --smoothwindowsize <int>

   Smoothing window size. Default: ``8``.

.. option:: --smoothfunc <name>

   ``flat``, ``hanning``, ``hamming``, ``bartlett`` or ``blackman``. Default:
   ``hanning``.

.. option:: --start <int>

   Start plotting at this consensus position.

.. option:: --end <int>

   End plotting at this consensus position.

.. rubric:: Appearance and output

.. option:: --blocks <file>

   Blocks to highlight (text file: start, end, name, hex colour).

.. option:: --meanplot_ylabel <text>

   Y-axis label of the mean plot. Default: ``% methylation``.

.. option:: --meanplot_cutoff <int>

   Override the site coverage cutoff for the mean plot (the automatic value is
   reported in the output).

.. option:: -c <name>, --palette <name>

   Palette for samples. Default: ``tab10``.

.. option:: -a <float>, --alpha <float>

   Line transparency. Default: ``0.3``.

.. option:: -w <float>, --linewidth <float>

   Line width. Default: ``1``.

.. option:: --ymin <float>

   Y-axis minimum for the smoothed plot. Default: ``-0.05``.

.. option:: --ymax <float>

   Y-axis maximum for the smoothed plot. Default: ``1.05``.

.. option:: -o <file>, --outfile <file>

   Output file name (default: generated from input).

.. option:: --output_table

   Also write per-site data to a TSV table.

.. option:: -p <int>, --procs <int>

   Number of processes. Default: ``1``.

.. option:: --svg

   Write SVG instead of PNG.

**Example usage:**

.. code-block:: console

   methylartist composite -d MCF7_data_megalodon.txt -s L1HS.bed \
       -r Homo_sapiens_assembly38.fasta -t L1.3.fa -p 32 --blocks L1.3.highlights.bed

.. figure:: MCF7_data_megalodon.L1HS.composite.png
   :width: 100%

   Composite plot of L1HS elements, with ORF1 and ORF2 highlighted.


.. _cmd-wgmeth:

.. rst-class:: subcommand

wgmeth
------

``wgmeth`` writes genome-wide statistics for every motif site covered by at
least one call. The default output is bedMethyl (0-based):

.. code-block:: text

   chr1    10467   10468   MCF7_ECACC.nanopolish    3   .   10467   10468   0,0,0   3   1.0
   chr1    10469   10470   MCF7_ECACC.nanopolish    3   .   10469   10470   0,0,0   3   1.0

With ``--dss`` it writes a 1-based table for DMR calling with
`DSS <https://bioconductor.org/packages/DSS/>`__ (position, total calls ``N``,
modified calls ``X``):

.. code-block:: text

   chr     pos     N       X
   chr1    10468   3       3
   chr1    10483   6       5

.. program:: methylartist wgmeth

.. rubric:: Input

.. option:: -b <bam>, --bam <bam>

   :req:`required` BAM used for modification calling (with ``MM``/``ML`` tags,
   unless ``-d`` is given).

.. option:: -d <db>, --methdb <db>

   Methylation database (for BAMs without ``MM``/``ML`` tags).

.. option:: -r <fasta>, --ref <fasta>

   Reference genome FASTA (``samtools faidx`` indexed). Required for
   modified-base BAMs.

.. option:: -f <fai>, --fai <fai>

   FASTA index. Default: ``<ref>.fai``. Required for ``.db`` input.

.. option:: --motif <motif>

   Expected modification motif; required for modified-base BAMs. IUPAC codes
   allowed.

.. option:: -m <mod>, --mod <mod>

   Output a specific modification (names vary; see the output for hints).

.. option:: --ctbam <bams>

   Which BAM(s) are C/T substitution data (comma-delimited).

.. rubric:: Filtering

.. option:: -q <int>, --min_mapq <int>

   Minimum mapping quality. Default: ``10``.

.. option:: --meth_thresh <float>

   Modified base probability threshold. Default: ``0.8``.

.. option:: --can_thresh <float>

   Canonical base probability threshold. Default: ``0.8``.

.. option:: --max_read_density <float>

   Filter out reads with call density >= this value. Default: none.

.. option:: --primary_only

   Ignore non-primary alignments.

.. option:: -c <chrom>, --chrom <chrom>

   Limit analysis to one chromosome.

.. option:: -l <int>, --minlen <int>

   Minimum chromosome length. Default: ``0``.

.. rubric:: Output and performance

.. option:: --dss

   Output DSS format (1-based) instead of bedMethyl (0-based).

.. option:: --phased

   Split output into phases (currently 1 and 2).

.. option:: -o <file>, --outfile <file>

   Output file name (default: generated from input).

.. option:: -p <int>, --procs <int>

   Number of processes. Default: ``1``.

.. option:: -s <int>, --binsize <int>

   Bin size for parallelisation. Default: ``1000000``.

**Example usage:**

.. code-block:: console

   methylartist wgmeth -b sample.bam -r /path/to/ref.fasta --motif CG \
       -m m --dss -p 32


.. _cmd-scoredist:

.. rst-class:: subcommand

scoredist
---------

``scoredist`` plots the distribution of modified base scores, using the current
cut-offs, for one or more methylartist databases or modified-base BAMs. This
helps when choosing thresholds (see :ref:`adjustcutoffs <cmd-adjustcutoffs>`
and ``--meth_thresh`` / ``--can_thresh``).

.. program:: methylartist scoredist

.. option:: -m <mod>, --mod <mod>

   :req:`required` Modification to plot (available codes are listed if
   incorrect).

.. option:: -d <dbs>, --db <dbs>

   methylartist database(s), comma-delimited.

.. option:: -b <bams>, --bam <bams>

   One or more BAMs with ``MM``/``ML`` tags.

.. option:: -r <fasta>, --ref <fasta>

   Reference genome FASTA (``samtools faidx`` indexed).

.. option:: --motif <motif>

   Modified motif to consider (e.g. ``CG``).

.. option:: -n <int>, --n <int>

   Sample size. Default: ``1000000``.

.. option:: --xmin <float>

   X-axis minimum.

.. option:: --xmax <float>

   X-axis maximum.

.. option:: --lw <float>

   Line width. Default: ``2``.

.. option:: --palette <name>

   Palette for phases. Default: ``tab10``.

.. option:: -o <file>, --outfile <file>

   Output file name (default: generated from input).

.. option:: --svg

   Write SVG instead of PNG.

**Example usage:**

.. code-block:: console

   methylartist scoredist -d MCF7_ATCC.megalodon.db,MCF7_ECACC.megalodon.db -m m

.. figure:: MCF7_ATCC.megalodon.db_MCF7_ECACC.megalodon.db.scoredist.png
   :width: 70%

   Score distributions for two databases.


.. _cmd-adjustcutoffs:

.. rst-class:: subcommand

adjustcutoffs
-------------

``adjustcutoffs`` updates a methylartist database **in place** with new
cut-offs for calling a site modified or unmodified.

.. program:: methylartist adjustcutoffs

.. option:: -d <db>, --db <db>

   :req:`required` methylartist database.

.. option:: --mod <mod>

   :req:`required` Modification to adjust (available codes are listed if
   incorrect).

.. option:: -m <float>, --methylated <float>

   :req:`required` Mark as modified above this value.

.. option:: -u <float>, --unmethylated <float>

   :req:`required` Mark as unmodified below this value.

**Example usage:**

.. code-block:: console

   methylartist adjustcutoffs -d sample.megalodon.db --mod m -m 0.9 -u 0.1


Database builders
-----------------

These subcommands build methylartist SQLite databases (``.db``) for use with a
``-d/--data`` sample file. They are only needed when BAM files lack ``MM`` and
``ML`` tags.

.. _cmd-db-nanopolish:

.. rst-class:: subcommand

db-nanopolish
~~~~~~~~~~~~~

Loads **nanopolish** methylation calls into a database.

.. program:: methylartist db-nanopolish

.. option:: -m <files>, --methdata <files>

   :req:`required` Whole-genome nanopolish methylation output; comma-delimited
   for several files.

.. option:: -d <db>, --db <db>

   Database name (default: inferred from the input).

.. option:: -t <float>, --thresh <float>

   Log-likelihood ratio threshold. Default: ``2.5`` (``2.0`` suggested with
   ``--scalegroup``).

.. option:: -s, --scalegroup

   Scale the threshold by the number of CpGs in a group.

.. option:: -n <name>, --modname <name>

   Modification name (tag to tell modifications apart when combining several).
   Default: ``CpG``.

.. option:: --motif <motif>

   Modification motif. Default: ``CG``.

.. option:: -a, --append

   Append to an existing database.

**Example usage:**

.. code-block:: console

   methylartist db-nanopolish -m sample_methylation.tsv -d sample_methyl.db

.. _cmd-db-megalodon:

.. rst-class:: subcommand

db-megalodon
~~~~~~~~~~~~

Loads **megalodon** per-read text output into a database. The input is
produced by:

.. code-block:: console

   megalodon_extras per_read_text modified_bases /path/to/megalodon_output

.. program:: methylartist db-megalodon

.. option:: -m <file>, --methdata <file>

   :req:`required` megalodon ``per_read_text`` modification output.

.. option:: -d <db>, --db <db>

   Database name (default: inferred from the input).

.. option:: -p <float>, --minprob <float>

   Probability threshold for calling a base modified or unmodified. Default:
   ``0.8``.

.. option:: --motifsize <int>

   Modification motif size. Default: ``2`` (``CG``); ``1`` for e.g. 6mA.

.. option:: -a, --append

   Append to an existing database.

**Example usage:**

.. code-block:: console

   methylartist db-megalodon -m per_read_modified_base_calls.txt -d sample.megalodon.db -p 0.85

.. _cmd-db-guppy:

.. rst-class:: subcommand

db-guppy
~~~~~~~~

Loads modified base calls from **guppy** basecalled FAST5 files into a
database.

.. program:: methylartist db-guppy

.. option:: -s <name>, --samplename <name>

   :req:`required` Sample name.

.. option:: -f <fast5>, --fast5 <fast5>

   :req:`required` FAST5 file with called bases.

.. option:: -b <bam>, --bam <bam>

   :req:`required` BAM with alignments of the reads in the FAST5.

.. option:: -r <fasta>, --ref <fasta>

   :req:`required` Reference genome FASTA (``samtools faidx`` indexed).

.. option:: -m <motif>, --motif <motif>

   :req:`required` Motif with the modified base in brackets, e.g. ``G[A]TC``
   or ``[C]G``.

.. option:: -n <name>, --modname <name>

   :req:`required` Modification name in the guppy FAST5 modified base alphabet
   (e.g. ``5mC``, ``6mA``).

.. option:: --minprob <float>

   Probability threshold for calling a base modified or unmodified. Default:
   ``0.8``.

.. option:: --include_unmatched

   Include sites where the read base does not match the reference base.

.. option:: --motifsize <int>

   Modification motif size. Default: ``2``.

.. option:: -p <int>, --procs <int>

   Number of processes. Default: ``1``.

.. option:: -a, --append

   Append to an existing database.

.. option:: --force

   Overwrite an existing database.

**Example usage:**

.. code-block:: console

   methylartist db-guppy -s sample1 -f reads.fast5 -b alignments.bam -r ref.fa \
       -m [C]G -n 5mC

.. _cmd-db-custom:

.. rst-class:: subcommand

db-custom
~~~~~~~~~

Converts an arbitrary per-read modified base table into a database. The table
needs at least these columns:

- read name
- chromosome
- genomic position (0-based)
- strand
- probability that the base is modified (0–1)

Columns are given with the options below as **0-based column numbers** (the
first column is ``0``). If the modified base is not
in a column (``--modbasecol``), set it with ``--modbase``. If the table has a
canonical-base score, pass its column with ``--canprob`` and set a cutoff with
``--mincanprob``. Otherwise p(canonical) is taken as 1 − p(modified).

.. program:: methylartist db-custom

.. option:: -m <file>, --methdata <file>

   :req:`required` Per-read modification table.

.. option:: --readname <col>

   :req:`required` Read name column number.

.. option:: --chrom <col>

   :req:`required` Chromosome column number.

.. option:: --pos <col>

   :req:`required` Genomic position column number (positions are 0-based).

.. option:: --strand <col>

   :req:`required` Strand column number.

.. option:: --modprob <col>

   :req:`required` Column number of the modified-base probability.

.. option:: --canprob <col>

   Column number of the canonical-base probability (default: 1 − modprob).

.. option:: --modbasecol <col>

   Column number of the modified base / motif name.

.. option:: --modbase <name>

   Modified base / motif name (overrides ``--modbasecol``).

.. option:: --header

   The input table has a header row.

.. option:: --delimiter <char>

   Column delimiter (default: whitespace, i.e. tab or space).

.. option:: -d <db>, --db <db>

   Database name (default: inferred from the input).

.. option:: --minmodprob <float>

   Threshold for calling a base modified. Default: ``0.8``.

.. option:: --mincanprob <float>

   Threshold for calling a base canonical (default: same as ``--minmodprob``).

.. option:: --motifsize <int>

   Modification motif size. Default: ``2``; ``1`` for e.g. 6mA.

.. option:: -a, --append

   Append to an existing database.

**Example usage:**

.. code-block:: console

   methylartist db-custom -m custom_methylation.csv --header --delimiter ',' \
       --readname 0 --chrom 1 --pos 2 --strand 3 --modprob 4 \
       --modbase CpG -d custom_methyl.db

.. _cmd-db-sub:

.. rst-class:: subcommand

db-sub
~~~~~~

Builds a database from a **C/T substitution BAM** (e.g. bisulfite or EM-seq)
that carries an ``MD`` tag. Modification status is read from C/T mismatches.

.. note::
   Substitution BAMs can also be used directly, without a database, by naming
   them with ``--ctbam`` in ``segmeth``, ``locus``, ``region`` and ``wgmeth``.

.. program:: methylartist db-sub

.. option:: -b <bam>, --bam <bam>

   :req:`required` BAM file with ``MD`` tags.

.. option:: -d <db>, --db <db>

   :req:`required` Database name (``.db`` is appended if needed).

.. option:: --append

   Append to an existing database.

**Example usage:**

.. code-block:: console

   methylartist db-sub -b sample_CT.bam -d sample_CT.db
