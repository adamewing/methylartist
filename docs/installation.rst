.. _installation:

Installing methylartist
=======================

Methylartist can be installed with pip, with conda (bioconda), or from the
GitHub repository. It requires Python 3.

Installing with pip or conda
----------------------------

Any one of the following installs methylartist and its dependencies into the
current environment:

.. code-block:: console

   pip install methylartist

.. code-block:: console

   conda install -c bioconda methylartist

Using conda/bioconda pulls in pre-built dependencies (e.g. ``pysam``), which
avoids most operating-system specific build issues.

Installation from the repository
--------------------------------

Clone the repository and install it in editable mode:

.. code-block:: console

   git clone https://github.com/adamewing/methylartist.git
   cd methylartist
   conda create -n methylartist python
   conda activate methylartist
   pip install -e .

Updating a repository install:

.. code-block:: console

   cd path/to/methylartist
   git pull
   pip install -e .

Checking the installation
-------------------------

.. code-block:: console

   methylartist -v
   methylartist -h

``-v`` prints the installed version (this documentation covers |release|) and
``-h`` lists the available subcommands.

Test data
---------

Tests and worked examples are available in the
`methylartist-tests <https://github.com/adamewing/methylartist-tests>`__
repository:

.. code-block:: console

   git clone https://github.com/adamewing/methylartist-tests.git
   cd methylartist-tests
   source run_tests.sh
