# Configuration file for the Sphinx documentation builder.
#
# For the full list of built-in configuration values, see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

# -- Project information -----------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#project-information

project = 'methylartist'
copyright = '2022, Cheetham, Kindlova & Ewing'
author = 'Seth W Cheetham, Michaela Kindlova, Adam D Ewing'

# Keep in sync with __version__ in the methylartist script
release = '1.6.0'
version = '1.6'

# -- General configuration ---------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#general-configuration

extensions = []

templates_path = ['_templates']
exclude_patterns = ['_build', 'Thumbs.db', '.DS_Store']

pygments_style = 'friendly'

# -- Options for HTML output -------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#options-for-html-output

html_theme = 'sphinx_rtd_theme'
html_theme_options = {
    'navigation_depth': 3,
    'collapse_navigation': False,
    'sticky_navigation': True,
    'style_nav_header_background': '#1f4e6e',
}
html_static_path = ['_static']
html_css_files = ['custom.css']
html_title = f'methylartist {release} documentation'
html_show_sourcelink = False
