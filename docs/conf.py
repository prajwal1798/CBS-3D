# ================================
# CBS3D DOCUMENTATION: SPHINX CONFIGURATION
# BUILD:   pip install -r docs/requirements.txt
#          sphinx-build -b html docs docs/_build/html
# ================================
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent

# SOURCE-REFERENCE PAGES ARE WRITTEN FROM THE C++ HEADERS ON EVERY BUILD
subprocess.run([sys.executable, str(HERE / '_ext' / 'gen_api.py'),
                str(ROOT / 'include' / 'cbs'), str(ROOT / 'src'), str(HERE / 'api')], check=True)

project = 'CBS3D'
author = 'P. Bharadwaj and the CBS3D developers'
copyright = '2026, Zienkiewicz Institute for Modelling, Data and AI, Swansea University'
release = '1.0.0'
version = '1.0'

extensions = [
    'myst_parser',
    'sphinx_design',
    'sphinx_copybutton',
    'sphinx.ext.mathjax',
]

myst_enable_extensions = ['dollarmath', 'amsmath', 'colon_fence', 'deflist', 'attrs_inline', 'attrs_block']
myst_heading_anchors = 3
source_suffix = {'.md': 'markdown'}
exclude_patterns = ['_build', '_ext', 'README.md']
html_static_path = ['_static']
html_css_files = ['cbs3d.css']
html_title = 'CBS3D'
html_favicon = '_static/favicon.ico'
html_last_updated_fmt = '%d %B %Y'
copybutton_prompt_text = r'^\$ '
copybutton_prompt_is_regexp = True
numfig = True
# MATHJAX 3 IS SHIPPED WITH THE DOCUMENTATION, SO EQUATIONS ALSO RENDER OFFLINE
mathjax_path = 'mathjax/tex-mml-chtml.js'
math_number_all = False

html_theme = 'pydata_sphinx_theme'
html_theme_options = {
    'logo': {
        'image_light': '_static/cbs3d-logo-light.svg',
        'image_dark': '_static/cbs3d-logo-dark.svg',
        'alt_text': 'CBS3D',
    },
    'header_links_before_dropdown': 8,
    'navbar_align': 'left',
    'navbar_end': ['theme-switcher', 'navbar-icon-links'],
    'icon_links': [
        {'name': 'Source code', 'url': 'https://github.com/prajwal1798/CBS-3D',
         'icon': 'fa-brands fa-github', 'type': 'fontawesome'},
    ],
    'show_toc_level': 2,
    'navigation_depth': 3,
    'show_prev_next': True,
    'footer_start': ['copyright'],
    'footer_end': ['last-updated'],
    'secondary_sidebar_items': ['page-toc'],
    'pygments_light_style': 'friendly',
    'pygments_dark_style': 'github-dark',
}
html_context = {'default_mode': 'light'}
html_sidebars = {'index': [], 'citing': []}
