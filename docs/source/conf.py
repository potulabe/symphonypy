# Configuration file for the Sphinx documentation builder.

import ast
from pathlib import Path
import sys

ROOT_DIR = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT_DIR))

try:
    from symphonypy import __version__
except ImportError:
    _init_tree = ast.parse((ROOT_DIR / "symphonypy" / "__init__.py").read_text())
    __version__ = next(
        ast.literal_eval(node.value)
        for node in _init_tree.body
        if isinstance(node, ast.Assign)
        and any(isinstance(t, ast.Name) and t.id == "__version__" for t in node.targets)
    )

# -- Project information

project = "Symphonypy"
copyright = "2023, Petrova, Isaev"
authors = "Petrova, Isaev"

release = __version__
version = __version__

# -- General configuration ------------------------------------------------

needs_sphinx = "2.0"

extensions = [
    "sphinx.ext.duration",
    "sphinx.ext.doctest",
    "sphinx.ext.autodoc",
    "sphinx.ext.autosummary",
    "sphinx.ext.intersphinx",
    "nbsphinx",
]

intersphinx_mapping = {
    "python": ("https://docs.python.org/3/", None),
    "sphinx": ("https://www.sphinx-doc.org/en/master/", None),
}
intersphinx_disabled_domains = ["std"]

templates_path = ["_templates"]

# -- Options for HTML output

html_theme = "sphinx_rtd_theme"

# -- Retrieve notebooks ------------------------------------------------

from urllib.request import urlretrieve

notebooks_url = "https://github.com/potulabe/symphonypy/raw/main/notebooks/"
notebooks = [
    "Symphonypy_precomputed.ipynb",
    "Symphonypy_simple_tutorial.ipynb",
    "Symphonypy_without_harmony_tutorial.ipynb",
]
for nb in notebooks:
    try:
        urlretrieve(notebooks_url + nb, nb)
    except:
        pass
