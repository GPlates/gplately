# Configuration file for the Sphinx documentation builder.
#
# For the full list of built-in configuration values, see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

# -- Project information -----------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#project-information

import sys

from sphinx.errors import PycodeError
from sphinx.pycode import ModuleAnalyzer

import gplately

version = gplately.__version__
release = ".".join(version.split(".")[:3])  # major.minor.micro

project = "gplately"
copyright = "2023-2026, The University of Sydney"
author = "EarthByte Group"

# -- General configuration ---------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#general-configuration

extensions = [
    "sphinx.ext.autodoc",
    "sphinx.ext.viewcode",
    "sphinx.ext.napoleon",
    "sphinx.ext.autosummary",
    "sphinx.ext.intersphinx",
]

intersphinx_mapping = {
    "python": ("https://docs.python.org/3", None),
}

templates_path = ["_templates"]
exclude_patterns = []


# -- Options for HTML output -------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#options-for-html-output

html_theme = "sphinx_rtd_theme"
html_static_path = ["_static"]
html_favicon = "favicon.ico"

autosummary_generate = True

# the following autodoc_default_options is here because a bug of autosummary
# some links in the autosummary tables are not clickable without these autodoc_default_options settings
# this is a workaround for a autosummary bug. If the bug is fixed, the autodoc_default_options can be removed.
autodoc_default_options = {
    "members": True,
    "undoc-members": True,
    "private-members": False,
    "show-inheritance": True,
}


def autodoc_skip_member(app, what, name, obj, skip, options):
    """
    app     - the Sphinx application object
    what    - the type of the parent: 'module', 'class', 'exception', 'function', 'method', 'attribute'
    name    - the name of the member (e.g. 'generate', '__init__')
    obj     - the member object itself
    skip    - bool: whether Sphinx's default logic decided to skip it
    options - the options given to the directive (autodoc_default_options etc.)

    Return True to skip (exclude) the member, False to include it,
    or None to let Sphinx's default behavior stand.
    """
    if name in {
        "CURRENT_LATITUDES_KEY",
        "CURRENT_LONGITUDES_KEY",
    }:
        return True
    return None


def reexported_constant_docstring(app, what, name, obj, options, lines):
    """Document a constant gplately re-exports (gplately.AGE_DEPTH_MODELS, say) with the ``#:``
    comment above it in the module that defines it.

    autodoc looks for that comment only in the module the name is documented in (gplately's
    __init__.py, which just imports it), and otherwise shows the docstring of the constant's
    type: a tuple's, or a dict's.
    """
    if what != "data" or not name.startswith("gplately."):
        return
    attribute = name.rpartition(".")[2]
    for module_name, module in list(sys.modules.items()):
        if (
            not module_name.startswith("gplately.")
            or getattr(module, attribute, None) is not obj
        ):
            continue
        try:
            comment = (
                ModuleAnalyzer.for_module(module_name)
                .find_attr_docs()
                .get(("", attribute))
            )
        except PycodeError:
            continue
        if comment:
            lines[:] = list(comment)
            return


def setup(app):
    app.connect("autodoc-skip-member", autodoc_skip_member)
    app.connect("autodoc-process-docstring", reexported_constant_docstring)
