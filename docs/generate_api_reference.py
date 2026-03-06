#!/usr/bin/env python3

"""Generate API reference documentation for genetics-gym-final."""

import importlib
import os
import pathlib
import pkgutil
import re
import sys

REPOSITORY_ROOT_PATH = str(pathlib.Path(os.path.abspath(__file__)).parent.parent)

sys.path.insert(0, REPOSITORY_ROOT_PATH)

DOCS_DIRECTORY = os.path.join(REPOSITORY_ROOT_PATH, "docs")

# Packages to document (relative to project root).
ROOT_PACKAGES = ["data_preprocessing", "utils", "resources"]

EXCLUDE_PACKAGES = ["__pycache__"]


def module_doc_path(module):
    """Get the path for a module's documentation file."""
    return os.path.join(
        DOCS_DIRECTORY,
        "api_reference",
        re.sub(
            r"\.py$", ".rst", os.path.relpath(module.__file__, REPOSITORY_ROOT_PATH)
        ),
    )


def package_doc_path(package):
    """Get the path for a package's documentation file."""
    return os.path.join(
        DOCS_DIRECTORY,
        "api_reference",
        os.path.relpath(package.__path__[0], REPOSITORY_ROOT_PATH),
        "index.rst",
    )


def write_file(path, contents):
    """Write a file after ensuring that the target directory exists."""
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as out:
        out.write(contents)


def format_title(title):
    """Format title for reST with matching underline."""
    underline = "=" * len(title)
    return f"{title}\n{underline}"


MODULE_DOC_TEMPLATE = """{title}

{module_doc}

.. automodulesummary:: {module_name}

.. automodule:: {module_name}
"""

CLI_ARGPARSE_TEMPLATE = """
Command-line Arguments
----------------------

.. argparse::
    :module: {module_name}
    :func: get_parser
    :prog: {prog_name}
"""


def write_module_doc(module_name):
    """Write API reference documentation file for a module."""
    module = importlib.import_module(module_name)

    doc = MODULE_DOC_TEMPLATE.format(
        module_name=module_name,
        title=format_title(module_name),
        module_doc=module.__doc__ or "",
    )

    if hasattr(module, "get_parser"):
        prog_name = module_name.rsplit(".", 1)[-1] + ".py"
        doc += CLI_ARGPARSE_TEMPLATE.format(
            module_name=module_name,
            prog_name=prog_name,
        )

    doc_path = module_doc_path(module)
    write_file(doc_path, doc)


PACKAGE_DOC_TEMPLATE = """{title}

{package_doc}

.. toctree::
    :maxdepth: 2

    {module_links}
"""


def write_package_doc(package_name):
    """Write API reference documentation file for a package."""
    package = importlib.import_module(package_name)

    module_links = []

    for module in pkgutil.iter_modules(package.__path__):
        if module.name in EXCLUDE_PACKAGES:
            continue

        full_module_name = f"{package_name}.{module.name}"
        if module.ispkg:
            write_package_doc(full_module_name)
            module_links.append(f"{module.name} <{module.name}/index>")
        else:
            write_module_doc(full_module_name)
            module_links.append(f"{module.name} <{module.name}>")

    doc = PACKAGE_DOC_TEMPLATE.format(
        title=format_title(package_name),
        package_doc=package.__doc__ or "",
        module_links="\n    ".join(module_links),
    )

    doc_path = package_doc_path(package)
    write_file(doc_path, doc)


if __name__ == "__main__":
    # Generate docs for each root package.
    package_links = []
    for pkg in ROOT_PACKAGES:
        write_package_doc(pkg)
        package_links.append(f"{pkg} <{pkg}/index>")

    # Write top-level API reference index.
    root_doc = PACKAGE_DOC_TEMPLATE.format(
        title=format_title("API Reference"),
        package_doc="",
        module_links="\n    ".join(package_links),
    )

    write_file(os.path.join(DOCS_DIRECTORY, "api_reference", "index.rst"), root_doc)
