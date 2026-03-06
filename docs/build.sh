#!/bin/sh

DOCS_DIR=$(dirname "$0")
cd "${DOCS_DIR}"

rm -rf api_reference
./generate_api_reference.py

# Symlink project markdown files into docs/ for Sphinx to discover.
ln -sf ../README.md README.md
ln -sf ../CONTRIBUTING.md CONTRIBUTING.md
ln -sf ../score_methods.md score_methods.md

rm -rf html
python3 -m sphinx -W -b html . html

# Clean up symlinks.
rm -f README.md CONTRIBUTING.md score_methods.md
