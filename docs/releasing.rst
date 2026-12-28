Release Steps
==================================================

Updating Documentation
--------------------------------------------------

The documentation is built by the ``Docs`` GitHub Actions workflow
(``.github/workflows/docs.yml``). Every pull request builds the documentation,
including all of the figures, and uploads the result as a workflow artifact.
Every push to ``master`` additionally publishes the result to GitHub Pages.

Figures are regenerated on every build and are not committed to the repository.

To build the documentation locally::

    sudo apt install doxygen
    pip install ./wrappers/pyrichdem
    pip install -r docs/requirements.txt
    make -C docs html

The output is placed in ``docs/.build/html``.


Updating the Version
--------------------------------------------------

The version is defined only in `include/richdem/common/version.hpp`. CMake and the
Python package read it from there. Describe the release in `CHANGELOG.md`.
