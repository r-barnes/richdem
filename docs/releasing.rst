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


Updating Wheels
--------------------------------------------------

Acquire the manylinux build image with:

    docker pull quay.io/pypa/manylinux1_x86_64

Start the docker manylinux build image with:

    docker run -i -t e0e55980c200 /bin/bash

You can list running images with:

    docker ps

From within the container run the `travis/build-wheels.sh` script to generate
documentation.

From without the container run, e.g.:

    docker cp mystifying_darwin:/io/wheelhouse/richdem-0.0.9-cp27-cp27m-linux_x86_64.whl ./

Upload the wheel to PyPI with

    twine upload richdem-0.0.9-cp*


Updating Source Dist
--------------------------------------------------

To generate a source distribution, run

    python3 setup.py sdist

Upload it to PyPI with, e.g.

    twine upload dist/richdem-0.0.10.tar.gz