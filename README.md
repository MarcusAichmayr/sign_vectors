# SignVectors

## Description

SageMath package for sign vectors, oriented matroids and chirotopes

## License

Distributed under the terms of the GNU General Public License (GPL, see the
LICENSE file), either version 3 or (at your option) any later version

- http://www.gnu.org/licenses/

## Requirements

SageMath 10.0 or later, or passagemath (see below).

## Installation

### In SageMath (recommended)

Activate the environment of your Sage installation (for example with `conda activate sage`) and run:

    pip install sign-vectors

For the latest development version from GitHub, run instead:

    pip install git+https://github.com/MarcusAichmayr/sign_vectors.git

### Without SageMath

The package also runs on [passagemath](https://passagemath.org), the parts of SageMath that pip can install.
In a new virtual environment, run:

    python3 -m venv venv
    . venv/bin/activate
    pip install "sign-vectors[passagemath]"

With Python 3.13 or later, pip compiles one of passagemath's dependencies (`memory_allocator`),
which needs a C compiler and the Python header files. With Python 3.12, everything comes ready-made.

Then start `sage` and import passagemath before the package:

    from passagemath_symbolics import *
    from sign_vectors import *

### From source

Download the source from the git repository:

    git clone https://github.com/MarcusAichmayr/sign_vectors.git

Change to the root directory of the repository.
With SageMath, activate the environment of your Sage installation and run:

    make install

Without SageMath, run:

    python3 -m venv venv
    . venv/bin/activate
    pip install -v -e ".[passagemath]"

## Documentation

The documentation of this package is available on GitHub:

https://marcusaichmayr.github.io/sign_vectors/

To generate it, install the requirements (SageMath is not needed) with

    pip install -r docs/requirements.txt

and run

    make doc

or

    make doc-pdf

at the root directory of the repository.

## Testing

To test the code in this repository, run the command

    make test

at the root directory of the repository.
