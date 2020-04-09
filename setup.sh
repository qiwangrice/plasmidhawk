#!/bin/sh

pip install biopython

cd mummer-4.0.0beta2
./configure
make
make install
