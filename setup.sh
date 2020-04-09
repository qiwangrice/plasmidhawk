#!/bin/sh

pip install biopython
tar -xvf mummer-4.0.0beta2.tar
cd mummer-4.0.0beta2
./configure
make
make install
