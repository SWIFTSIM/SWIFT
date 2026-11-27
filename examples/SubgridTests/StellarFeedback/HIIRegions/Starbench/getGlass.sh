#!/bin/bash
# Glass cube with n^3 particles (n = 16, 32, 64, ...). Defaults to 32.
n=${1:-32}
wget https://virgodb.cosma.dur.ac.uk/swift-webstorage/ICs/glassCube_${n}.hdf5
