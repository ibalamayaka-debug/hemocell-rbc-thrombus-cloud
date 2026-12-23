#!/usr/bin/env bash
set -euo pipefail

rm -rf /opt/hemocell
git clone --depth 1 https://github.com/UvaCsl/HemoCell.git /opt/hemocell
cd /opt/hemocell

# Download exact compatible Palabos and apply HemoCell's official patches
chmod +x setup.sh patch/patchPLB.sh
./setup.sh

# Replace -march=native with portable -march=x86-64-v2 so binaries never SIGILL across heterogeneous cloud CPUs
sed -i 's/-march=native/-march=x86-64-v2/g' /opt/hemocell/CMakeLists.txt

# Add our custom micro_blood_3d example slot into examples/CMakeLists.txt later in app layer;
# here build the core HemoCell + Palabos static library once and cache it!
mkdir -p /opt/hemocell/build /opt/hemocell/bin
cd /opt/hemocell/build

cmake -GNinja \
  -DCMAKE_BUILD_TYPE=Release \
  -DBUILD_TESTING=OFF \
  -DHDF5_PREFER_PARALLEL=ON \
  /opt/hemocell

# Compile core libhemocell.a (includes patched Palabos + IBM + RBC/PLT/WBC mechanics + HDF5 IO)
ninja -j6 hemocell

echo "HemoCell + Palabos base library built cleanly!"
ls -lh /opt/hemocell/build/libhemocell*.a
