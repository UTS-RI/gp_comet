# GP-COMET (ICRA 2023): event-based pattern tracking with GP motion compensation. CPU only.
#
# Build (from the repository root):
#   docker build -t gp_comet:demo .
# Default demo: the bundled poster_6dof sample with the 5 bundled seeds and config.yaml as shipped, except that the
# tracks end after 0.3 s (see docker/run_demo.sh)
#   docker run --rm gp_comet:demo
# Fig. 5 protocol on The Event-Camera Dataset (see docker/fetch_data.sh; takes hours):
#   docker run --rm -v <data>:/data:ro -v <out>:/out -e OUT_DIR=/out gp_comet:demo \
#       bash /opt/docker/run_benchmark.sh shapes_6dof ours
#
# Installed builds: /opt/gp_comet (this checkout), /opt/gp_comet_paper (commit 8ecc8c5 of 21/03/2023, the last one
# before the "lumped matrix" preprocessing of 29/05/2023) and /opt/gp_comet_fast (8ecc8c5 with docker/speedup.patch).
# The evaluation with the protocol of Fig. 5 used /opt/gp_comet_fast; the default demo uses /opt/gp_comet.
FROM ubuntu:20.04

ENV DEBIAN_FRONTEND=noninteractive
RUN apt-get update && apt-get install -y --no-install-recommends \
      build-essential cmake git ca-certificates curl \
      libeigen3-dev libboost-all-dev libceres-dev libyaml-cpp-dev libopencv-dev \
      libpng-dev libgflags-dev libgoogle-glog-dev libgl1-mesa-dev libglew-dev libegl1-mesa-dev \
      python3-pip python3-numpy python3-opencv unzip \
    && rm -rf /var/lib/apt/lists/*
RUN pip3 install --no-cache-dir rosbags==0.9.15

# Pangolin v0.6 (commit dd801d2): se2_frontend.h includes cilantro's visualizer, which only exists if Pangolin is found
RUN git clone --depth 1 -b v0.6 https://github.com/stevenlovegrove/Pangolin.git /tmp/pangolin \
    && cmake -S /tmp/pangolin -B /tmp/pangolin/build -DCMAKE_BUILD_TYPE=Release \
         -DBUILD_EXAMPLES=OFF -DBUILD_TOOLS=OFF -DBUILD_PANGOLIN_PYTHON=OFF \
    && make -C /tmp/pangolin/build -j2 install && ldconfig && rm -rf /tmp/pangolin

# Upstream's default is -march=native (much faster, but the image then only runs on CPUs like the build host's);
# use --build-arg NATIVE=OFF for a portable image
ARG NATIVE=ON

# The version used for the evaluation: the last commit before the preprocessing step was added
ARG PAPER_COMMIT=8ecc8c5a46285d42561c8280d76d5b2b3bb4b5d0
RUN git clone https://github.com/UTS-RI/gp_comet.git /opt/gp_comet_paper \
    && git -C /opt/gp_comet_paper checkout -q ${PAPER_COMMIT} \
    && cmake -S /opt/gp_comet_paper -B /opt/gp_comet_paper/build \
         -DENABLE_NATIVE_BUILD_OPTIMIZATIONS=${NATIVE} \
    && make -C /opt/gp_comet_paper/build -j2 gp_comet

# The same version with docker/speedup.patch (it does not apply to the current main): same cost and gradient of the
# SE(2) step up to rounding, computed in one pass with a band Cholesky decomposition (see docker/check_cost.sh and
# docker/check_speedup.sh)
COPY docker/speedup.patch /opt/speedup.patch
RUN cp -r /opt/gp_comet_paper /opt/gp_comet_fast && rm -rf /opt/gp_comet_fast/build \
    && git -C /opt/gp_comet_fast apply -C1 /opt/speedup.patch \
    && cmake -S /opt/gp_comet_fast -B /opt/gp_comet_fast/build -DENABLE_NATIVE_BUILD_OPTIMIZATIONS=${NATIVE} \
    && make -C /opt/gp_comet_fast/build -j2 gp_comet

# This checkout
COPY . /opt/gp_comet
RUN cmake -S /opt/gp_comet -B /opt/gp_comet/build -DENABLE_NATIVE_BUILD_OPTIMIZATIONS=${NATIVE} \
    && make -C /opt/gp_comet/build -j2 gp_comet \
    && unzip -oq /opt/gp_comet/data/sample_data.zip -d /opt/gp_comet/data

# HASTE [46], the baseline of Fig. 5, with its Eigen submodule; OpenCV 4 instead of 3.2, glog without its CMake config
RUN git clone https://github.com/ialzugaray/haste.git /opt/haste \
    && git -C /opt/haste checkout -q 955c80a \
    && git init -q /opt/haste/thirdparty/eigen \
    && git -C /opt/haste/thirdparty/eigen fetch -q --depth 1 https://gitlab.com/libeigen/eigen.git \
         12471fcb5d59f969c60a9b78727624dc91e5c04e \
    && git -C /opt/haste/thirdparty/eigen checkout -q FETCH_HEAD \
    && sed -i -e 's/OpenCV 3.2 REQUIRED/OpenCV REQUIRED/' -e '/find_package(glog/d' /opt/haste/CMakeLists.txt \
    && cmake -S /opt/haste -B /opt/haste/build -DCMAKE_BUILD_TYPE=Release -DGUI=false \
    && make -C /opt/haste/build -j2

COPY docker /opt/docker
RUN useradd -m demo
USER demo
WORKDIR /home/demo
ENV OMP_NUM_THREADS=1
CMD ["bash", "/opt/docker/run_demo.sh"]
