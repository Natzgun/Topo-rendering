# Evaluation image for the test set (docs/ejecucion-en-la-nube.md). Build from the repository root:
#   podman build -f tools/cloud/Dockerfile -t reeb-eval .
#
# It reproduces the laptop that produced the development results: Fedora 44, the system VTK 9.5.2
# and TTK 1.4.0 built from the upstream tag (commit 5dece5c1c4e28896c9883d295f422c1d79b03134) with
# OpenMP. Only the CPU tool viewer_eval is built; the OpenGL viewer is not needed, and neither is a
# No GPU: the analysis fields (gauss1) is generated on the laptop and uploaded with the data.
FROM registry.fedoraproject.org/fedora:44

RUN dnf -y install gcc-c++ cmake ninja-build git make pkgconf-pkg-config boost-devel eigen3-devel \
        CGAL-devel zlib-devel openssl-devel vtk-devel curl bzip2 which && dnf clean all

# The version that produced the results. dnf installs the newest vtk of the release: if it is not
# 9.5.2 the control run (docs/ejecucion-en-la-nube.md) will show it, and the version is printed here.
RUN rpm -q vtk-devel

ARG TTK_COMMIT=5dece5c1c4e28896c9883d295f422c1d79b03134
RUN git clone https://github.com/topology-tool-kit/ttk.git /src/ttk \
    && git -C /src/ttk checkout ${TTK_COMMIT} \
    && cmake -S /src/ttk -B /src/ttk/build -G Ninja -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=/opt/ttk \
        -DTTK_BUILD_PARAVIEW_PLUGINS=OFF -DTTK_BUILD_STANDALONE_APPS=OFF -DTTK_BUILD_VTK_PYTHON_MODULE=OFF \
        -DTTK_BUILD_DOCUMENTATION=OFF -DTTK_ENABLE_OPENMP=ON -DTTK_ENABLE_KAMIKAZE=ON \
        -DTTK_ENABLE_CPU_OPTIMIZATION=OFF \
    && cmake --build /src/ttk/build --target install \
    && rm -rf /src/ttk/build

# Python for the runner and the reports: the pinned versions of tools/research/environment.yml, no torch.
RUN curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj -C /usr/local bin/micromamba
COPY tools/cloud/environment-cloud.yml /tmp/environment-cloud.yml
RUN micromamba create -y -p /opt/env -f /tmp/environment-cloud.yml && micromamba clean -ay

WORKDIR /app
RUN dnf -y install glm-devel && dnf clean all

COPY . /app
RUN cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release -DTOPOLOGY_BUILD_VIEWER=OFF \
        -DCMAKE_PREFIX_PATH=/opt/ttk -DCMAKE_PROJECT_INCLUDE_BEFORE=/app/tools/cloud/prefer-eigen-config.cmake -DTOPOLOGY_TTK_BUILD_ID=1.4.0 \
    && cmake --build build --target viewer_eval viewer_trees_tests \
    && ./build/viewer_trees_tests

ENV PATH=/opt/env/bin:$PATH
# Data goes in /data (dataset/ and derived/ as staged by tools/research/stage_data.py), results in /results.
VOLUME ["/data", "/results"]
CMD ["bash"]
