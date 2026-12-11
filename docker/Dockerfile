# hiperlife release-5.0.0, pinned by digest (image of 2026-12-08, VTK 9.3.1 built from source)
FROM hiperlife/hiperlife:release-5.0.0@sha256:99ce1b2bff25e37a28c28f5482615120fa4eee8238e7e06dad42c2ca6be33459

ENV SRC=/home/hl-user/src
ENV CECM_SRC=${SRC}/cECM-fractures
ENV CECM_GEOM=${CECM_SRC}/embryo-geometries/
ENV CECM_BIN=/home/hl-user/bin/
ENV CECM_OUTPUT=/home/hl-user/output/

RUN mkdir -p ${SRC} && mkdir -p ${CECM_BIN}
# The sources come from the build context, the root of this repository, after `git lfs pull`:
#   docker build -f docker/Dockerfile .
COPY --chown=hl-user:hl-user . ${CECM_SRC}

# Build the project
RUN cd ${CECM_SRC} && mkdir -p build && cd build && cmake -D HL_BASE_PATH=$HOME/hl-bin  -D CMAKE_INSTALL_PREFIX=${CECM_BIN} .. && make -j8 install

# Add CECM_BIN to PATH
ENV PATH=${CECM_BIN}:${PATH}

RUN mkdir -p ${CECM_OUTPUT}
COPY docker/entrypoint.sh ${CECM_BIN}
USER root
RUN chmod +x /home/hl-user/bin/entrypoint.sh
USER hl-user
# add entrypoint to ENTRYPOINT
ENTRYPOINT ["entrypoint.sh"]


WORKDIR ${CECM_OUTPUT}
