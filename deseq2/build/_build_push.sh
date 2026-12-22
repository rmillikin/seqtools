# Build and push the Docker images.
#
# Dockerfile     minimal image: DESeq2 only, built from scratch. Dockerfile.v3 builds on a pinned
#                digest of it, so rebuilding this does not change v3.
# Dockerfile.v3  the image in use: every script in src/, including decoupler.R. :latest points here.

# Minimal base image (rarely needed)
# docker build -t stewartlab/deseq2:base . > docker_build.log 2>&1
# docker push stewartlab/deseq2:base

# Full image
docker build -f Dockerfile.v3 -t stewartlab/deseq2:v3 . > docker_build.log 2>&1
docker tag stewartlab/deseq2:v3 stewartlab/deseq2:latest
docker push stewartlab/deseq2:v3
docker push stewartlab/deseq2:latest
