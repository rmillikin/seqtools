# Build the docker image
# TODO: figure out versioning? could use appveyor...
docker build -t stewartlab/deseq2:latest . > docker_build.log 2>&1

# Push to dockerhub
docker push stewartlab/deseq2:latest