#!/usr/bin/env bash
set -e

echo ""
echo "Programs are in /usr/local/bin"
echo "   check-ntl"
echo "   coarse_sieve"
echo "   irred_cpu, irred_gpu"
echo "   tsfactor_cpu, tsfactor_gpu"
echo ""
echo ""
echo "This container is running:              " Ubuntu $UBUNTU
echo ""
echo "This container was made for:            " $ARCH
echo ""
echo "The current CPU has micro-architecture: " $(/app/microarch)
echo "The current CUDA environment is:        " $(/app/check_cuda)
echo ""
echo ""
echo "Before installing any additional packages, first do this once:"
echo "    sudo apt update"
echo "and then you will be able to do:"
echo "    sudo apt install <package>"
echo ""

exec "$@"
