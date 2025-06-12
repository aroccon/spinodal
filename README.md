# FLOW36DUAL
Source code of FLOW36DUAL

## Main changes with respect to FLOW36DUAL 
- New initial condition with random noise (for spindoal decomposition)
- initialize_particle.f90 removed (problems with the new version of openMPI and mpich).
- mpi_get_adreess issue (openMPI and now also MPICH) applied by default (see last lines of compile.sh before compilation)

## Main Developers:
G. Soligo (https://github.com/giovannisoligo) \
A. Roccon (https://github.com/aroccon)

![](flow36_handbook/cop.jpeg)
