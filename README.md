# FLOW36xSPINODAL
Spin-off of FLOW36 for Spindoal decomposition

## Main changes with respect to FLOW36DUAL 
- New initial condition with random noise (for spindoal decomposition)
- initialize_particle.f90 removed (problems with the new version of openMPI and mpich).
- mpi_get_adreess issue (openMPI and now also MPICH) applied by default (see last lines of compile.sh before compilation)
- Fixed issue with MPI_FILE_READ_ALL in Leonardo

If you use this code, please cite the following work: 

```bibtex
@article{roccon2025,
title = {FLOW36: A spectral solver for phase-field based multiphase turbulence simulations on heterogeneous computing architectures},
journal = {Computer Physics Communications},
volume = {313},
pages = {109640},
year = {2025},
issn = {0010-4655},
author = {Roccon, A. and Soligo, G. and Soldati, A.},
}
```


## Main Developers:
A. Roccon (https://github.com/aroccon)
G. Soligo (https://github.com/giovannisoligo) \

