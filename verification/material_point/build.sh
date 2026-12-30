#!/bin/bash
# Compile the VUMAT and the material-point drivers with Intel Fortran.
# ABQ_INC : folder of your Abaqus installation that holds vaba_param_dp.inc
#           (.../SMAUsubs/PublicInterfaces). The file is part of Abaqus and is not included here.
cd "$(dirname "$0")"; : "${ABQ_INC:?set ABQ_INC to the folder that contains vaba_param_dp.inc}"; FC=${FC:-ifort}
ln -sf "$ABQ_INC/vaba_param_dp.inc" vaba_param.inc
F="-fpp -fPIC -extend-source -DABQ_LNX86_64 -DABQ_FORTRAN -auto -pc64 -align array64byte -prec-div -prec-sqrt -fp-model precise -fimf-arch-consistency=true -mP2OPT_hpo_vec_divbyzero=F -no-fma -fp-speculation=safe -fprotect-parens -reentrancy threaded -msse3 -axcore-avx2,avx -WB"
$FC -c $F ../../code/cscm_vumat.for -o cscm.o || exit 1
$FC -O2 driver.f90 cscm.o -o drv && $FC -O2 seq.f90 cscm.o -o sq && $FC -O2 path.f90 cscm.o -o pt
