#!/bin/bash
# Nine single C3D8R elements against the reference integration (static cases). Needs Abaqus and python with numpy.
cd "$(dirname "$0")"; ABQ=${ABAQUS:-abaqus}; PY=${PYTHON:-python3}
[ -f cscm_elem.odb ] || $ABQ job=cscm_elem user=../../code/cscm_vumat.for double=both interactive ask=no || exit 1
$ABQ python read_elem.py cscm_elem.odb > read_elem.log
for n in UT UC USTR SHEAR CYC; do $PY ../material_point/reference.py ../material_point/props30.txt cases_elements.txt ab_$n > r_$n.log 2>&1 & done; wait
for n in UT UC USTR SHEAR CYC; do tail -n 1 r_$n.log; done > ../results/abaqus_elements.log; cat ../results/abaqus_elements.log
