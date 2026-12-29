#!/usr/bin/env bash
# Detached regression build: does not modify the application's build directory.
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd -- "$here/../.." && pwd)"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
cd "$work"
FC="${FC:-gfortran}"
read -r -a flags <<< "${FFLAGS:--O0 -g -fdefault-real-8 -fcheck=all -ffpe-trap=invalid,zero,overflow}"
read -r -a libs <<< "${LIBS:--llapack -lblas}"
"$FC" "${flags[@]}" -c \
 "$repo/lib/m_ensmean.F90" "$repo/lib/m_ensvar.F90" "$repo/lib/m_multa.F90" \
 "$repo/lib/m_random2.F90" "$repo/lib/m_randrot.F90" "$repo/lib/m_mean_preserving_rotation.F90" \
 "$repo/lib/mod_anafunc.F90" "$repo/lib/m_analysis.F90" "$repo/lib/analysis2_EnOI.F90" \
 "$repo/test/m_preexact.F90" "$repo/test/m_wtime.F90" "$repo/test/m_enkf.F90"
"$FC" "${flags[@]}" -o regression "$here/regression.F90" ./*.o "${libs[@]}"
./regression

# Common A,D,Y interface and iterative smoother kernels/drivers.
"$FC" "${flags[@]}" -c \
 "$repo/lib/m_analysis_status.F90" "$repo/lib/m_observation_stats.F90" "$repo/lib/m_scaling.F90" \
 "$repo/lib/m_costfunction.F90" "$repo/lib/m_ies_steplength.F90" "$repo/lib/m_ies.F90" "$repo/lib/m_assimilation.F90"
"$FC" "${flags[@]}" -o smoother "$here/smoother.F90" ./*.o "${libs[@]}"
./smoother
