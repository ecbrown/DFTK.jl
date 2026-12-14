/*
 * dftk_aim_bridge.h — Optional direct libaim 0.0.1 C17 bridge for DFTK.jl
 *
 * SPDX-License-Identifier: MIT
 */

#ifndef DFTK_AIM_BRIDGE_H
#define DFTK_AIM_BRIDGE_H

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct dftk_aim_direct_summary {
    int32_t status;
    int32_t n_cps;
    int32_t counts_nbrc[4];
    int32_t euler;
    int32_t n_basins;
    int32_t n_unconverged;
    double  sum_N;
    double  sum_L;
    double  closure_residual;
} dftk_aim_direct_summary;

int32_t dftk_aim_direct_enabled(void);

int32_t dftk_aim_direct_version(
    int32_t *major_out,
    int32_t *minor_out,
    int32_t *patch_out);

int32_t dftk_aim_direct_analyze(
    const char *h5_path_opt,
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *center_xyz_bohr,
    const int32_t grid_shape[3],
    const int32_t pbc[3],
    const double lattice_row_bohr[9],
    const double origin_bohr[3],
    const double *rho_grid,
    int32_t n_threads,
    dftk_aim_direct_summary *summary_out);

#ifdef __cplusplus
}
#endif

#endif /* DFTK_AIM_BRIDGE_H */
