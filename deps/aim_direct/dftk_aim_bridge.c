/*
 * dftk_aim_bridge.c — Optional direct libaim 0.0.1 ISO C17 bridge for DFTK.jl
 *
 * Evaluates DFTK 3D uniform real-space density grids using tricubic B-spline
 * interpolation with periodic wrap-around along periodic axes and a smooth C2
 * exponential tail along non-periodic axes.
 *
 * SPDX-License-Identifier: MIT
 */

#include "dftk_aim_bridge.h"
#include "amalgamation/aim.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

typedef struct dftk_aim_grid_ctx {
    int32_t nx;
    int32_t ny;
    int32_t nz;
    int32_t pbc[3];
    double origin[3];
    double inv_lat[9];
    double cell_norms[3];
    const double *rho_grid;
} dftk_aim_grid_ctx;

static int invert_3x3(const double m[9], double inv_out[9])
{
    double c00 = m[4] * m[8] - m[5] * m[7];
    double c01 = m[5] * m[6] - m[3] * m[8];
    double c02 = m[3] * m[7] - m[4] * m[6];
    double det = m[0] * c00 + m[1] * c01 + m[2] * c02;
    if (!isfinite(det) || fabs(det) < 1e-18) {
        return 0;
    }
    double id = 1.0 / det;
    inv_out[0] = c00 * id;
    inv_out[1] = (m[2] * m[7] - m[1] * m[8]) * id;
    inv_out[2] = (m[1] * m[5] - m[2] * m[4]) * id;
    inv_out[3] = c01 * id;
    inv_out[4] = (m[0] * m[8] - m[2] * m[6]) * id;
    inv_out[5] = (m[2] * m[3] - m[0] * m[5]) * id;
    inv_out[6] = c02 * id;
    inv_out[7] = (m[1] * m[6] - m[0] * m[7]) * id;
    inv_out[8] = (m[0] * m[4] - m[1] * m[3]) * id;
    return 1;
}

static void bspline_weights(double t, double w[4], double dw[4], double d2w[4])
{
    double omt = 1.0 - t;
    double t2 = t * t;
    double omt2 = omt * omt;

    w[0] = (omt2 * omt) / 6.0;
    w[1] = (3.0 * t2 * t - 6.0 * t2 + 4.0) / 6.0;
    w[2] = (-3.0 * t2 * t + 3.0 * t2 + 3.0 * t + 1.0) / 6.0;
    w[3] = (t2 * t) / 6.0;

    dw[0] = -0.5 * omt2;
    dw[1] = 1.5 * t2 - 2.0 * t;
    dw[2] = -1.5 * t2 + t + 0.5;
    dw[3] = 0.5 * t2;

    d2w[0] = omt;
    d2w[1] = 3.0 * t - 2.0;
    d2w[2] = -3.0 * t + 1.0;
    d2w[3] = t;
}

static int32_t wrap_or_clamp_idx(int32_t idx, int32_t n, int32_t periodic)
{
    if (n <= 1) return 0;
    if (periodic) {
        int32_t r = idx % n;
        return (r < 0) ? (r + n) : r;
    }
    if (idx < 0) return 0;
    if (idx >= n) return n - 1;
    return idx;
}

static double sample_grid(const dftk_aim_grid_ctx *g, int32_t ix, int32_t iy, int32_t iz)
{
    int32_t cx = wrap_or_clamp_idx(ix, g->nx, g->pbc[0]);
    int32_t cy = wrap_or_clamp_idx(iy, g->ny, g->pbc[1]);
    int32_t cz = wrap_or_clamp_idx(iz, g->nz, g->pbc[2]);
    size_t idx = ((size_t)cx * (size_t)g->ny + (size_t)cy) * (size_t)g->nz + (size_t)cz;
    double v = g->rho_grid[idx];
    return (v > 0.0 && isfinite(v)) ? v : 0.0;
}

static void eval_bspline_grid(
    const dftk_aim_grid_ctx *g,
    const double u[3],
    int32_t deriv_order,
    double *rho_out,
    double grad_u[3],
    double hess_u[9])
{
    int32_t n[3] = {g->nx, g->ny, g->nz};
    int32_t i0[3];
    double w[3][4], dw[3][4], d2w[3][4];

    for (int d = 0; d < 3; ++d) {
        double uc = u[d];
        if (g->pbc[d]) {
            double fn = (double)n[d];
            uc = uc - fn * floor(uc / fn);
        } else {
            if (uc < 0.0) uc = 0.0;
            if (uc > (double)(n[d] - 1)) uc = (double)(n[d] - 1);
        }
        int32_t idx = (int32_t)floor(uc);
        if (!g->pbc[d] && idx >= n[d] - 1 && n[d] >= 2) idx = n[d] - 2;
        if (idx < 0) idx = 0;
        i0[d] = idx;
        double t = uc - (double)idx;
        bspline_weights(t, w[d], dw[d], d2w[d]);
    }

    double val = 0.0;
    double gu[3] = {0.0, 0.0, 0.0};
    double hu[3][3] = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};

    for (int a = 0; a < 4; ++a) {
        int32_t ix = i0[0] + a - 1;
        double wx = w[0][a], dwx = dw[0][a], d2wx = d2w[0][a];
        for (int b = 0; b < 4; ++b) {
            int32_t iy = i0[1] + b - 1;
            double wy = w[1][b], dwy = dw[1][b], d2wy = d2w[1][b];
            double wxy = wx * wy;
            for (int c = 0; c < 4; ++c) {
                int32_t iz = i0[2] + c - 1;
                double wz = w[2][c], dwz = dw[2][c], d2wz = d2w[2][c];
                double f = sample_grid(g, ix, iy, iz);
                val += f * wxy * wz;
                if (deriv_order >= 1) {
                    gu[0] += f * dwx * wy * wz;
                    gu[1] += f * wx * dwy * wz;
                    gu[2] += f * wxy * dwz;
                }
                if (deriv_order >= 2) {
                    hu[0][0] += f * d2wx * wy * wz;
                    hu[1][1] += f * wx * d2wy * wz;
                    hu[2][2] += f * wxy * d2wz;
                    hu[0][1] += f * dwx * dwy * wz;
                    hu[0][2] += f * dwx * wy * dwz;
                    hu[1][2] += f * wx * dwy * dwz;
                }
            }
        }
    }

    *rho_out = (val > 1e-300) ? val : 1e-300;
    if (deriv_order >= 1 && grad_u) {
        grad_u[0] = gu[0];
        grad_u[1] = gu[1];
        grad_u[2] = gu[2];
    }
    if (deriv_order >= 2 && hess_u) {
        hu[1][0] = hu[0][1];
        hu[2][0] = hu[0][2];
        hu[2][1] = hu[1][2];
        for (int p = 0; p < 3; ++p) {
            for (int q = 0; q < 3; ++q) {
                hess_u[3 * p + q] = hu[p][q];
            }
        }
    }
}

static int32_t dftk_density_source_cb(
    void *user,
    const double xyz[3],
    int32_t deriv_order,
    double *scratch,
    double *rho_out,
    double grad_out[3],
    double hess_out[9])
{
    (void)scratch;
    const dftk_aim_grid_ctx *g = (const dftk_aim_grid_ctx *)user;
    if (!g || !xyz || !rho_out || deriv_order < 0 || deriv_order > 2 ||
        g->nx < 2 || g->ny < 2 || g->nz < 2) {
        return AIM_ERR_ARG;
    }
    if (!isfinite(xyz[0]) || !isfinite(xyz[1]) || !isfinite(xyz[2])) {
        return AIM_ERR_RANGE;
    }

    double dx[3] = {
        xyz[0] - g->origin[0],
        xyz[1] - g->origin[1],
        xyz[2] - g->origin[2],
    };
    int32_t n[3] = {g->nx, g->ny, g->nz};
    double s_frac[3];
    double u[3];
    for (int d = 0; d < 3; ++d) {
        s_frac[d] = g->inv_lat[0 * 3 + d] * dx[0] +
                    g->inv_lat[1 * 3 + d] * dx[1] +
                    g->inv_lat[2 * 3 + d] * dx[2];
        u[d] = s_frac[d] * (double)n[d];
    }

    double umax[3] = {(double)(g->nx - 1), (double)(g->ny - 1), (double)(g->nz - 1)};
    double uc[3];
    double du[3] = {0.0, 0.0, 0.0};
    int outside = 0;
    for (int d = 0; d < 3; ++d) {
        if (!g->pbc[d]) {
            if (u[d] < 0.0) {
                uc[d] = 0.0;
                du[d] = u[d];
                outside = 1;
            } else if (u[d] > umax[d]) {
                uc[d] = umax[d];
                du[d] = u[d] - umax[d];
                outside = 1;
            } else {
                uc[d] = u[d];
            }
        } else {
            uc[d] = u[d];
        }
    }

    double rho_b = 0.0;
    double gu[3] = {0.0, 0.0, 0.0};
    double hu[9] = {0.0};
    eval_bspline_grid(g, uc, outside ? 0 : deriv_order, &rho_b, gu, hu);

    double jac[3][3];
    for (int d = 0; d < 3; ++d) {
        for (int i = 0; i < 3; ++i) {
            jac[d][i] = (double)n[d] * g->inv_lat[i * 3 + d];
        }
    }

    if (outside) {
        double dv[3];
        double d2 = 0.0;
        for (int d = 0; d < 3; ++d) {
            double h_d = g->cell_norms[d] / (double)n[d];
            dv[d] = du[d] * h_d;
            d2 += dv[d] * dv[d];
        }
        const double eps2 = 0.25;
        const double kappa = 2.0;
        double s_dist = sqrt(d2 + eps2);
        double s0 = sqrt(eps2);
        double env = exp(-kappa * (s_dist - s0));
        double rho_val = rho_b * env;
        if (rho_val < 1e-300) rho_val = 1e-300;
        *rho_out = rho_val;

        if (deriv_order >= 1 && grad_out) {
            double g_u_tail[3];
            for (int d = 0; d < 3; ++d) {
                double h_d = g->cell_norms[d] / (double)n[d];
                g_u_tail[d] = -kappa * rho_val * (dv[d] / s_dist) * h_d;
            }
            for (int i = 0; i < 3; ++i) {
                grad_out[i] = jac[0][i] * g_u_tail[0] +
                              jac[1][i] * g_u_tail[1] +
                              jac[2][i] * g_u_tail[2];
            }
        }
        if (deriv_order >= 2 && hess_out) {
            double s2 = s_dist * s_dist;
            double s3 = s2 * s_dist;
            double h_u_tail[3][3];
            for (int a = 0; a < 3; ++a) {
                double ha = g->cell_norms[a] / (double)n[a];
                for (int b = 0; b < 3; ++b) {
                    double hb = g->cell_norms[b] / (double)n[b];
                    double dab = (a == b) ? 1.0 : 0.0;
                    double term = (kappa * kappa) * (dv[a] * dv[b]) / s2 -
                                  kappa * (dab / s_dist - (dv[a] * dv[b]) / s3);
                    h_u_tail[a][b] = rho_val * term * ha * hb;
                }
            }
            for (int i = 0; i < 3; ++i) {
                for (int j = 0; j < 3; ++j) {
                    double sum = 0.0;
                    for (int a = 0; a < 3; ++a) {
                        for (int b = 0; b < 3; ++b) {
                            sum += jac[a][i] * h_u_tail[a][b] * jac[b][j];
                        }
                    }
                    hess_out[3 * i + j] = sum;
                }
            }
        }
        return AIM_OK;
    }

    *rho_out = rho_b;
    if (deriv_order >= 1 && grad_out) {
        for (int i = 0; i < 3; ++i) {
            grad_out[i] = jac[0][i] * gu[0] + jac[1][i] * gu[1] + jac[2][i] * gu[2];
        }
    }
    if (deriv_order >= 2 && hess_out) {
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                double sum = 0.0;
                for (int a = 0; a < 3; ++a) {
                    for (int b = 0; b < 3; ++b) {
                        sum += jac[a][i] * hu[3 * a + b] * jac[b][j];
                    }
                }
                hess_out[3 * i + j] = sum;
            }
        }
    }
    return AIM_OK;
}

int32_t dftk_aim_direct_enabled(void)
{
    return 1;
}

int32_t dftk_aim_direct_version(int32_t *major_out, int32_t *minor_out, int32_t *patch_out)
{
    if (major_out) *major_out = aim_version_major();
    if (minor_out) *minor_out = aim_version_minor();
    if (patch_out) *patch_out = aim_version_patch();
    return AIM_OK;
}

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
    dftk_aim_direct_summary *summary_out)
{
    if (n_atoms < 1 || !nuclear_charges || !center_xyz_bohr || !grid_shape || !pbc ||
        !lattice_row_bohr || !origin_bohr || !rho_grid ||
        grid_shape[0] < 2 || grid_shape[1] < 2 || grid_shape[2] < 2) {
        return AIM_ERR_ARG;
    }

    dftk_aim_grid_ctx gctx;
    memset(&gctx, 0, sizeof(gctx));
    gctx.nx = grid_shape[0];
    gctx.ny = grid_shape[1];
    gctx.nz = grid_shape[2];
    gctx.pbc[0] = pbc[0] ? 1 : 0;
    gctx.pbc[1] = pbc[1] ? 1 : 0;
    gctx.pbc[2] = pbc[2] ? 1 : 0;
    memcpy(gctx.origin, origin_bohr, 3u * sizeof(double));
    gctx.rho_grid = rho_grid;
    if (!invert_3x3(lattice_row_bohr, gctx.inv_lat)) {
        return AIM_ERR_UNSUPPORTED;
    }
    for (int d = 0; d < 3; ++d) {
        double ax = lattice_row_bohr[3 * d + 0];
        double ay = lattice_row_bohr[3 * d + 1];
        double az = lattice_row_bohr[3 * d + 2];
        gctx.cell_norms[d] = sqrt(ax * ax + ay * ay + az * az);
    }

    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, n_threads);
    if (!ctx) return AIM_ERR_NOMEM;

    aim_density_source src;
    memset(&src, 0, sizeof(src));
    src.eval = dftk_density_source_cb;
    src.user = &gctx;
    src.n_scratch = 0;
    src.n_centers = n_atoms;
    src.center_xyz = center_xyz_bohr;

    int32_t max_cps = 64 * n_atoms + 256;
    aim_cp *cps = (aim_cp *)calloc((size_t)max_cps, sizeof(aim_cp));
    aim_basin_flow_result *flow = (aim_basin_flow_result *)calloc((size_t)n_atoms, sizeof(aim_basin_flow_result));
    aim_atom_result *atoms = (aim_atom_result *)calloc((size_t)n_atoms, sizeof(aim_atom_result));
    if (!cps || !flow || !atoms) {
        free(cps);
        free(flow);
        free(atoms);
        aim_ctx_destroy(ctx);
        return AIM_ERR_NOMEM;
    }

    aim_cp_search_report cp_rep;
    memset(&cp_rep, 0, sizeof(cp_rep));
    int32_t rc_cp = aim_search_critical_points_source(ctx, &src, NULL, max_cps, cps, &cp_rep);

    aim_density_basins_report bas_rep;
    memset(&bas_rep, 0, sizeof(bas_rep));
    int32_t rc_bas = aim_integrate_density_basins_flow_source(
        ctx, &src, NULL, NULL, n_atoms, flow, &bas_rep);

    if (h5_path_opt && *h5_path_opt && aim_has_hdf5() && aim_is_h5_file(h5_path_opt)) {
        if (cp_rep.n_written > 0) {
            (void)aim_h5_write_topology(h5_path_opt, cp_rep.n_written, cps, &cp_rep);
        }
        if (bas_rep.n_basins > 0) {
            int32_t nb = (bas_rep.n_basins < n_atoms) ? bas_rep.n_basins : n_atoms;
            for (int32_t i = 0; i < nb; ++i) {
                int32_t aidx = (flow[i].atom_index >= 0) ? flow[i].atom_index : i;
                atoms[i].atom_index = aidx;
                atoms[i].nuclear_charge = (aidx >= 0 && aidx < n_atoms) ? nuclear_charges[aidx] : flow[i].nuclear_charge;
                atoms[i].center[0] = flow[i].attractor_xyz[0];
                atoms[i].center[1] = flow[i].attractor_xyz[1];
                atoms[i].center[2] = flow[i].attractor_xyz[2];
                atoms[i].N = flow[i].N;
                atoms[i].q = atoms[i].nuclear_charge - flow[i].N;
                atoms[i].dipole[0] = flow[i].dipole[0];
                atoms[i].dipole[1] = flow[i].dipole[1];
                atoms[i].dipole[2] = flow[i].dipole[2];
                atoms[i].volume = NAN;
                atoms[i].G = flow[i].G;
                atoms[i].K = flow[i].K;
                atoms[i].L = flow[i].L;
                atoms[i].E_virial = -flow[i].G;
                atoms[i].V_IQA = NAN;
                atoms[i].E_IQA = NAN;
                atoms[i].dV_surf = NAN;
                atoms[i].lambda_loc = NAN;
            }
            (void)aim_h5_write_basins(h5_path_opt, nb, atoms, NULL, 0);
        }
    }

    if (summary_out) {
        memset(summary_out, 0, sizeof(*summary_out));
        summary_out->status = (rc_cp == AIM_OK || rc_cp == AIM_ERR_CONVERGE) ? rc_bas : rc_cp;
        summary_out->n_cps = cp_rep.n_found;
        memcpy(summary_out->counts_nbrc, cp_rep.counts_nbrc, sizeof(summary_out->counts_nbrc));
        summary_out->euler = cp_rep.euler;
        summary_out->n_basins = bas_rep.n_basins;
        summary_out->n_unconverged = bas_rep.n_unconverged_basins;
        summary_out->sum_N = bas_rep.sum_N;
        summary_out->sum_L = bas_rep.sum_L;
        summary_out->closure_residual = bas_rep.closure_residual;
    }

    free(cps);
    free(flow);
    free(atoms);
    aim_ctx_destroy(ctx);
    return (rc_cp == AIM_OK || rc_cp == AIM_ERR_CONVERGE) ? rc_bas : rc_cp;
}
