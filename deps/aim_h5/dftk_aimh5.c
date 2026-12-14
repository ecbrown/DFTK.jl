/*
 * dftk_aimh5.c — Canonical 14-Group AIM HDF5 (aimh5 1.0.0, libver V110) Exporter
 *
 * Pure ISO C17 (zero VLAs) with process-wide recursive pthread_mutex_t lock and
 * explicit H5Pset_libver_bounds(..., H5F_LIBVER_V110, H5F_LIBVER_V110).
 *
 * SPDX-License-Identifier: MIT
 */

#ifndef _POSIX_C_SOURCE
#  define _POSIX_C_SOURCE 200809L
#endif

#include <hdf5.h>
#include <math.h>
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#if defined(_WIN32)
#  define DFTK_AIM_API __declspec(dllexport)
#elif defined(__GNUC__) || defined(__clang__)
#  define DFTK_AIM_API __attribute__((visibility("default")))
#else
#  define DFTK_AIM_API
#endif

/* -------------------------------------------------------------------------
 * Process-Wide Recursive HDF5 I/O Mutex
 * ------------------------------------------------------------------------- */

static pthread_once_t g_dftk_h5_mu_once = PTHREAD_ONCE_INIT;
static pthread_mutex_t g_dftk_h5_mu;

static void dftk_init_h5_mutex(void)
{
    pthread_mutexattr_t attr;
    pthread_mutexattr_init(&attr);
    pthread_mutexattr_settype(&attr, PTHREAD_MUTEX_RECURSIVE);
    pthread_mutex_init(&g_dftk_h5_mu, &attr);
    pthread_mutexattr_destroy(&attr);
}

DFTK_AIM_API void dftk_aimh5_io_lock(void)
{
    (void)pthread_once(&g_dftk_h5_mu_once, dftk_init_h5_mutex);
    (void)pthread_mutex_lock(&g_dftk_h5_mu);
}

DFTK_AIM_API void dftk_aimh5_io_unlock(void)
{
    (void)pthread_once(&g_dftk_h5_mu_once, dftk_init_h5_mutex);
    (void)pthread_mutex_unlock(&g_dftk_h5_mu);
}

/* -------------------------------------------------------------------------
 * Payload Struct (Matched to src/aim/AimHdf5.jl)
 * ------------------------------------------------------------------------- */

typedef struct dftk_aimh5_payload {
    const char *title;
    const char *keywords;
    const char *model;
    const char *representation;
    const char *mode;
    const char *xc_name;
    const char *dftk_version;
    const char *density_kind;
    const char *density_provenance;
    const char *wfx_source_tag;

    int32_t is_all_electron;
    int32_t is_spinor;
    int32_t n_atoms;
    const double *atomic_numbers;
    const double *nuclear_charges;
    const double *core_charges;
    const double *coordinates_bohr;
    const int32_t *species_index;
    const char *const *nuclear_names;

    const int32_t *pbc;
    int32_t periodicity_dim;
    const double *lattice_vectors_bohr;
    const double *reciprocal_vectors_inv_bohr;
    double cell_volume_bohr3;

    double net_charge;
    double n_electrons;
    double n_valence_electrons;
    double n_core_electrons;
    int32_t n_alpha_electrons;
    int32_t n_beta_electrons;
    int32_t multiplicity;
    double energy_hartree;
    double fermi_energy_hartree;
    double ecut_hartree;

    const double *grid_spacing_bohr;
    const int32_t *grid_shape;
    double volume_element_bohr3;
    const double *origin_bohr;
    double integrated_electrons;
    double charge_valence;
    double charge_ae;
    const double *density_grid_c;
    const double *spin_density_grid_c;
    const double *dipole_au;
    const double *magnetic_moment_au;

    int32_t n_kpoints;
    int32_t n_bands;
    int32_t n_spin;
    const double *kpoints_frac;
    const double *kpoints_cart_inv_bohr;
    const double *kpoint_weights;
    const double *occupations_c;
    const double *energies_hartree_c;

    int32_t n_species;
    const char *const *species_symbols;
    const char *const *species_setup_names;
    const int32_t *species_atomic_numbers;
    const double *species_valence_charges;
    const double *species_core_electrons;
    const double *species_rcut_bohr;
    const int32_t *species_is_nlcc;
    const int32_t *species_is_ae;

    int32_t n_edf;
    const int32_t *edf_atom0;
    const double *edf_exponents;
    const double *edf_coefficients;

    const uint8_t *raw_wfx_text;
    size_t raw_wfx_len;
} dftk_aimh5_payload;

/* -------------------------------------------------------------------------
 * HDF5 Helpers (H5F_LIBVER_V110 Bounds & Creation-Order Tracking)
 * ------------------------------------------------------------------------- */

static hid_t make_fapl(int for_write)
{
    hid_t fapl = H5Pcreate(H5P_FILE_ACCESS);
    if (fapl < 0) return -1;
    (void)H5Pset_fclose_degree(fapl, H5F_CLOSE_STRONG);
    if (for_write) {
#ifdef H5F_LIBVER_V110
        if (H5Pset_libver_bounds(fapl, H5F_LIBVER_V110, H5F_LIBVER_V110) < 0) {
            H5Pclose(fapl);
            return -1;
        }
#else
        if (H5Pset_libver_bounds(fapl, H5F_LIBVER_LATEST, H5F_LIBVER_LATEST) < 0) {
            H5Pclose(fapl);
            return -1;
        }
#endif
    }
    return fapl;
}

static hid_t make_fcpl(void)
{
    hid_t fcpl = H5Pcreate(H5P_FILE_CREATE);
    if (fcpl < 0) return -1;
    (void)H5Pset_link_creation_order(fcpl, H5P_CRT_ORDER_TRACKED | H5P_CRT_ORDER_INDEXED);
    (void)H5Pset_attr_creation_order(fcpl, H5P_CRT_ORDER_TRACKED | H5P_CRT_ORDER_INDEXED);
    return fcpl;
}

static hid_t make_gcpl(void)
{
    hid_t gcpl = H5Pcreate(H5P_GROUP_CREATE);
    if (gcpl < 0) return -1;
    (void)H5Pset_link_creation_order(gcpl, H5P_CRT_ORDER_TRACKED | H5P_CRT_ORDER_INDEXED);
    (void)H5Pset_attr_creation_order(gcpl, H5P_CRT_ORDER_TRACKED | H5P_CRT_ORDER_INDEXED);
    return gcpl;
}

static hid_t h5_group_create(hid_t loc, const char *name)
{
    hid_t gcpl = make_gcpl();
    hid_t g = (gcpl >= 0) ? H5Gcreate2(loc, name, H5P_DEFAULT, gcpl, H5P_DEFAULT)
                          : H5Gcreate2(loc, name, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    if (gcpl >= 0) H5Pclose(gcpl);
    return g;
}

static hid_t h5_ensure_group(hid_t loc, const char *name)
{
    if (H5Lexists(loc, name, H5P_DEFAULT) > 0) {
        return H5Gopen2(loc, name, H5P_DEFAULT);
    }
    return h5_group_create(loc, name);
}

static void h5_delete_if_exists(hid_t loc, const char *name)
{
    if (H5Lexists(loc, name, H5P_DEFAULT) > 0) {
        (void)H5Ldelete(loc, name, H5P_DEFAULT);
    }
}

static int h5_put_str_attr(hid_t loc, const char *name, const char *val)
{
    const char *s = val ? val : "";
    size_t len = strlen(s) + 1u;
    hid_t tid = H5Tcopy(H5T_C_S1);
    hid_t sid = H5Screate(H5S_SCALAR);
    if (tid < 0 || sid < 0) {
        if (tid >= 0) H5Tclose(tid);
        if (sid >= 0) H5Sclose(sid);
        return 0;
    }
    herr_t st = H5Tset_size(tid, len);
    if (st >= 0) st = H5Tset_strpad(tid, H5T_STR_NULLTERM);
    if (st >= 0 && H5Aexists(loc, name) > 0) (void)H5Adelete(loc, name);
    hid_t aid = (st >= 0) ? H5Acreate2(loc, name, tid, sid, H5P_DEFAULT, H5P_DEFAULT) : -1;
    if (aid >= 0) {
        st = H5Awrite(aid, tid, s);
        H5Aclose(aid);
    } else {
        st = -1;
    }
    H5Sclose(sid);
    H5Tclose(tid);
    return st >= 0;
}

static int h5_put_i32_attr(hid_t loc, const char *name, int32_t val)
{
    if (H5Aexists(loc, name) > 0) (void)H5Adelete(loc, name);
    hid_t sid = H5Screate(H5S_SCALAR);
    if (sid < 0) return 0;
    hid_t aid = H5Acreate2(loc, name, H5T_STD_I32LE, sid, H5P_DEFAULT, H5P_DEFAULT);
    herr_t st = (aid >= 0) ? H5Awrite(aid, H5T_NATIVE_INT32, &val) : -1;
    if (aid >= 0) H5Aclose(aid);
    H5Sclose(sid);
    return aid >= 0 && st >= 0;
}

static int h5_put_i32_scalar(hid_t loc, const char *name, int32_t val)
{
    h5_delete_if_exists(loc, name);
    hid_t sid = H5Screate(H5S_SCALAR);
    if (sid < 0) return 0;
    hid_t did = H5Dcreate2(loc, name, H5T_STD_I32LE, sid, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    herr_t st = (did >= 0) ? H5Dwrite(did, H5T_NATIVE_INT32, H5S_ALL, H5S_ALL, H5P_DEFAULT, &val) : -1;
    if (did >= 0) H5Dclose(did);
    H5Sclose(sid);
    return did >= 0 && st >= 0;
}

static int h5_put_i64_scalar(hid_t loc, const char *name, int64_t val)
{
    h5_delete_if_exists(loc, name);
    hid_t sid = H5Screate(H5S_SCALAR);
    if (sid < 0) return 0;
    hid_t did = H5Dcreate2(loc, name, H5T_STD_I64LE, sid, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    herr_t st = (did >= 0) ? H5Dwrite(did, H5T_NATIVE_INT64, H5S_ALL, H5S_ALL, H5P_DEFAULT, &val) : -1;
    if (did >= 0) H5Dclose(did);
    H5Sclose(sid);
    return did >= 0 && st >= 0;
}

static int h5_put_f64_scalar(hid_t loc, const char *name, double val)
{
    h5_delete_if_exists(loc, name);
    hid_t sid = H5Screate(H5S_SCALAR);
    if (sid < 0) return 0;
    hid_t did = H5Dcreate2(loc, name, H5T_IEEE_F64LE, sid, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    herr_t st = (did >= 0) ? H5Dwrite(did, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, &val) : -1;
    if (did >= 0) H5Dclose(did);
    H5Sclose(sid);
    return did >= 0 && st >= 0;
}

static int h5_put_str_scalar(hid_t loc, const char *name, const char *val)
{
    h5_delete_if_exists(loc, name);
    const char *s = val ? val : "";
    size_t len = strlen(s) + 1u;
    hid_t tid = H5Tcopy(H5T_C_S1);
    hid_t sid = H5Screate(H5S_SCALAR);
    if (tid < 0 || sid < 0) {
        if (tid >= 0) H5Tclose(tid);
        if (sid >= 0) H5Sclose(sid);
        return 0;
    }
    herr_t st = H5Tset_size(tid, len);
    if (st >= 0) st = H5Tset_strpad(tid, H5T_STR_NULLTERM);
    hid_t did = (st >= 0) ? H5Dcreate2(loc, name, tid, sid, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT) : -1;
    if (did >= 0) {
        st = H5Dwrite(did, tid, H5S_ALL, H5S_ALL, H5P_DEFAULT, s);
        H5Dclose(did);
    } else {
        st = -1;
    }
    H5Sclose(sid);
    H5Tclose(tid);
    return st >= 0;
}

static int h5_put_i32_arr(hid_t loc, const char *name, int rank, const hsize_t *dims, const int32_t *buf)
{
    h5_delete_if_exists(loc, name);
    hid_t sid = H5Screate_simple(rank, dims, NULL);
    if (sid < 0) return 0;
    hid_t did = H5Dcreate2(loc, name, H5T_STD_I32LE, sid, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    herr_t st = (did >= 0) ? H5Dwrite(did, H5T_NATIVE_INT32, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf) : -1;
    if (did >= 0) H5Dclose(did);
    H5Sclose(sid);
    return did >= 0 && st >= 0;
}

static int h5_put_u8_arr(hid_t loc, const char *name, int rank, const hsize_t *dims, const uint8_t *buf)
{
    h5_delete_if_exists(loc, name);
    hid_t sid = H5Screate_simple(rank, dims, NULL);
    if (sid < 0) return 0;
    hid_t did = H5Dcreate2(loc, name, H5T_STD_U8LE, sid, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    herr_t st = (did >= 0) ? H5Dwrite(did, H5T_NATIVE_UINT8, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf) : -1;
    if (did >= 0) H5Dclose(did);
    H5Sclose(sid);
    return did >= 0 && st >= 0;
}

static int h5_put_f64_arr(hid_t loc, const char *name, int rank, const hsize_t *dims, const double *buf)
{
    h5_delete_if_exists(loc, name);
    hid_t sid = H5Screate_simple(rank, dims, NULL);
    if (sid < 0) return 0;
    hid_t did = H5Dcreate2(loc, name, H5T_IEEE_F64LE, sid, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    herr_t st = (did >= 0) ? H5Dwrite(did, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf) : -1;
    if (did >= 0) H5Dclose(did);
    H5Sclose(sid);
    return did >= 0 && st >= 0;
}

static int h5_put_str_arr(hid_t loc, const char *name, int32_t count, const char *const *strs, size_t min_stride)
{
    if (count <= 0 || !strs) return 1;
    size_t max_len = min_stride > 0 ? min_stride : 16u;
    for (int32_t i = 0; i < count; ++i) {
        size_t l = strs[i] ? strlen(strs[i]) + 1u : 1u;
        if (l > max_len) max_len = l;
    }
    char *flat = (char *)calloc((size_t)count, max_len);
    if (!flat) return 0;
    for (int32_t i = 0; i < count; ++i) {
        if (strs[i]) {
            (void)snprintf(flat + (size_t)i * max_len, max_len, "%s", strs[i]);
        }
    }
    h5_delete_if_exists(loc, name);
    hid_t tid = H5Tcopy(H5T_C_S1);
    hsize_t d1[1] = {(hsize_t)count};
    hid_t sid = H5Screate_simple(1, d1, NULL);
    herr_t st = -1;
    if (tid >= 0 && sid >= 0) {
        st = H5Tset_size(tid, max_len);
        if (st >= 0) st = H5Tset_strpad(tid, H5T_STR_NULLTERM);
        hid_t did = (st >= 0) ? H5Dcreate2(loc, name, tid, sid, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT) : -1;
        if (did >= 0) {
            st = H5Dwrite(did, tid, H5S_ALL, H5S_ALL, H5P_DEFAULT, flat);
            H5Dclose(did);
        } else {
            st = -1;
        }
    }
    if (sid >= 0) H5Sclose(sid);
    if (tid >= 0) H5Tclose(tid);
    free(flat);
    return st >= 0;
}

static int h5_get_str_attr(hid_t loc, const char *name, char *out, size_t cap)
{
    if (!out || cap == 0) return 0;
    out[0] = '\0';
    if (H5Aexists(loc, name) <= 0) return 0;
    hid_t aid = H5Aopen(loc, name, H5P_DEFAULT);
    if (aid < 0) return 0;
    hid_t tid = H5Aget_type(aid);
    int ok = 0;
    if (tid >= 0) {
        if (H5Tis_variable_str(tid) > 0) {
            char *v = NULL;
            hid_t mem = H5Tcopy(H5T_C_S1);
            if (mem >= 0 && H5Tset_size(mem, H5T_VARIABLE) >= 0 && H5Aread(aid, mem, &v) >= 0 && v) {
                (void)snprintf(out, cap, "%s", v);
                ok = 1;
                H5free_memory(v);
            }
            if (mem >= 0) H5Tclose(mem);
        } else {
            size_t sz = H5Tget_size(tid);
            if (sz > 0) {
                char *buf = (char *)calloc(sz + 1u, 1u);
                if (buf) {
                    if (H5Aread(aid, tid, buf) >= 0) {
                        buf[sz] = '\0';
                        (void)snprintf(out, cap, "%s", buf);
                        ok = 1;
                    }
                    free(buf);
                }
            }
        }
        H5Tclose(tid);
    }
    H5Aclose(aid);
    return ok;
}

/* -------------------------------------------------------------------------
 * Populate Canonical 14 Groups on a Molecule Root Group (or File Root)
 * ------------------------------------------------------------------------- */

static int write_mol_root(hid_t mol_root, const dftk_aimh5_payload *p)
{
    static const char *const group_names[14] = {
        "geometry",
        "system",
        "basis",
        "orbitals",
        "rdm",
        "fields",
        "multicomponent",
        "integrals",
        "approx_density",
        "aim",
        "metadata",
        "trajectory",
        "response",
        "wfx_passthrough"
    };

    int ok = h5_put_i32_attr(mol_root, "index_base", 0) &&
             h5_put_str_attr(mol_root, "format", "aimh5") &&
             h5_put_str_attr(mol_root, "format_name", "AIM HDF5") &&
             h5_put_str_attr(mol_root, "format_version", "1.0.0") &&
             h5_put_str_attr(mol_root, "units", "hartree_atomic_units") &&
             h5_put_str_attr(mol_root, "source_format", "AIM-WFX-3.0") &&
             h5_put_str_attr(mol_root, "producer", "DFTK.jl") &&
             h5_put_str_attr(mol_root, "hdf5_libver", "v110") &&
             h5_put_str_attr(mol_root, "title", p->title ? p->title : "DFTK.jl AIM Wavefunction");

    hid_t g[14];
    for (int i = 0; i < 14; ++i) g[i] = -1;
    for (int i = 0; ok && i < 14; ++i) {
        h5_delete_if_exists(mol_root, group_names[i]);
        g[i] = h5_group_create(mol_root, group_names[i]);
        if (g[i] < 0) ok = 0;
    }

    /* 1. /geometry */
    if (ok) {
        hid_t gg = g[0];
        hsize_t da[1] = {(hsize_t)p->n_atoms};
        hsize_t dc[2] = {(hsize_t)p->n_atoms, 3};
        hsize_t d3[1] = {3};
        hsize_t d33[2] = {3, 3};
        ok = h5_put_i32_scalar(gg, "n_atoms", p->n_atoms) &&
             h5_put_f64_arr(gg, "atomic_numbers", 1, da, p->atomic_numbers) &&
             h5_put_f64_arr(gg, "nuclear_charges", 1, da, p->nuclear_charges) &&
             h5_put_f64_arr(gg, "core_charges", 1, da, p->core_charges) &&
             h5_put_f64_arr(gg, "coordinates_bohr", 2, dc, p->coordinates_bohr) &&
             h5_put_i32_arr(gg, "species_index", 1, da, p->species_index) &&
             h5_put_str_arr(gg, "nuclear_names", p->n_atoms, p->nuclear_names, 16u) &&
             h5_put_i32_arr(gg, "pbc", 1, d3, p->pbc) &&
             h5_put_i32_scalar(gg, "periodicity_dim", p->periodicity_dim) &&
             h5_put_f64_arr(gg, "lattice_vectors_bohr", 2, d33, p->lattice_vectors_bohr) &&
             h5_put_f64_arr(gg, "reciprocal_vectors_inv_bohr", 2, d33, p->reciprocal_vectors_inv_bohr) &&
             h5_put_f64_scalar(gg, "cell_volume_bohr3", p->cell_volume_bohr3);
    }

    /* 2. /system */
    if (ok) {
        hid_t gs = g[1];
        ok = h5_put_str_scalar(gs, "title", p->title) &&
             h5_put_str_scalar(gs, "keywords", p->keywords) &&
             h5_put_str_scalar(gs, "model", p->model) &&
             h5_put_str_scalar(gs, "representation", p->representation) &&
             h5_put_str_scalar(gs, "density_provenance", p->density_provenance) &&
             h5_put_str_scalar(gs, "xc_functional", p->xc_name) &&
             h5_put_f64_scalar(gs, "net_charge", p->net_charge) &&
             h5_put_f64_scalar(gs, "n_electrons", p->n_electrons) &&
             h5_put_f64_scalar(gs, "n_valence_electrons", p->n_valence_electrons) &&
             h5_put_f64_scalar(gs, "n_core_electrons", p->n_core_electrons) &&
             h5_put_i32_scalar(gs, "n_alpha_electrons", p->n_alpha_electrons) &&
             h5_put_i32_scalar(gs, "n_beta_electrons", p->n_beta_electrons) &&
             h5_put_i32_scalar(gs, "multiplicity", p->multiplicity) &&
             h5_put_f64_scalar(gs, "energy_hartree", p->energy_hartree) &&
             h5_put_f64_scalar(gs, "fermi_energy_hartree", p->fermi_energy_hartree) &&
             h5_put_f64_scalar(gs, "ecut_hartree", p->ecut_hartree) &&
             h5_put_i32_scalar(gs, "is_four_component", 0) &&
             h5_put_i32_scalar(gs, "is_spinor", p->is_spinor ? 1 : 0) &&
             h5_put_i32_scalar(gs, "is_spin_free", p->is_spinor ? 0 : 1) &&
             h5_put_i32_scalar(gs, "is_all_electron", p->is_all_electron ? 1 : 0) &&
             h5_put_str_scalar(gs, "aim_extended_wfx_version", p->wfx_source_tag) &&
             h5_put_i32_scalar(gs, "pair_density_unavailable", 1) &&
             h5_put_i32_scalar(gs, "no_exchange", 0) &&
             h5_put_i32_scalar(gs, "xc_tier", 3);
    }

    /* 3. /basis */
    if (ok) {
        hid_t gb = g[2];
        hsize_t d3[1] = {3};
        hsize_t d33[2] = {3, 3};
        int64_t np_global = (int64_t)p->grid_shape[0] * (int64_t)p->grid_shape[1] * (int64_t)p->grid_shape[2];
        ok = h5_put_str_scalar(gb, "representation", p->representation) &&
             h5_put_str_scalar(gb, "basis_kind", p->mode) &&
             h5_put_f64_scalar(gb, "ecut_hartree", p->ecut_hartree);
        if (ok) {
            hid_t grs = h5_group_create(gb, "electronic_real_space");
            if (grs < 0) {
                ok = 0;
            } else {
                ok = h5_put_i32_scalar(grs, "dim", 3) &&
                     h5_put_i32_scalar(grs, "periodic_dim", p->periodicity_dim) &&
                     h5_put_i32_arr(grs, "pbc", 1, d3, p->pbc) &&
                     h5_put_i32_arr(grs, "grid_shape", 1, d3, p->grid_shape) &&
                     h5_put_i64_scalar(grs, "n_points", np_global) &&
                     h5_put_f64_arr(grs, "spacing_bohr", 1, d3, p->grid_spacing_bohr) &&
                     h5_put_f64_scalar(grs, "volume_element", p->volume_element_bohr3) &&
                     h5_put_f64_arr(grs, "origin_bohr", 1, d3, p->origin_bohr) &&
                     h5_put_f64_arr(grs, "lattice_vectors_bohr", 2, d33, p->lattice_vectors_bohr);
                H5Gclose(grs);
            }
        }
        if (ok && p->n_kpoints > 0 && p->kpoints_cart_inv_bohr && p->kpoint_weights) {
            hsize_t dk[2] = {(hsize_t)p->n_kpoints, 3};
            hsize_t dw[1] = {(hsize_t)p->n_kpoints};
            ok = h5_put_f64_arr(gb, "kpoints_cart_inv_bohr", 2, dk, p->kpoints_cart_inv_bohr) &&
                 h5_put_f64_arr(gb, "kpoint_weights", 1, dw, p->kpoint_weights);
        }
        if (ok && p->n_species > 0) {
            hid_t gsp = h5_group_create(gb, "pseudopotentials");
            if (gsp < 0) {
                ok = 0;
            } else {
                hsize_t dsp[1] = {(hsize_t)p->n_species};
                ok = h5_put_i32_scalar(gsp, "n_species", p->n_species) &&
                     h5_put_str_arr(gsp, "species_symbols", p->n_species, p->species_symbols, 16u) &&
                     h5_put_str_arr(gsp, "setup_names", p->n_species, p->species_setup_names, 32u) &&
                     h5_put_i32_arr(gsp, "atomic_numbers", 1, dsp, p->species_atomic_numbers) &&
                     h5_put_f64_arr(gsp, "valence_charges", 1, dsp, p->species_valence_charges) &&
                     h5_put_f64_arr(gsp, "core_electrons", 1, dsp, p->species_core_electrons) &&
                     h5_put_f64_arr(gsp, "rcut_bohr", 1, dsp, p->species_rcut_bohr) &&
                     h5_put_i32_arr(gsp, "has_nlcc", 1, dsp, p->species_is_nlcc) &&
                     h5_put_i32_arr(gsp, "is_all_electron", 1, dsp, p->species_is_ae);
                H5Gclose(gsp);
            }
        }
        if (ok && p->n_edf > 0 && p->edf_atom0 && p->edf_exponents && p->edf_coefficients) {
            hid_t gedf = h5_group_create(gb, "edf");
            if (gedf < 0) {
                ok = 0;
            } else {
                hid_t gu = h5_group_create(gedf, "unrolled_primitives");
                if (gu < 0) {
                    ok = 0;
                } else {
                    int32_t *zeros = (int32_t *)calloc((size_t)p->n_edf, sizeof(int32_t));
                    if (!zeros) {
                        ok = 0;
                    } else {
                        hsize_t de[1] = {(hsize_t)p->n_edf};
                        ok = h5_put_i32_scalar(gu, "n_primitives", p->n_edf) &&
                             h5_put_i32_arr(gu, "center_index", 1, de, p->edf_atom0) &&
                             h5_put_i32_arr(gu, "lx", 1, de, zeros) &&
                             h5_put_i32_arr(gu, "ly", 1, de, zeros) &&
                             h5_put_i32_arr(gu, "lz", 1, de, zeros) &&
                             h5_put_f64_arr(gu, "exponents", 1, de, p->edf_exponents) &&
                             h5_put_f64_arr(gu, "coefficients", 1, de, p->edf_coefficients);
                        free(zeros);
                    }
                    H5Gclose(gu);
                }
                H5Gclose(gedf);
            }
        }
    }

    /* 4. /orbitals */
    if (ok) {
        hid_t go = g[3];
        ok = h5_put_i32_scalar(go, "mo_count", p->n_bands) &&
             h5_put_i32_scalar(go, "n_kpoints", p->n_kpoints) &&
             h5_put_i32_scalar(go, "spin_channels", p->n_spin);
        if (ok && p->n_kpoints > 0 && p->kpoint_weights) {
            hsize_t dw[1] = {(hsize_t)p->n_kpoints};
            ok = h5_put_f64_arr(go, "kweights", 1, dw, p->kpoint_weights);
        }
        if (ok && p->n_bands > 0 && p->n_kpoints > 0 && p->n_spin > 0 &&
            p->occupations_c && p->energies_hartree_c) {
            hsize_t d3o[3] = {(hsize_t)p->n_spin, (hsize_t)p->n_kpoints, (hsize_t)p->n_bands};
            ok = h5_put_f64_arr(go, "occupations", 3, d3o, p->occupations_c) &&
                 h5_put_f64_arr(go, "energies_hartree", 3, d3o, p->energies_hartree_c);
        }
    }

    /* 5. /rdm */
    if (ok) {
        ok = h5_put_i32_scalar(g[4], "pair_density_unavailable", 1) &&
             h5_put_i32_scalar(g[4], "rdm_available", 0);
    }

    /* 6. /fields */
    if (ok) {
        hid_t gf = g[5];
        double zero3[3] = {0.0, 0.0, 0.0};
        hsize_t d3[1] = {3};
        hsize_t dgrid[3] = {
            (hsize_t)p->grid_shape[0],
            (hsize_t)p->grid_shape[1],
            (hsize_t)p->grid_shape[2]
        };
        hsize_t dflat[1] = {
            (hsize_t)p->grid_shape[0] * (hsize_t)p->grid_shape[1] * (hsize_t)p->grid_shape[2]
        };
        ok = h5_put_i32_scalar(gf, "has_ext_field_frame", 0) &&
             h5_put_f64_arr(gf, "ext_efield_au", 1, d3, zero3) &&
             h5_put_f64_arr(gf, "ext_bfield_au", 1, d3, zero3) &&
             h5_put_f64_arr(gf, "dipole_au", 1, d3, p->dipole_au) &&
             h5_put_f64_arr(gf, "magnetic_moment_au", 1, d3, p->magnetic_moment_au) &&
             h5_put_str_scalar(gf, "field_kind", p->density_kind) &&
             h5_put_i32_scalar(gf, "is_all_electron_density", p->is_all_electron ? 1 : 0) &&
             h5_put_f64_scalar(gf, "charge_valence", p->charge_valence) &&
             h5_put_f64_scalar(gf, "charge_ae", p->charge_ae) &&
             h5_put_f64_scalar(gf, "integrated_electrons", p->integrated_electrons) &&
             h5_put_i32_arr(gf, "fft_dims", 1, d3, p->grid_shape) &&
             h5_put_str_scalar(gf, "grid_order", "c_nx_ny_nz") &&
             h5_put_f64_arr(gf, "density_grid", 3, dgrid, p->density_grid_c) &&
             h5_put_f64_arr(gf, "real_space_density_au", 1, dflat, p->density_grid_c);
        if (ok && p->spin_density_grid_c) {
            ok = h5_put_f64_arr(gf, "spin_density_grid", 3, dgrid, p->spin_density_grid_c);
        }
    }

    /* 7. /multicomponent */
    if (ok) {
        ok = h5_put_i32_scalar(g[6], "n_species", 0);
    }

    /* 8. /integrals */
    if (ok) {
        ok = h5_put_i32_scalar(g[7], "has_integrals", 0);
    }

    /* 9. /approx_density */
    if (ok) {
        ok = h5_put_i32_attr(g[8], "present", 0);
    }

    /* 10. /aim */
    if (ok) {
        ok = h5_put_str_scalar(g[9], "status", "pending") &&
             h5_put_i32_scalar(g[9], "has_topology", 0) &&
             h5_put_i32_scalar(g[9], "has_basins", 0) &&
             h5_put_i32_scalar(g[9], "has_iqa", 0);
    }

    /* 11. /metadata */
    if (ok) {
        ok = h5_put_str_scalar(g[10], "producer", "DFTK.jl") &&
             h5_put_str_scalar(g[10], "dftk_version", p->dftk_version) &&
             h5_put_str_scalar(g[10], "dftk_mode", p->mode) &&
             h5_put_str_scalar(g[10], "format_version", "1.0.0") &&
             h5_put_str_scalar(g[10], "wfx_source_tag", p->wfx_source_tag) &&
             h5_put_str_scalar(g[10], "molecule_title", p->title) &&
             h5_put_str_scalar(g[10], "density_provenance", p->density_provenance);
    }

    /* 12. /trajectory */
    if (ok) {
        ok = h5_put_i32_scalar(g[11], "n_frames", 0);
    }

    /* 13. /response */
    if (ok) {
        ok = h5_put_i32_scalar(g[12], "has_response", 0);
    }

    /* 14. /wfx_passthrough */
    if (ok && p->raw_wfx_text && p->raw_wfx_len > 0) {
        hsize_t dwfx[1] = {(hsize_t)p->raw_wfx_len};
        ok = h5_put_u8_arr(g[13], "raw_wfx_text", 1, dwfx, p->raw_wfx_text);
    }

    for (int i = 13; i >= 0; --i) {
        if (g[i] >= 0) H5Gclose(g[i]);
    }
    return ok;
}

/* -------------------------------------------------------------------------
 * Public C17 Entry Points
 * ------------------------------------------------------------------------- */

DFTK_AIM_API int32_t dftk_aimh5_write_file(
    const char *h5_path,
    const char *mol_id_opt,
    const dftk_aimh5_payload *p)
{
    if (!h5_path || !*h5_path || !p || p->n_atoms < 1 || !p->grid_shape || !p->density_grid_c) {
        return -1;
    }
    if (p->grid_shape[0] < 1 || p->grid_shape[1] < 1 || p->grid_shape[2] < 1) {
        return -1;
    }

    dftk_aimh5_io_lock();
    int32_t rc = 0;

    if (!mol_id_opt || !*mol_id_opt) {
        char tmp_path[2048];
        if (snprintf(tmp_path, sizeof(tmp_path), "%s.tmp.%d", h5_path, (int)getpid()) >= (int)sizeof(tmp_path)) {
            dftk_aimh5_io_unlock();
            return -2;
        }
        hid_t fcpl = make_fcpl();
        hid_t fapl = make_fapl(1);
        hid_t fid = (fcpl >= 0 && fapl >= 0) ? H5Fcreate(tmp_path, H5F_ACC_TRUNC, fcpl, fapl) : -1;
        if (fcpl >= 0) H5Pclose(fcpl);
        if (fapl >= 0) H5Pclose(fapl);
        if (fid < 0) {
            dftk_aimh5_io_unlock();
            return -3;
        }
        int ok = h5_put_str_attr(fid, "container_kind", "single_molecule") &&
                 write_mol_root(fid, p);
        H5Fclose(fid);
        if (!ok || rename(tmp_path, h5_path) != 0) {
            (void)remove(tmp_path);
            rc = -4;
        }
    } else {
        htri_t is_h5 = (access(h5_path, F_OK) == 0) ? H5Fis_hdf5(h5_path) : 0;
        hid_t fid = -1;
        if (is_h5 > 0) {
            hid_t fapl = make_fapl(1);
            fid = (fapl >= 0) ? H5Fopen(h5_path, H5F_ACC_RDWR, fapl) : -1;
            if (fapl >= 0) H5Pclose(fapl);
        } else {
            hid_t fcpl = make_fcpl();
            hid_t fapl = make_fapl(1);
            fid = (fcpl >= 0 && fapl >= 0) ? H5Fcreate(h5_path, H5F_ACC_TRUNC, fcpl, fapl) : -1;
            if (fcpl >= 0) H5Pclose(fcpl);
            if (fapl >= 0) H5Pclose(fapl);
            if (fid >= 0) {
                int init_ok = h5_put_i32_attr(fid, "index_base", 0) &&
                              h5_put_str_attr(fid, "format", "aimh5") &&
                              h5_put_str_attr(fid, "format_name", "AIM HDF5") &&
                              h5_put_str_attr(fid, "format_version", "1.0.0") &&
                              h5_put_str_attr(fid, "container_kind", "project") &&
                              h5_put_str_attr(fid, "units", "hartree_atomic_units") &&
                              h5_put_str_attr(fid, "producer", "DFTK.jl") &&
                              h5_put_str_attr(fid, "hdf5_libver", "v110");
                if (!init_ok) rc = -5;
            }
        }
        if (fid < 0) {
            dftk_aimh5_io_unlock();
            return -3;
        }
        if (rc == 0) {
            hid_t gm = h5_ensure_group(fid, "molecules");
            hid_t gp = h5_ensure_group(fid, "project");
            if (gm < 0 || gp < 0) {
                rc = -4;
            } else {
                h5_delete_if_exists(gm, mol_id_opt);
                hid_t mid_g = h5_group_create(gm, mol_id_opt);
                if (mid_g < 0 || !write_mol_root(mid_g, p)) {
                    rc = -4;
                }
                if (mid_g >= 0) H5Gclose(mid_g);
                if (rc == 0) {
                    (void)h5_put_str_attr(gp, "active_molecule", mol_id_opt);
                }
            }
            if (gp >= 0) H5Gclose(gp);
            if (gm >= 0) H5Gclose(gm);
        }
        H5Fclose(fid);
    }

    dftk_aimh5_io_unlock();
    return rc;
}

DFTK_AIM_API int32_t dftk_aimh5_verify_file(const char *h5_path, const char *mol_id_opt)
{
    static const char *const group_names[14] = {
        "geometry", "system", "basis", "orbitals", "rdm", "fields", "multicomponent",
        "integrals", "approx_density", "aim", "metadata", "trajectory", "response", "wfx_passthrough"
    };
    if (!h5_path || !*h5_path) return -1;

    dftk_aimh5_io_lock();
    hid_t fapl = make_fapl(0);
    hid_t fid = (fapl >= 0) ? H5Fopen(h5_path, H5F_ACC_RDONLY, fapl) : -1;
    if (fapl >= 0) H5Pclose(fapl);
    if (fid < 0) {
        dftk_aimh5_io_unlock();
        return -2;
    }

    hid_t fapl_q = H5Fget_access_plist(fid);
    H5F_libver_t lo = H5F_LIBVER_EARLIEST, hi = H5F_LIBVER_LATEST;
    int ok = (fapl_q >= 0 && H5Pget_libver_bounds(fapl_q, &lo, &hi) >= 0);
    if (fapl_q >= 0) H5Pclose(fapl_q);
#ifdef H5F_LIBVER_V110
    if (ok && (lo != H5F_LIBVER_V110 || hi != H5F_LIBVER_V110)) {
        char lv_attr[32] = {0};
        if (!h5_get_str_attr(fid, "hdf5_libver", lv_attr, sizeof(lv_attr)) ||
            strcmp(lv_attr, "v110") != 0) {
            ok = 0;
        }
    }
#endif

    hid_t root = fid;
    int close_root = 0;
    if (ok && mol_id_opt && *mol_id_opt) {
        hid_t gm = H5Gopen2(fid, "molecules", H5P_DEFAULT);
        if (gm < 0) {
            ok = 0;
        } else {
            root = H5Gopen2(gm, mol_id_opt, H5P_DEFAULT);
            H5Gclose(gm);
            if (root < 0) ok = 0;
            else close_root = 1;
        }
    }

    char fmt[64] = {0}, fver[64] = {0};
    if (ok) {
        ok = h5_get_str_attr(root, "format", fmt, sizeof(fmt)) &&
             strcmp(fmt, "aimh5") == 0 &&
             h5_get_str_attr(root, "format_version", fver, sizeof(fver)) &&
             strcmp(fver, "1.0.0") == 0;
    }
    for (int i = 0; ok && i < 14; ++i) {
        if (H5Lexists(root, group_names[i], H5P_DEFAULT) <= 0) {
            ok = 0;
        }
    }

    if (close_root && root >= 0) H5Gclose(root);
    H5Fclose(fid);
    dftk_aimh5_io_unlock();
    return ok ? 0 : -3;
}
