# Canonical 14-group AIM HDF5 (aimh5 1.0.0, .h5 / .aimh5, H5F_LIBVER_V110) exporter.

using Libdl

const AIMH5_CANONICAL_GROUPS = (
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
    "wfx_passthrough",
)

struct _C_DftkAimh5Payload
    title::Cstring
    keywords::Cstring
    model::Cstring
    representation::Cstring
    mode::Cstring
    xc_name::Cstring
    dftk_version::Cstring
    density_kind::Cstring
    density_provenance::Cstring
    wfx_source_tag::Cstring

    is_all_electron::Int32
    is_spinor::Int32
    n_atoms::Int32
    atomic_numbers::Ptr{Float64}
    nuclear_charges::Ptr{Float64}
    core_charges::Ptr{Float64}
    coordinates_bohr::Ptr{Float64}
    species_index::Ptr{Int32}
    nuclear_names::Ptr{Cstring}

    pbc::Ptr{Int32}
    periodicity_dim::Int32
    lattice_vectors_bohr::Ptr{Float64}
    reciprocal_vectors_inv_bohr::Ptr{Float64}
    cell_volume_bohr3::Float64

    net_charge::Float64
    n_electrons::Float64
    n_valence_electrons::Float64
    n_core_electrons::Float64
    n_alpha_electrons::Int32
    n_beta_electrons::Int32
    multiplicity::Int32
    energy_hartree::Float64
    fermi_energy_hartree::Float64
    ecut_hartree::Float64

    grid_spacing_bohr::Ptr{Float64}
    grid_shape::Ptr{Int32}
    volume_element_bohr3::Float64
    origin_bohr::Ptr{Float64}
    integrated_electrons::Float64
    charge_valence::Float64
    charge_ae::Float64
    density_grid_c::Ptr{Float64}
    spin_density_grid_c::Ptr{Float64}
    dipole_au::Ptr{Float64}
    magnetic_moment_au::Ptr{Float64}

    n_kpoints::Int32
    n_bands::Int32
    n_spin::Int32
    kpoints_frac::Ptr{Float64}
    kpoints_cart_inv_bohr::Ptr{Float64}
    kpoint_weights::Ptr{Float64}
    occupations_c::Ptr{Float64}
    energies_hartree_c::Ptr{Float64}

    n_species::Int32
    species_symbols::Ptr{Cstring}
    species_setup_names::Ptr{Cstring}
    species_atomic_numbers::Ptr{Int32}
    species_valence_charges::Ptr{Float64}
    species_core_electrons::Ptr{Float64}
    species_rcut_bohr::Ptr{Float64}
    species_is_nlcc::Ptr{Int32}
    species_is_ae::Ptr{Int32}

    n_edf::Int32
    edf_atom0::Ptr{Int32}
    edf_exponents::Ptr{Float64}
    edf_coefficients::Ptr{Float64}

    raw_wfx_text::Ptr{UInt8}
    raw_wfx_len::Csize_t
end

const _AIMH5_LIB_LOCK = ReentrantLock()
const _AIMH5_LIB_HANDLE = Ref{Ptr{Cvoid}}(C_NULL)
const _AIMH5_LIB_PATH = Ref{String}("")

function _aimh5_candidate_paths()
    dlext = Libdl.dlext
    root = normpath(joinpath(@__DIR__, "..", ".."))
    out = String[]
    env_p = strip(get(ENV, "DFTK_AIMH5_LIB", ""))
    !isempty(env_p) && push!(out, env_p)
    push!(out, joinpath(root, "deps", "aim_h5", "build", "libdftk_aimh5." * dlext))
    push!(out, joinpath(root, "deps", "aim_h5", "libdftk_aimh5." * dlext))
    return out
end

function _aimh5_find_compiler()
    for cc in ("gcc", "clang", "cc")
        p = Sys.which(cc)
        p !== nothing && return p
    end
    return nothing
end

"""
    build_aimh5_lib(; force::Bool=false) -> String

Compile the ISO C17 `deps/aim_h5/dftk_aimh5.c` shared library into gitignored
`deps/aim_h5/build/` against system `libhdf5` and `pthread`.
"""
function build_aimh5_lib(; force::Bool=false)::String
    root = normpath(joinpath(@__DIR__, "..", ".."))
    src = joinpath(root, "deps", "aim_h5", "dftk_aimh5.c")
    isfile(src) || throw(ErrorException("Missing C17 source $src"))
    bdir = joinpath(root, "deps", "aim_h5", "build")
    mkpath(bdir)
    out_lib = joinpath(bdir, "libdftk_aimh5." * Libdl.dlext)
    if !force && isfile(out_lib) && mtime(out_lib) >= mtime(src)
        return out_lib
    end
    cc = _aimh5_find_compiler()
    cc === nothing && throw(ErrorException("No C compiler (gcc/clang/cc) found to build libdftk_aimh5"))
    cmd = `$cc -std=c17 -O2 -Wall -Wextra -Werror -Werror=vla -shared -fPIC $src -o $out_lib -lhdf5 -lpthread -lm`
    run(cmd)
    return out_lib
end

function _ensure_aimh5_lib(; auto_build::Bool=true)::Ptr{Cvoid}
    lock(_AIMH5_LIB_LOCK) do
        if _AIMH5_LIB_HANDLE[] != C_NULL
            return _AIMH5_LIB_HANDLE[]
        end
        for cand in _aimh5_candidate_paths()
            if isfile(cand)
                h = Libdl.dlopen(cand)
                _AIMH5_LIB_HANDLE[] = h
                _AIMH5_LIB_PATH[] = cand
                return h
            end
        end
        if auto_build
            built = build_aimh5_lib()
            h = Libdl.dlopen(built)
            _AIMH5_LIB_HANDLE[] = h
            _AIMH5_LIB_PATH[] = built
            return h
        end
        return C_NULL
    end
end

"""
    has_aimh5(; auto_build::Bool=false) -> Bool

Return `true` when `libdftk_aimh5` is loaded or loadable.
"""
function has_aimh5(; auto_build::Bool=false)::Bool
    try
        return _ensure_aimh5_lib(; auto_build=auto_build) != C_NULL
    catch
        return false
    end
end

"""
    split_h5_spec(path::AbstractString; mol_id=nothing) -> (file_path::String, mol_id::Union{Nothing,String})

Parse `"path/to/file.h5#mol_id"` or explicit `mol_id` addressing.
"""
function split_h5_spec(path::AbstractString; mol_id::Union{Nothing, AbstractString}=nothing)
    raw = String(path)
    if mol_id !== nothing
        mid = String(mol_id)
        (isempty(mid) || mid == "." || mid == ".." || occursin('/', mid) || occursin('\\', mid) || occursin('#', mid)) &&
            throw(ArgumentError("Invalid AIM HDF5 molecule ID: $mid"))
        return raw, mid
    end
    idx = findlast('#', raw)
    if idx !== nothing && idx > firstindex(raw) && idx < lastindex(raw)
        prefix = raw[firstindex(raw):prevind(raw, idx)]
        suffix = raw[nextind(raw, idx):lastindex(raw)]
        plow = lowercase(prefix)
        if !occursin('/', suffix) && !occursin('\\', suffix) &&
           (endswith(plow, ".h5") || endswith(plow, ".aimh5") || isfile(prefix))
            return prefix, suffix
        end
    end
    return raw, nothing
end

function _aimh5_cstr(s::AbstractString)
    bytes = Vector{UInt8}(codeunits(String(s) * "\0"))
    ptr = Base.unsafe_convert(Cstring, pointer(bytes))
    return bytes, ptr
end

function _aimh5_cstr_array(strs::AbstractVector{<:AbstractString})
    cbytes = [Vector{UInt8}(codeunits(String(s) * "\0")) for s in strs]
    ptrs = Cstring[Base.unsafe_convert(Cstring, pointer(b)) for b in cbytes]
    return cbytes, ptrs
end

"""
    write_aimh5(path::AbstractString, scfres_or_state; mol_id=nothing, title=nothing, wfx_text=nothing) -> String

Write a DFTK SCF result or `AIMState` into a canonical 14-group `aimh5` `1.0.0` HDF5
file (`.h5` / `.aimh5`) with `H5F_LIBVER_V110` bounds and a process-wide recursive
`pthread_mutex_t` I/O lock.
"""
function write_aimh5(path::AbstractString, scfres_or_state;
                     mol_id::Union{Nothing, AbstractString}=nothing,
                     title::Union{Nothing, AbstractString}=nothing,
                     wfx_text::Union{Nothing, AbstractString}=nothing)::String
    state = scfres_or_state isa AIMState ? scfres_or_state :
            extract_aim_state(scfres_or_state; title=title)
    h5_file, mid = split_h5_spec(path; mol_id=mol_id)
    h5_abs = abspath(h5_file)
    mkpath(dirname(h5_abs))

    libh = _ensure_aimh5_lib(; auto_build=true)
    fn_write = Libdl.dlsym(libh, :dftk_aimh5_write_file)

    raw_str = wfx_text === nothing ? format_aim_wfx(state) : String(wfx_text)
    raw_bytes = Vector{UInt8}(codeunits(raw_str))

    title_b, title_p = _aimh5_cstr(state.title)
    kw_b, kw_p = _aimh5_cstr(state.keywords)
    model_b, model_p = _aimh5_cstr(state.model)
    rep_b, rep_p = _aimh5_cstr(state.representation)
    mode_b, mode_p = _aimh5_cstr(state.mode)
    xc_b, xc_p = _aimh5_cstr(state.xc_name)
    ver_b, ver_p = _aimh5_cstr(state.dftk_version)
    dk_b, dk_p = _aimh5_cstr(state.density_kind)
    prov_b, prov_p = _aimh5_cstr(state.density_provenance)
    wfx_tag_b, wfx_tag_p = _aimh5_cstr("$(AIM_WFX_VERSION)  DFTK.jl-$(state.dftk_version)")

    n_names = [string(state.atom_symbols[i], i) for i in 1:state.n_atoms]
    n_name_b, n_name_p = _aimh5_cstr_array(n_names)

    gshape = Int32[state.grid_shape[1], state.grid_shape[2], state.grid_shape[3]]
    rho_c = Array{Float64, 3}(permutedims(state.density_grid, (3, 2, 1)))
    has_spin = state.spin_density_grid !== nothing
    spin_c = has_spin ? Array{Float64, 3}(permutedims(state.spin_density_grid, (3, 2, 1))) : zeros(Float64, 0, 0, 0)

    occ_c = Array{Float64, 3}(state.occupations)
    eig_c = Array{Float64, 3}(state.energies_hartree)

    sp_syms = [r.symbol for r in state.species]
    sp_names = [r.setup_name for r in state.species]
    sp_sym_b, sp_sym_p = _aimh5_cstr_array(sp_syms)
    sp_name_b, sp_name_p = _aimh5_cstr_array(sp_names)
    sp_z = Int32[r.atomic_number for r in state.species]
    sp_zv = Float64[r.valence_charge for r in state.species]
    sp_qc = Float64[r.core_electrons for r in state.species]
    sp_rc = Float64[r.rcut_bohr for r in state.species]
    sp_nlcc = Int32[r.has_nlcc ? 1 : 0 for r in state.species]
    sp_ae = Int32[r.is_all_electron ? 1 : 0 for r in state.species]

    h5_b = Vector{UInt8}(codeunits(h5_abs * "\0"))
    mid_b = mid === nothing ? UInt8[] : Vector{UInt8}(codeunits(mid * "\0"))

    payload = _C_DftkAimh5Payload(
        title_p, kw_p, model_p, rep_p, mode_p, xc_p, ver_p, dk_p, prov_p, wfx_tag_p,
        Int32(state.is_all_electron ? 1 : 0),
        Int32(state.is_spinor ? 1 : 0),
        Int32(state.n_atoms),
        pointer(state.atomic_numbers),
        pointer(state.nuclear_charges),
        pointer(state.core_charges),
        pointer(state.coordinates_bohr),
        pointer(state.species_index),
        isempty(n_name_p) ? Ptr{Cstring}(C_NULL) : pointer(n_name_p),
        pointer(state.pbc),
        state.periodicity_dim,
        pointer(state.lattice_vectors_bohr),
        pointer(state.reciprocal_vectors_inv_bohr),
        state.cell_volume_bohr3,
        state.net_charge,
        state.n_electrons,
        state.n_valence_electrons,
        state.n_core_electrons,
        state.n_alpha_electrons,
        state.n_beta_electrons,
        state.multiplicity,
        state.energy_hartree,
        state.fermi_energy_hartree,
        state.ecut_hartree,
        pointer(state.grid_spacing_bohr),
        pointer(gshape),
        state.volume_element_bohr3,
        pointer(state.origin_bohr),
        state.integrated_electrons,
        state.charge_valence,
        state.charge_ae,
        pointer(rho_c),
        has_spin ? pointer(spin_c) : Ptr{Float64}(C_NULL),
        pointer(state.dipole_au),
        pointer(state.magnetic_moment_au),
        Int32(state.n_kpoints),
        Int32(state.n_bands),
        Int32(state.n_spin),
        isempty(state.kpoints_frac) ? Ptr{Float64}(C_NULL) : pointer(state.kpoints_frac),
        isempty(state.kpoints_cart_inv_bohr) ? Ptr{Float64}(C_NULL) : pointer(state.kpoints_cart_inv_bohr),
        isempty(state.kpoint_weights) ? Ptr{Float64}(C_NULL) : pointer(state.kpoint_weights),
        isempty(occ_c) ? Ptr{Float64}(C_NULL) : pointer(occ_c),
        isempty(eig_c) ? Ptr{Float64}(C_NULL) : pointer(eig_c),
        Int32(length(state.species)),
        isempty(sp_sym_p) ? Ptr{Cstring}(C_NULL) : pointer(sp_sym_p),
        isempty(sp_name_p) ? Ptr{Cstring}(C_NULL) : pointer(sp_name_p),
        isempty(sp_z) ? Ptr{Int32}(C_NULL) : pointer(sp_z),
        isempty(sp_zv) ? Ptr{Float64}(C_NULL) : pointer(sp_zv),
        isempty(sp_qc) ? Ptr{Float64}(C_NULL) : pointer(sp_qc),
        isempty(sp_rc) ? Ptr{Float64}(C_NULL) : pointer(sp_rc),
        isempty(sp_nlcc) ? Ptr{Int32}(C_NULL) : pointer(sp_nlcc),
        isempty(sp_ae) ? Ptr{Int32}(C_NULL) : pointer(sp_ae),
        Int32(length(state.edf_atom0)),
        isempty(state.edf_atom0) ? Ptr{Int32}(C_NULL) : pointer(state.edf_atom0),
        isempty(state.edf_exponents) ? Ptr{Float64}(C_NULL) : pointer(state.edf_exponents),
        isempty(state.edf_coefficients) ? Ptr{Float64}(C_NULL) : pointer(state.edf_coefficients),
        isempty(raw_bytes) ? Ptr{UInt8}(C_NULL) : pointer(raw_bytes),
        Csize_t(length(raw_bytes)),
    )

    payload_ref = Ref(payload)
    rc = GC.@preserve state raw_bytes title_b kw_b model_b rep_b mode_b xc_b ver_b dk_b prov_b wfx_tag_b n_name_b n_name_p gshape rho_c spin_c occ_c eig_c sp_sym_b sp_sym_p sp_name_b sp_name_p sp_z sp_zv sp_qc sp_rc sp_nlcc sp_ae h5_b mid_b payload_ref begin
        ccall(
            fn_write,
            Int32,
            (Cstring, Cstring, Ptr{_C_DftkAimh5Payload}),
            Base.unsafe_convert(Cstring, pointer(h5_b)),
            isempty(mid_b) ? Cstring(C_NULL) : Base.unsafe_convert(Cstring, pointer(mid_b)),
            payload_ref,
        )
    end
    rc == 0 || throw(ErrorException("dftk_aimh5_write_file failed with rc=$rc for $path"))
    return mid === nothing ? h5_abs : "$(h5_abs)#$(mid)"
end

"""
    verify_aimh5(path::AbstractString; mol_id=nothing) -> Bool

Verify that `path` is a valid `aimh5` `1.0.0` (`H5F_LIBVER_V110`) file containing all
14 canonical groups.
"""
function verify_aimh5(path::AbstractString; mol_id::Union{Nothing, AbstractString}=nothing)::Bool
    h5_file, mid = split_h5_spec(path; mol_id=mol_id)
    libh = _ensure_aimh5_lib(; auto_build=false)
    libh == C_NULL && return false
    fn_ver = Libdl.dlsym(libh, :dftk_aimh5_verify_file)
    h5_b = Vector{UInt8}(codeunits(abspath(h5_file) * "\0"))
    mid_b = mid === nothing ? UInt8[] : Vector{UInt8}(codeunits(mid * "\0"))
    rc = GC.@preserve h5_b mid_b begin
        ccall(
            fn_ver,
            Int32,
            (Cstring, Cstring),
            Base.unsafe_convert(Cstring, pointer(h5_b)),
            isempty(mid_b) ? Cstring(C_NULL) : Base.unsafe_convert(Cstring, pointer(mid_b)),
        )
    end
    return rc == 0
end
