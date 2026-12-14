# Copyright (C) 2026 Eric Brown
# Optional direct libaim 0.0.1 C17 bridge (AIM_DIRECT=OFF by default).

using Libdl

const AIM_DIRECT_DEFAULT = false

struct DftkAimDirectSummary
    status::Int32
    n_cps::Int32
    counts_nbrc::NTuple{4, Int32}
    euler::Int32
    n_basins::Int32
    n_unconverged::Int32
    sum_N::Float64
    sum_L::Float64
    closure_residual::Float64
end

function _aim_direct_candidate_paths()
    dlext = Libdl.dlext
    root = normpath(joinpath(@__DIR__, "..", ".."))
    out = String[]
    env_p = strip(get(ENV, "DFTK_AIM_DIRECT_LIB", ""))
    !isempty(env_p) && push!(out, env_p)
    push!(out, joinpath(root, "deps", "aim_direct", "build", "libdftk_aim_direct." * dlext))
    push!(out, joinpath(root, "deps", "aim_direct", "build", "Release", "libdftk_aim_direct." * dlext))
    push!(out, joinpath(root, "deps", "aim_direct", "libdftk_aim_direct." * dlext))
    return out
end

"""
    find_aim_direct_library() -> Union{Nothing, String}

Locate compiled `libdftk_aim_direct` shared library if built with `-DAIM_DIRECT=ON`.
"""
function find_aim_direct_library()::Union{Nothing, String}
    for cand in _aim_direct_candidate_paths()
        isfile(cand) && return cand
    end
    return nothing
end

const _AIM_DIRECT_LOCK = ReentrantLock()
const _AIM_DIRECT_HANDLE = Ref{Ptr{Cvoid}}(C_NULL)
const _AIM_DIRECT_PATH = Ref{String}("")

function _open_aim_direct_library()::Ptr{Cvoid}
    lib = find_aim_direct_library()
    lib === nothing && return C_NULL
    lock(_AIM_DIRECT_LOCK) do
        if _AIM_DIRECT_HANDLE[] != C_NULL && _AIM_DIRECT_PATH[] == lib
            return _AIM_DIRECT_HANDLE[]
        end
        h = Libdl.dlopen(lib)
        _AIM_DIRECT_HANDLE[] = h
        _AIM_DIRECT_PATH[] = lib
        return h
    end
end

"""
    has_direct_libaim() -> Bool

Return `true` only when the optional `AIM_DIRECT` C17 bridge library has been built.
"""
function has_direct_libaim()::Bool
    return try
        h = _open_aim_direct_library()
        h != C_NULL && ccall(Libdl.dlsym(h, :dftk_aim_direct_enabled), Int32, ()) == 1
    catch
        false
    end
end

"""
    aim_direct_version() -> Union{Nothing, VersionNumber}

Return the linked `libaim` version when `AIM_DIRECT` is built, else `nothing`.
"""
function aim_direct_version()::Union{Nothing, VersionNumber}
    h = _open_aim_direct_library()
    h == C_NULL && return nothing
    maj = Ref{Int32}(0)
    min = Ref{Int32}(0)
    pat = Ref{Int32}(0)
    rc = ccall(
        Libdl.dlsym(h, :dftk_aim_direct_version), Int32,
        (Ptr{Int32}, Ptr{Int32}, Ptr{Int32}),
        maj, min, pat,
    )
    rc == 0 || return nothing
    return VersionNumber(maj[], min[], pat[])
end

"""
    run_aim_direct(scfres_or_state; h5_path_opt=nothing, threads=0, title=nothing) -> DftkAimDirectSummary

Run in-process `libaim 0.0.1` critical-point search and natural-flow basin integration
on a DFTK real-space density grid when built with `-DAIM_DIRECT=ON`.
"""
function run_aim_direct(scfres_or_state;
                        h5_path_opt::Union{Nothing, AbstractString}=nothing,
                        threads::Integer=0,
                        title::Union{Nothing, AbstractString}=nothing)::DftkAimDirectSummary
    h = _open_aim_direct_library()
    has_direct_libaim() || error(
        "AIM_DIRECT is OFF (libdftk_aim_direct not built). " *
        "Configure deps/aim_direct/CMakeLists.txt with -DAIM_DIRECT=ON -DFETCHCONTENT_FULLY_DISCONNECTED=ON " *
        "or set DFTK_AIM_DIRECT_LIB to enable direct libaim analysis."
    )

    state = scfres_or_state isa AIMState ? scfres_or_state :
            extract_aim_state(scfres_or_state; title=title)

    charges = Float64.(state.nuclear_charges)
    centers = Matrix{Float64}(state.coordinates_bohr)
    gshape = Int32[state.grid_shape[1], state.grid_shape[2], state.grid_shape[3]]
    pbc = Int32.(state.pbc)
    lat = Matrix{Float64}(state.lattice_vectors_bohr)
    origin = Float64.(state.origin_bohr)
    rho_c = Array{Float64, 3}(permutedims(state.density_grid, (3, 2, 1)))

    summary = Ref(DftkAimDirectSummary(0, 0, (0, 0, 0, 0), 0, 0, 0, 0.0, 0.0, 0.0))
    h5_b = h5_path_opt === nothing ? UInt8[] : Vector{UInt8}(codeunits(abspath(String(h5_path_opt)) * "\0"))

    rc = GC.@preserve charges centers gshape pbc lat origin rho_c h5_b summary begin
        ccall(
            Libdl.dlsym(h, :dftk_aim_direct_analyze), Int32,
            (Cstring, Int32, Ptr{Float64}, Ptr{Float64},
             Ptr{Int32}, Ptr{Int32}, Ptr{Float64}, Ptr{Float64},
             Ptr{Float64}, Int32, Ptr{DftkAimDirectSummary}),
            isempty(h5_b) ? Cstring(C_NULL) : Base.unsafe_convert(Cstring, pointer(h5_b)),
            Int32(state.n_atoms),
            charges,
            centers,
            gshape,
            pbc,
            lat,
            origin,
            rho_c,
            Int32(threads),
            summary,
        )
    end
    res = summary[]
    if res.status == 0 && rc != 0
        return DftkAimDirectSummary(
            rc, res.n_cps, res.counts_nbrc, res.euler, res.n_basins,
            res.n_unconverged, res.sum_N, res.sum_L, res.closure_residual,
        )
    end
    return res
end
