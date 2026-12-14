# Standalone AIM-WFX-3.0 / PGA-WFX-2.0 wavefunction/field exporter and silent env hook.

const AIM_WFX_VERSION = "AIM-WFX-3.0"
const _AIM_EXPORT_SEQ = Ref{Int}(0)
const _AIM_EXPORT_LOCK = ReentrantLock()

function _aim_sanitize_stem(raw::AbstractString)::String
    cleaned = replace(String(raw), r"[^A-Za-z0-9._-]+" => "_")
    cleaned = strip(cleaned, ['.', '_', '-'])
    return isempty(cleaned) ? "dftk_state" : cleaned
end

@inline function _aim_fmt_real(x::Real)::String
    v = Float64(x)
    return @sprintf("%24.16E", isfinite(v) ? v : 0.0)
end

function _aim_write_real_block(io::IO, tag::AbstractString, vals::AbstractVector{<:Real})
    println(io, "<", tag, ">")
    n = length(vals)
    i = 1
    while i <= n
        j = min(i + 4, n)
        print(io, " ")
        for k in i:j
            k > i && print(io, " ")
            print(io, _aim_fmt_real(vals[k]))
        end
        println(io)
        i = j + 1
    end
    println(io, "</", tag, ">")
end

function _aim_write_int_block(io::IO, tag::AbstractString, vals::AbstractVector{<:Integer})
    println(io, "<", tag, ">")
    n = length(vals)
    i = 1
    while i <= n
        j = min(i + 9, n)
        print(io, " ")
        for k in i:j
            k > i && print(io, " ")
            print(io, Int64(vals[k]))
        end
        println(io)
        i = j + 1
    end
    println(io, "</", tag, ">")
end

"""
    format_aim_wfx(state::AIMState) -> String

Serialize an `AIMState` into an `AIM-WFX-3.0` / `PGA-WFX-2.0` compatible text payload.
"""
function format_aim_wfx(state::AIMState)::String
    io = IOBuffer()

    println(io, "<Title>")
    println(io, " ", state.title)
    println(io, "</Title>")

    println(io, "<Keywords>")
    println(io, " ", state.keywords)
    println(io, "</Keywords>")

    println(io, "<Number of Nuclei>")
    println(io, " ", state.n_atoms)
    println(io, "</Number of Nuclei>")

    println(io, "<Net Charge>")
    println(io, " ", _aim_fmt_real(state.net_charge))
    println(io, "</Net Charge>")

    println(io, "<Number of Electrons>")
    println(io, " ", _aim_fmt_real(state.n_electrons))
    println(io, "</Number of Electrons>")

    println(io, "<Number of Alpha Electrons>")
    println(io, " ", Int(state.n_alpha_electrons))
    println(io, "</Number of Alpha Electrons>")

    println(io, "<Number of Beta Electrons>")
    println(io, " ", Int(state.n_beta_electrons))
    println(io, "</Number of Beta Electrons>")

    println(io, "<Electronic Spin Multiplicity>")
    println(io, " ", Int(state.multiplicity))
    println(io, "</Electronic Spin Multiplicity>")

    println(io, "<Model>")
    println(io, " ", state.model)
    println(io, "</Model>")

    println(io, "<Nuclear Names>")
    for (i, sym) in enumerate(state.atom_symbols)
        println(io, " ", sym, i)
    end
    println(io, "</Nuclear Names>")

    _aim_write_int_block(io, "Atomic Numbers", round.(Int64, state.atomic_numbers))
    _aim_write_real_block(io, "Nuclear Charges", state.nuclear_charges)

    println(io, "<Nuclear Cartesian Coordinates>")
    for a in 1:state.n_atoms
        println(io, " ",
                _aim_fmt_real(state.coordinates_bohr[1, a]), " ",
                _aim_fmt_real(state.coordinates_bohr[2, a]), " ",
                _aim_fmt_real(state.coordinates_bohr[3, a]))
    end
    println(io, "</Nuclear Cartesian Coordinates>")

    println(io, "<Energy = T + Vne + Vee + Vnn>")
    println(io, " ", _aim_fmt_real(state.energy_hartree))
    println(io, "</Energy = T + Vne + Vee + Vnn>")

    println(io, "<AIM Extended WFX Version>")
    println(io, " ", AIM_WFX_VERSION, "  DFTK.jl-", state.dftk_version)
    println(io, "</AIM Extended WFX Version>")

    println(io, "<Periodic Lattice and Reciprocal Grid>")
    println(io, " periodicity_dim ", Int(state.periodicity_dim))
    println(io, " pbc ", Int(state.pbc[1]), " ", Int(state.pbc[2]), " ", Int(state.pbc[3]))
    println(io, " cell_volume_bohr3 ", _aim_fmt_real(state.cell_volume_bohr3))
    println(io, " ecut_hartree ", _aim_fmt_real(state.ecut_hartree))
    println(io, " fermi_energy_hartree ", _aim_fmt_real(state.fermi_energy_hartree))
    println(io, " <Unit Cell Lattice Vectors Bohr>")
    for j in 1:3
        println(io, "  ",
                _aim_fmt_real(state.lattice_vectors_bohr[1, j]), " ",
                _aim_fmt_real(state.lattice_vectors_bohr[2, j]), " ",
                _aim_fmt_real(state.lattice_vectors_bohr[3, j]))
    end
    println(io, " </Unit Cell Lattice Vectors Bohr>")
    println(io, " <Reciprocal Lattice Vectors InvBohr>")
    for j in 1:3
        println(io, "  ",
                _aim_fmt_real(state.reciprocal_vectors_inv_bohr[1, j]), " ",
                _aim_fmt_real(state.reciprocal_vectors_inv_bohr[2, j]), " ",
                _aim_fmt_real(state.reciprocal_vectors_inv_bohr[3, j]))
    end
    println(io, " </Reciprocal Lattice Vectors InvBohr>")
    println(io, " <K Points and Weights>")
    println(io, " ", state.n_kpoints, " ", state.n_bands)
    for ik in 1:state.n_kpoints
        println(io, " ", @sprintf("%6d", ik), " ",
                _aim_fmt_real(state.kpoints_cart_inv_bohr[1, ik]), " ",
                _aim_fmt_real(state.kpoints_cart_inv_bohr[2, ik]), " ",
                _aim_fmt_real(state.kpoints_cart_inv_bohr[3, ik]), " ",
                _aim_fmt_real(state.kpoint_weights[ik]))
    end
    println(io, " </K Points and Weights>")
    println(io, " <Band Occupations and Energies Hartree>")
    for s in 1:state.n_spin, ik in 1:state.n_kpoints, ib in 1:state.n_bands
        occ_v = state.occupations[ib, ik, s]
        eig_v = state.energies_hartree[ib, ik, s]
        println(io, " ", s, " ", ik, " ", ib, " ",
                _aim_fmt_real(occ_v), " ", _aim_fmt_real(eig_v))
    end
    println(io, " </Band Occupations and Energies Hartree>")
    println(io, "</Periodic Lattice and Reciprocal Grid>")

    println(io, "<Pseudopotential and Core Reconstruction>")
    println(io, " MODE ", state.is_all_electron ? "ALL_ELECTRON" : "PSEUDOPOTENTIAL")
    println(io, " DENSITY_PROVENANCE ", state.density_provenance)
    println(io, " CHARGE_VALENCE ", _aim_fmt_real(state.charge_valence),
            " CHARGE_AE ", _aim_fmt_real(state.charge_ae))
    println(io, " ", length(state.species), " ", length(state.edf_atom0))
    for (idx, rec) in enumerate(state.species)
        println(io, " ", idx, " ", rec.symbol, " ", rec.setup_name, " ", rec.atomic_number, " ",
                _aim_fmt_real(rec.valence_charge), " ", _aim_fmt_real(rec.core_electrons), " ",
                _aim_fmt_real(rec.rcut_bohr), " ", rec.n_projectors, " ",
                rec.has_nlcc ? 1 : 0, " ", rec.is_all_electron ? 1 : 0)
    end
    println(io, "</Pseudopotential and Core Reconstruction>")

    if !isempty(state.edf_atom0)
        _aim_write_int_block(io, "Number of EDF Primitives", Int64[length(state.edf_atom0)])
        _aim_write_int_block(io, "EDF Primitive Centers", Int64.(state.edf_atom0 .+ 1))
        _aim_write_int_block(io, "EDF Primitive Types", ones(Int64, length(state.edf_atom0)))
        _aim_write_real_block(io, "EDF Primitive Exponents", state.edf_exponents)
        _aim_write_real_block(io, "EDF Primitive Coefficients", state.edf_coefficients)
    end

    nx, ny, nz = state.grid_shape
    println(io, "<Real-Space Grid Provenance>")
    println(io, " DIM 3 PERIODIC_DIM ", Int(state.periodicity_dim), " NP_GLOBAL ", nx * ny * nz)
    println(io, " GRID_SHAPE ", nx, " ", ny, " ", nz)
    println(io, " SPACING_BOHR ",
            _aim_fmt_real(state.grid_spacing_bohr[1]), " ",
            _aim_fmt_real(state.grid_spacing_bohr[2]), " ",
            _aim_fmt_real(state.grid_spacing_bohr[3]))
    println(io, " VOLUME_ELEMENT ", _aim_fmt_real(state.volume_element_bohr3))
    println(io, " EXACT_NATIVE_REPRESENTATION PLANE_WAVE")
    println(io, "</Real-Space Grid Provenance>")

    println(io, "<AIM Grid Field Record>")
    println(io, " ", state.is_all_electron ? 1 : 0, " ", state.density_kind)
    println(io, " ", nx, " ", ny, " ", nz)
    println(io, " ", _aim_fmt_real(state.integrated_electrons))
    col = 0
    @inbounds for ix in 1:nx, iy in 1:ny, iz in 1:nz
        if col == 0
            print(io, " ")
        else
            print(io, " ")
        end
        print(io, _aim_fmt_real(state.density_grid[ix, iy, iz]))
        col += 1
        if col == 5
            println(io)
            col = 0
        end
    end
    col > 0 && println(io)
    println(io, "</AIM Grid Field Record>")

    println(io, "<AIM Pair Density Unavailable>")
    println(io, " 1")
    println(io, "</AIM Pair Density Unavailable>")
    println(io, "<End of WFX File>")

    return String(take!(io))
end

"""
    write_aim_wfx(path::AbstractString, scfres_or_state; title=nothing) -> String

Atomically write an `AIM-WFX-3.0` file from a DFTK SCF result or `AIMState`.
"""
function write_aim_wfx(path::AbstractString, scfres_or_state;
                       title::Union{Nothing, AbstractString}=nothing)::String
    out_path = abspath(String(path))
    mkpath(dirname(out_path))
    state = scfres_or_state isa AIMState ? scfres_or_state :
            extract_aim_state(scfres_or_state; title=title)
    payload = format_aim_wfx(state)
    tmp_path = joinpath(dirname(out_path), "." * basename(out_path) * ".tmp." * string(getpid()))
    try
        write(tmp_path, payload)
        mv(tmp_path, out_path; force=true)
    catch
        isfile(tmp_path) && rm(tmp_path; force=true)
        rethrow()
    end
    return out_path
end

function _aim_next_export_stem(state::AIMState)::String
    seq = lock(_AIM_EXPORT_LOCK) do
        _AIM_EXPORT_SEQ[] += 1
        _AIM_EXPORT_SEQ[]
    end
    prefix_env = strip(get(ENV, "DFTK_AIM_PREFIX", ""))
    if !isempty(prefix_env)
        return _aim_sanitize_stem(prefix_env)
    end
    formula = join(state.atom_symbols)
    isempty(formula) && (formula = "cell")
    return _aim_sanitize_stem(@sprintf("%s_%s_%03d", formula, state.mode, seq))
end

"""
    maybe_export_aim_from_env(scfres::NamedTuple)

Silent post-SCF export hook gated on `ENV["DFTK_AIM_EXPORT_DIR"]`.
Collective across `scfres.basis.comm_kpts`; only rank 0 writes files.
"""
function maybe_export_aim_from_env(scfres::NamedTuple)
    export_dir = strip(get(ENV, "DFTK_AIM_EXPORT_DIR", ""))
    isempty(export_dir) && return nothing
    hasproperty(scfres, :basis) || return nothing
    hasproperty(scfres, :ρ) || return nothing
    isempty(scfres.basis.model.atoms) && return nothing

    comm = scfres.basis.comm_kpts
    written = nothing
    try
        state = extract_aim_state(scfres)
        if mpi_master(comm)
            mkpath(export_dir)
            stem = _aim_next_export_stem(state)
            wfx_path = joinpath(export_dir, stem * ".aim.wfx")
            wfx_text = format_aim_wfx(state)
            tmp_path = joinpath(export_dir, "." * basename(wfx_path) * ".tmp." * string(getpid()))
            try
                write(tmp_path, wfx_text)
                mv(tmp_path, wfx_path; force=true)
            catch
                isfile(tmp_path) && rm(tmp_path; force=true)
                rethrow()
            end
            if strip(get(ENV, "DFTK_AIM_H5", "1")) != "0"
                ext = strip(get(ENV, "DFTK_AIM_H5_EXT", ".aim.h5"))
                isempty(ext) && (ext = ".aim.h5")
                h5_path = joinpath(export_dir, stem * ext)
                write_aimh5(h5_path, state; wfx_text=wfx_text)
            end
            written = wfx_path
        end
    catch
        written = nothing
    end
    if mpi_nprocs(comm) > 1
        mpi_barrier(comm)
    end
    return written
end
