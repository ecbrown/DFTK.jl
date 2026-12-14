# Normalized atomic-units state extraction for DFTK.jl AIM exporters.

"""
    AIMSpeciesRecord

Per-species pseudopotential / all-electron metadata for AIM provenance and `<EDF>` core
reconstruction.
"""
struct AIMSpeciesRecord
    symbol::String
    setup_name::String
    atomic_number::Int
    valence_charge::Float64
    core_electrons::Float64
    rcut_bohr::Float64
    n_projectors::Int
    has_nlcc::Bool
    is_all_electron::Bool
end

"""
    AIMState

Self-contained DFTK.jl electronic-structure state in Hartree atomic units
(Bohr, Hartree, electron charge `|e|`).
"""
struct AIMState
    title::String
    keywords::String
    model::String
    representation::String
    mode::String
    xc_name::String
    dftk_version::String
    density_kind::String
    density_provenance::String
    is_all_electron::Bool
    is_spinor::Bool
    n_atoms::Int
    atom_symbols::Vector{String}
    atomic_numbers::Vector{Float64}
    nuclear_charges::Vector{Float64}
    core_charges::Vector{Float64}
    species_index::Vector{Int32}
    coordinates_bohr::Matrix{Float64}           # (3, n_atoms) -> C row-major (n_atoms, 3)
    pbc::Vector{Int32}                          # length 3
    periodicity_dim::Int32
    lattice_vectors_bohr::Matrix{Float64}       # (3, 3) cols=a1,a2,a3 -> C row-major [a1; a2; a3]
    reciprocal_vectors_inv_bohr::Matrix{Float64}# (3, 3) cols=b1,b2,b3 -> C row-major [b1; b2; b3]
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
    grid_spacing_bohr::Vector{Float64}
    grid_shape::Tuple{Int, Int, Int}
    volume_element_bohr3::Float64
    origin_bohr::Vector{Float64}
    integrated_electrons::Float64
    charge_valence::Float64
    charge_ae::Float64
    density_grid::Array{Float64, 3}             # (nx, ny, nz) in DFTK Fortran order
    spin_density_grid::Union{Nothing, Array{Float64, 3}}
    dipole_au::Vector{Float64}
    magnetic_moment_au::Vector{Float64}
    n_kpoints::Int
    n_bands::Int
    n_spin::Int
    kpoints_frac::Matrix{Float64}               # (3, n_kpoints)
    kpoints_cart_inv_bohr::Matrix{Float64}      # (3, n_kpoints)
    kpoint_weights::Vector{Float64}
    occupations::Array{Float64, 3}              # (n_bands, n_kpoints, n_spin)
    energies_hartree::Array{Float64, 3}         # (n_bands, n_kpoints, n_spin)
    species::Vector{AIMSpeciesRecord}
    edf_atom0::Vector{Int32}
    edf_exponents::Vector{Float64}
    edf_coefficients::Vector{Float64}
end

@inline function _aim_f64(x)::Float64
    return Float64(ForwardDiff.value(real(x)))
end

@inline function _aim_vec_f64(v)::Vector{Float64}
    return Float64[_aim_f64(x) for x in v]
end

function _aim_mat3_f64(M)::Matrix{Float64}
    out = zeros(Float64, 3, 3)
    for j in 1:3, i in 1:3
        out[i, j] = _aim_f64(M[i, j])
    end
    return out
end

function _aim_pkg_version()::String
    try
        return string(pkgversion(@__MODULE__))
    catch
        return "0.8"
    end
end

function _aim_extract_species(model::Model)
    n_atoms = length(model.atoms)
    atom_symbols = Vector{String}(undef, n_atoms)
    atomic_numbers = Vector{Float64}(undef, n_atoms)
    nuclear_charges = Vector{Float64}(undef, n_atoms)
    core_charges = Vector{Float64}(undef, n_atoms)
    species_idx = Vector{Int32}(undef, n_atoms)

    records = AIMSpeciesRecord[]
    seen = Dict{Tuple{String, String, Float64}, Int}()

    edf_atoms = Int32[]
    edf_exps = Float64[]
    edf_coeffs = Float64[]

    all_electron = true

    for (a, el) in enumerate(model.atoms)
        sym = string(element_symbol(el))
        sym_clean = isempty(sym) || sym == "Dummy" ? "X" : sym
        z_nuc = Float64(charge_nuclear(el))
        z_ion = Float64(charge_ionic(el))
        q_core = max(0.0, Float64(n_elec_core(el)))
        if q_core > 0.5
            all_electron = false
        end

        atom_symbols[a] = sym_clean
        atomic_numbers[a] = z_nuc
        nuclear_charges[a] = z_ion
        core_charges[a] = q_core

        setup_name = "coulomb"
        rcut = 0.0
        nproj = 0
        has_nlcc = false
        is_ae = (el isa ElementCoulomb)

        if el isa ElementPsp
            psp = el.psp
            if !isempty(psp.identifier)
                setup_name = basename(psp.identifier)
            else
                setup_name = string(nameof(typeof(psp)))
            end
            has_nlcc = has_core_density(psp)
            nproj = sum(length, psp.h; init=0)
            if psp isa PspHgh
                rcut = _aim_f64(psp.rloc)
            elseif psp isa PspUpf && !isempty(psp.rgrid)
                rcut = _aim_f64(last(psp.rgrid))
            end
            is_ae = (q_core <= 1e-8)
        elseif el isa ElementCohenBergstresser
            setup_name = "CohenBergstresser"
            is_ae = false
        elseif el isa ElementGaussian
            setup_name = "Gaussian"
            is_ae = false
        end

        key = (sym_clean, setup_name, z_ion)
        if !haskey(seen, key)
            push!(records, AIMSpeciesRecord(
                sym_clean, setup_name, round(Int, z_nuc), z_ion, q_core,
                rcut, nproj, has_nlcc, is_ae
            ))
            seen[key] = length(records) - 1
        end
        species_idx[a] = Int32(seen[key])

        # Compact s-type Gaussian core EDF when pseudopotential removes core electrons
        if q_core > 0.5
            z_eff = max(1.0, z_nuc)
            alpha = max(1.0, z_eff^2)
            coeff = q_core * (alpha / pi)^1.5
            push!(edf_atoms, Int32(a - 1))
            push!(edf_exps, alpha)
            push!(edf_coeffs, coeff)
        end
    end

    return (
        records=records,
        atom_symbols=atom_symbols,
        atomic_numbers=atomic_numbers,
        nuclear_charges=nuclear_charges,
        core_charges=core_charges,
        species_index=species_idx,
        edf_atom0=edf_atoms,
        edf_exponents=edf_exps,
        edf_coefficients=edf_coeffs,
        is_all_electron=all_electron,
    )
end

function _aim_gather_band_array(basis::PlaneWaveBasis, kdata::AbstractVector{<:AbstractVector})
    n_spin = basis.model.n_spin_components
    n_kpts = basis.n_irreducible_kpoints
    local_max = isempty(kdata) ? 0 : maximum(length, kdata)
    n_bands = mpi_max(local_max, basis.comm_kpts)
    if n_bands == 0
        return zeros(Float64, 0, n_kpts, n_spin)
    end
    padded = [begin
        v = fill(NaN, n_bands)
        m = min(length(kd), n_bands)
        for i in 1:m
            v[i] = _aim_f64(kd[i])
        end
        v
    end for kd in kdata]
    gathered = gather_kpts_block(basis, padded)
    if isnothing(gathered)
        return zeros(Float64, n_bands, n_kpts, n_spin)
    end
    n_kpt_tot = length(basis.kcoords_global)
    reshaped = reshape(gathered, (n_bands, n_kpt_tot, n_spin))
    if n_kpt_tot > n_kpts
        return Array{Float64, 3}(reshaped[:, 1:n_kpts, :])
    end
    return Array{Float64, 3}(reshaped)
end

"""
    extract_aim_state(scfres::NamedTuple; title=nothing, density_kind="total_density") -> AIMState

Extract a self-contained `AIMState` in Hartree atomic units from a converged (or
intermediate) DFTK SCF result `scfres`. Must be called collectively across MPI ranks
because `gather_kpts_block` is collective on `scfres.basis.comm_kpts`.
"""
function extract_aim_state(scfres::NamedTuple;
                           title::Union{Nothing, AbstractString}=nothing,
                           density_kind::AbstractString="total_density")::AIMState
    basis = scfres.basis
    model = basis.model
    n_atoms = length(model.atoms)

    sp = _aim_extract_species(model)

    coords = zeros(Float64, 3, n_atoms)
    for a in 1:n_atoms
        cart = vector_red_to_cart(model, model.positions[a])
        coords[1, a] = _aim_f64(cart[1])
        coords[2, a] = _aim_f64(cart[2])
        coords[3, a] = _aim_f64(cart[3])
    end

    lat = _aim_mat3_f64(model.lattice)
    recip = _aim_mat3_f64(model.recip_lattice)
    pdim = Int32(model.n_dim)
    pbc = Int32[i <= model.n_dim ? 1 : 0 for i in 1:3]
    vol = _aim_f64(model.unit_cell_volume)
    dvol = _aim_f64(basis.dvol)
    ecut = _aim_f64(basis.Ecut)

    ρ_raw = Array(to_cpu(scfres.ρ))
    nx, ny, nz = basis.fft_size
    rho_tot = Array{Float64, 3}(undef, nx, ny, nz)
    if ndims(ρ_raw) == 4 && size(ρ_raw, 4) == 2
        @inbounds for k in 1:nz, j in 1:ny, i in 1:nx
            rho_tot[i, j, k] = _aim_f64(ρ_raw[i, j, k, 1]) + _aim_f64(ρ_raw[i, j, k, 2])
        end
        rho_spin = Array{Float64, 3}(undef, nx, ny, nz)
        @inbounds for k in 1:nz, j in 1:ny, i in 1:nx
            rho_spin[i, j, k] = _aim_f64(ρ_raw[i, j, k, 1]) - _aim_f64(ρ_raw[i, j, k, 2])
        end
    else
        @inbounds for k in 1:nz, j in 1:ny, i in 1:nx
            rho_tot[i, j, k] = _aim_f64(ρ_raw[i, j, k, 1])
        end
        rho_spin = nothing
    end

    q_int = sum(rho_tot) * dvol
    n_elec = isnothing(model.n_electrons) ? q_int : Float64(model.n_electrons)
    z_val_tot = sum(sp.nuclear_charges; init=0.0)
    z_core_tot = sum(sp.core_charges; init=0.0)
    net_chg = z_val_tot - n_elec

    if model.spin_polarization == :collinear && rho_spin !== nothing
        n_up = sum(i -> _aim_f64(ρ_raw[i]), CartesianIndices((nx, ny, nz, 1:1))) * dvol
        n_dn = sum(i -> _aim_f64(ρ_raw[i]), CartesianIndices((nx, ny, nz, 2:2))) * dvol
        na = Int32(round(Int, n_up))
        nb = Int32(round(Int, n_dn))
        mult = Int32(abs(na - nb) + 1)
    elseif model.spin_polarization == :spinless
        na = Int32(round(Int, n_elec))
        nb = Int32(0)
        mult = Int32(na + 1)
    else
        na = Int32(round(Int, n_elec / 2))
        nb = Int32(round(Int, n_elec) - na)
        mult = Int32(abs(na - nb) + 1)
    end

    mag_z = rho_spin === nothing ? 0.0 : sum(rho_spin) * dvol
    mag_mom = Float64[0.0, 0.0, mag_z]

    # Cell dipole moment around cell center (a1 + a2 + a3)/2
    r_center = 0.5 .* (lat[:, 1] .+ lat[:, 2] .+ lat[:, 3])
    dip = zeros(Float64, 3)
    for a in 1:n_atoms
        dip .+= sp.nuclear_charges[a] .* (coords[:, a] .- r_center)
    end
    for k in 1:nz, j in 1:ny, i in 1:nx
        fx = (i - 1) / nx
        fy = (j - 1) / ny
        fz = (k - 1) / nz
        r_vec = lat[:, 1] .* fx .+ lat[:, 2] .* fy .+ lat[:, 3] .* fz .- r_center
        w = rho_tot[i, j, k] * dvol
        dip .-= w .* r_vec
    end

    e_tot = hasproperty(scfres, :energies) && scfres.energies !== nothing ?
            _aim_f64(scfres.energies.total) : 0.0
    e_fermi = hasproperty(scfres, :εF) && scfres.εF !== nothing ?
              _aim_f64(scfres.εF) : 0.0

    kcoords_irr = irreducible_kcoords_global(basis)
    kweights_irr = irreducible_kweights_global(basis)
    n_kpts = length(kcoords_irr)
    k_frac = zeros(Float64, 3, n_kpts)
    k_cart = zeros(Float64, 3, n_kpts)
    k_wt = zeros(Float64, n_kpts)
    for (ik, kc) in enumerate(kcoords_irr)
        kf = _aim_vec_f64(kc)
        k_frac[:, ik] .= kf
        k_cart[:, ik] .= recip * kf
        k_wt[ik] = _aim_f64(kweights_irr[ik])
    end

    occ_arr = if hasproperty(scfres, :occupation) && scfres.occupation !== nothing
        _aim_gather_band_array(basis, scfres.occupation)
    else
        zeros(Float64, 0, n_kpts, model.n_spin_components)
    end
    eig_arr = if hasproperty(scfres, :eigenvalues) && scfres.eigenvalues !== nothing
        _aim_gather_band_array(basis, scfres.eigenvalues)
    else
        zeros(Float64, 0, n_kpts, model.n_spin_components)
    end
    n_bands = size(occ_arr, 1)

    grid_spacing = Float64[
        d <= model.n_dim ? norm(lat[:, d]) / basis.fft_size[d] : 0.0
        for d in 1:3
    ]

    formula = isempty(model.atoms) ? "empty" : chemical_formula(model)
    title_str = if title !== nothing && !isempty(strip(String(title)))
        String(title)
    elseif !isempty(strip(get(ENV, "DFTK_AIM_TITLE", "")))
        strip(ENV["DFTK_AIM_TITLE"])
    else
        "DFTK.jl $(model.model_name) $(formula)"
    end

    kw_parts = ["PLANE_WAVE", "PERIODIC"]
    model.spin_polarization == :collinear && push!(kw_parts, "SPIN_POLARIZED")
    sp.is_all_electron && push!(kw_parts, "ALL_ELECTRON")
    kw_str = join(kw_parts, " ")

    alg_str = hasproperty(scfres, :algorithm) ? string(scfres.algorithm) : "SCF"
    model_str = "$(model.model_name) Plane-Wave DFT ($(alg_str), spin=$(model.spin_polarization), n_dim=$(model.n_dim))"
    prov_str = sp.is_all_electron ? "plane_wave_all_electron" : "plane_wave_pseudopotential_valence"
    ver_str = _aim_pkg_version()

    return AIMState(
        title_str,
        kw_str,
        model_str,
        "plane_wave",
        alg_str,
        model.model_name,
        ver_str,
        String(density_kind),
        prov_str,
        sp.is_all_electron,
        false,
        n_atoms,
        sp.atom_symbols,
        sp.atomic_numbers,
        sp.nuclear_charges,
        sp.core_charges,
        sp.species_index,
        coords,
        pbc,
        pdim,
        lat,
        recip,
        vol,
        net_chg,
        n_elec,
        n_elec,
        z_core_tot,
        na,
        nb,
        mult,
        e_tot,
        e_fermi,
        ecut,
        grid_spacing,
        (nx, ny, nz),
        dvol,
        zeros(Float64, 3),
        q_int,
        q_int,
        q_int + z_core_tot,
        rho_tot,
        rho_spin,
        dip,
        mag_mom,
        n_kpts,
        n_bands,
        model.n_spin_components,
        k_frac,
        k_cart,
        k_wt,
        occ_arr,
        eig_arr,
        sp.records,
        sp.edf_atom0,
        sp.edf_exponents,
        sp.edf_coefficients,
    )
end
