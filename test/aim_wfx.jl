@testitem "AIM-WFX-3.0 exporter and DFTK_AIM_EXPORT_DIR hook" tags=[:minimal, :dont_test_mpi] begin
    using DFTK
    using LinearAlgebra

    lattice = 8.0 * Matrix{Float64}(I, 3, 3)
    atoms = [ElementCoulomb(:He)]
    positions = [zeros(3)]
    model = model_DFT(lattice, atoms, positions; functionals=[])
    basis = PlaneWaveBasis(model; Ecut=5, kgrid=(1, 1, 1))
    scfres = self_consistent_field(basis; tol=1e-8)

    state = extract_aim_state(scfres; title="He AE AIM-WFX-3.0 test")
    @test state.n_atoms == 1
    @test state.atom_symbols == ["He"]
    @test state.is_all_electron
    @test state.integrated_electrons ≈ 2.0 atol=1e-6

    wfx_text = format_aim_wfx(state)
    @test occursin("<AIM Extended WFX Version>", wfx_text)
    @test occursin("AIM-WFX-3.0", wfx_text)
    @test occursin("<Periodic Lattice and Reciprocal Grid>", wfx_text)
    @test occursin("<AIM Grid Field Record>", wfx_text)
    @test occursin("<End of WFX File>", wfx_text)

    mktempdir() do tmpdir
        wfx_path = joinpath(tmpdir, "he.aim.wfx")
        write_aim_wfx(wfx_path, scfres; title="He AE AIM-WFX-3.0 test")
        @test isfile(wfx_path)
        @test occursin("<End of WFX File>", read(wfx_path, String))

        export_dir = joinpath(tmpdir, "env_export")
        withenv("DFTK_AIM_EXPORT_DIR" => export_dir,
                "DFTK_AIM_PREFIX" => "he_hook",
                "DFTK_AIM_H5" => "0") do
            self_consistent_field(basis; tol=1e-8)
        end
        hook_wfx = joinpath(export_dir, "he_hook.aim.wfx")
        @test isfile(hook_wfx)
        @test occursin("<End of WFX File>", read(hook_wfx, String))
    end
end
