@testitem "AIM HDF5 (aimh5 1.0.0, libver V110) 14-group exporter" tags=[:minimal, :dont_test_mpi] begin
    using DFTK
    using LinearAlgebra

    @test length(AIMH5_CANONICAL_GROUPS) == 14
    @test AIMH5_CANONICAL_GROUPS == (
        "geometry", "system", "basis", "orbitals", "rdm", "fields",
        "multicomponent", "integrals", "approx_density", "aim",
        "metadata", "trajectory", "response", "wfx_passthrough",
    )

    lattice = 8.0 * Matrix{Float64}(I, 3, 3)
    atoms = [ElementCoulomb(:He)]
    positions = [zeros(3)]
    model = model_DFT(lattice, atoms, positions; functionals=[])
    basis = PlaneWaveBasis(model; Ecut=5, kgrid=(1, 1, 1))
    scfres = self_consistent_field(basis; tol=1e-8)

    mktempdir() do tmpdir
        h5_path = joinpath(tmpdir, "he.aim.h5")
        write_aimh5(h5_path, scfres; title="He AE aimh5 test")
        @test isfile(h5_path)
        @test verify_aimh5(h5_path)

        proj_path = joinpath(tmpdir, "project.aimh5")
        write_aimh5(proj_path, scfres; mol_id="he_ae", title="He project entry")
        @test isfile(proj_path)
        @test verify_aimh5(proj_path; mol_id="he_ae")

        export_dir = joinpath(tmpdir, "env_export")
        withenv("DFTK_AIM_EXPORT_DIR" => export_dir,
                "DFTK_AIM_PREFIX" => "he_both",
                "DFTK_AIM_H5" => "1") do
            self_consistent_field(basis; tol=1e-8)
        end
        @test isfile(joinpath(export_dir, "he_both.aim.wfx"))
        @test isfile(joinpath(export_dir, "he_both.aim.h5"))
        @test verify_aimh5(joinpath(export_dir, "he_both.aim.h5"))
    end
end
