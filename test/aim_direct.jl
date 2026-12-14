@testitem "AIM direct libaim 0.0.1 C17 bridge (AIM_DIRECT=OFF default)" tags=[:minimal, :dont_test_mpi] begin
    using DFTK

    @test AIM_DIRECT_DEFAULT === false
    if !has_direct_libaim()
        @test aim_direct_version() === nothing
        @test_throws ErrorException run_aim_direct((;))
    else
        ver = aim_direct_version()
        @test ver !== nothing
        @test ver >= v"0.0.1"
    end
end
