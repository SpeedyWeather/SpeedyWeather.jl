import Pkg
using NCDatasets

# path to a known asset file in SpeedyWeatherAssets
const LSM_PATH = joinpath("data", "boundary_conditions", "land-sea_mask.nc")

@testset "get_asset: Download and load into Array (NCDatasets)" begin
    # load land-sea mask as Array with explicit variable name
    data = get_asset(LSM_PATH; name = "lsm", FileFormat = NCDataset)
    @test data isa Array
    @test ndims(data) == 2
    @test size(data, 1) > 0
    @test size(data, 2) > 0
    # land-sea mask values should be in [0, 1]
    @test all(0 .<= data .<= 1)
end

@testset "get_asset: Download and load into FullClenshawField (NCDatasets)" begin
    data = get_asset(LSM_PATH; name = "lsm", ArrayType = FullClenshawField, FileFormat = NCDataset)
    @test data isa FullClenshawField
    @test length(data) > 0
    @test all(0 .<= data .<= 1)
end

@testset "get_asset: Version keyword (NCDatasets)" begin
    # load with explicit version number
    data_v = get_asset(LSM_PATH; name = "lsm", FileFormat = NCDataset, version = v"1")
    @test data_v isa Array
    @test ndims(data_v) == 2

    # load from branch name
    data_branch = get_asset(LSM_PATH; name = "lsm", FileFormat = NCDataset, version = "main")
    @test data_branch isa Array
    @test size(data_branch) == size(data_v)

    artifact_toml = joinpath(pkgdir(RingGrids), "Artifacts.toml")
    version_binding = RingGrids.asset_binding_name(LSM_PATH; version = v"1")
    branch_binding = RingGrids.asset_binding_name(LSM_PATH; version = "main")
    version_hash = Pkg.Artifacts.artifact_hash(version_binding, artifact_toml)
    branch_hash = Pkg.Artifacts.artifact_hash(branch_binding, artifact_toml)
    @test version_hash !== nothing
    @test branch_hash !== nothing

    # Switching back preserves both bindings and returns the earlier data.
    data_again = get_asset(LSM_PATH; name = "lsm", FileFormat = NCDataset, version = v"1")
    @test data_again == data_v
    @test Pkg.Artifacts.artifact_hash(version_binding, artifact_toml) == version_hash
    @test Pkg.Artifacts.artifact_hash(branch_binding, artifact_toml) == branch_hash
end

@testset "get_asset: Local file loading with NCDatasets (from_assets=false)" begin
    # first download the asset to get a local path
    data_remote = get_asset(LSM_PATH; name = "lsm", FileFormat = NCDataset)

    # find the local artifact path by going through the artifact system
    artifact_toml = joinpath(pkgdir(RingGrids), "Artifacts.toml")
    binding_name = RingGrids.asset_binding_name(LSM_PATH)
    hash = Pkg.Artifacts.artifact_hash(binding_name, artifact_toml)
    local_path = joinpath(Pkg.Artifacts.artifact_path(hash), basename(LSM_PATH))

    # load the same file locally
    data_local = get_asset(local_path; from_assets = false, name = "lsm", FileFormat = NCDataset)
    @test data_local isa Array
    @test data_local == data_remote
end

@testset "get_asset: Interpolation of a local NetCDF file" begin
    mktempdir() do dir
        path = joinpath(dir, "latitude.nc")
        source_grid = FullClenshawGrid(4)
        latitudes = Float32[lat for lon in get_lond(source_grid), lat in get_latd(source_grid)]
        NCDataset(path, "c") do ds
            defDim(ds, "lon", size(latitudes, 1))
            defDim(ds, "lat", size(latitudes, 2))
            defVar(ds, "field", Float32, ("lon", "lat"))[:, :] = latitudes
        end

        # A field linear in latitude interpolates to the target latitudes.
        target_grid = FullGaussianGrid(2)
        field = get_asset(
            path; from_assets = false, name = "field", ArrayType = FullClenshawField,
            FileFormat = NCDataset, output_grid = target_grid
        )
        _, expected_latitudes = get_londlatds(target_grid)
        @test field.grid == target_grid
        @test size(field) == size(expected_latitudes)
        @test field.data ≈ Float32.(expected_latitudes)
    end
end

@testset "get_asset: Nonexistent variable name (NCDatasets)" begin
    @test_throws ErrorException get_asset(
        LSM_PATH; name = "nonexistent_var", FileFormat = NCDataset
    )
end

@testset "get_asset: Interpolation to output_grid (NCDatasets)" begin
    # use orography (Float32) which is on a FullGaussianGrid
    oro_path = joinpath("data", "boundary_conditions", "orography.nc")
    output_grid = FullGaussianGrid(16)
    data = get_asset(
        oro_path; name = "orog", ArrayType = FullGaussianField,
        FileFormat = NCDataset, output_grid = output_grid
    )
    @test data isa FullGaussianField
    @test RingGrids.get_nlat_half(data.grid) == 16
    @test length(data) > 0
end
