@testitem "Plans: fdk" tags = [:plans] begin
  g = circular_cone_beam(; angles=range(0, 2pi, 25)[1:24], dso=60, dsd=100, nu=24, nv=12, du=1.2)
  image = GridGeometry((16, 16, 8); center=(0, 0, 0))
  y = rand(Float32, datasize(g))
  data = CTScan(y, g)
  reference = FDK(image, g) * y
  x = reconstruct("fdk", data; image)
  @test x isa Tomogram && geometry(x) == image && parent(x) == reference
  # the keywords of FDK as parameters
  x = reconstruct("fdk", data; image, window=:ramp, redundancy=ParkerWeights(), elementtype=Float64)
  @test eltype(x) == Float64 && parent(x) == FDK(image, g; window=:ramp, redundancy=ParkerWeights(), eltype=Float64) * y
  # the plan, built and applied twice
  algo = build(ctreco_plan("fdk"; image))
  @test algo isa AnalyticReconstruction && parent(reconstruct(algo, data)) == reference
  @test parent(reconstruct(algo, data)) == reference
  # intensities need a flat field or the flux; the FDK step alone takes line integrals only
  @test_throws ArgumentError reconstruct("fdk", CTScan(y, g; kind=Intensities()); image)
  @test_throws ArgumentError FDKParameters(; image)(AnalyticReconstruction, CTScan(y, g; kind=Intensities()))
end

@testitem "Plans: files and modules" tags = [:plans] begin
  @test "fdk" in plan_list()
  @test any(endswith(joinpath("reco_plans", "fdk.toml")), plan_list(; full=true))
  @test_throws ArgumentError ctreco_plan("nonexistent")
  # a folder of plans of one's own is searched first
  dir = mktempdir()
  cp(joinpath(pkgdir(CTReco), "reco_plans", "fdk.toml"), joinpath(dir, "ownfdk.toml"))
  add_plan_path(dir)
  add_plan_path(dir)
  @test count(==(dir), plan_paths()) == 1 && first(plan_paths()) == dir
  @test "ownfdk" in plan_list()
  @test ctreco_plan("ownfdk") isa RecoPlan
  # a plan file given by its path
  @test ctreco_plan(joinpath(dir, "ownfdk.toml")) isa RecoPlan
  add_plan_module(Base)
  @test Base in plan_modules()
end

@testitem "Plans: preprocessing" tags = [:plans] begin
  g = parallel_beam(; angles=range(0, pi, 31)[1:30], nu=24, nv=1, du=1.0)
  image = GridGeometry((16, 16); center=(0, 0))
  y = rand(datasize(g)...)
  reference = parent(reconstruct("fbp", CTScan(y, g); image, elementtype=Float64))
  @test reference == FDK(image, g; eltype=Float64) * y
  # intensities with a flat field (of the detector) and a dark field
  dark = fill(10.0, 24, 1)
  intensities = 1000 .* exp.(-y) .+ dark
  data = CTScan(intensities, g; kind=Intensities(), flatfield=fill(1010.0, 24, 1), darkfield=dark)
  @test parent(reconstruct("fbp", data; image, elementtype=Float64)) ≈ reference
  # the flux replaces the flat field
  data = CTScan(1000 .* exp.(-y), g; kind=Intensities())
  @test parent(reconstruct("fbp", data; image, elementtype=Float64, flux=1000.0)) ≈ reference
  @test_throws ArgumentError reconstruct("fbp", data; image)
  # cells without counts are cut at the floor
  pre = LineIntegralParameters(; flux=1000.0, floor=1e-3)
  counts = copy(projections(data))
  counts[1] = 0
  converted = pre(AnalyticReconstruction, CTScan(counts, g; kind=Intensities()))
  @test datakind(converted) === LineIntegrals() && projections(converted)[1] ≈ -log(1e-3)
  @test pre(AnalyticReconstruction, CTScan(y, g)) isa CTScan{<:Any,<:Any,LineIntegrals}
end
