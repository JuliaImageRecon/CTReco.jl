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
  # FDK needs line integrals
  @test_throws ArgumentError reconstruct("fdk", CTScan(y, g; kind=Intensities()); image)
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
