@testitem "Plans: fdk" tags = [:plans] begin
  g = circular_cone_beam(; angles=range(0, 2pi, 25)[1:24], dso=60, dsd=100, nu=24, nv=12, du=1.2)
  grid = (; recoSize=(16, 16, 8), spacing=(1, 1, 1), center=(0, 0, 0))
  image = GridGeometry((16, 16, 8); center=(0, 0, 0), space=CTScanner())
  y = rand(Float32, datasize(g))
  data = CTScan(y, g)
  reference = FDK(image, g) * y
  x = reconstruct("fdk", data; grid...)
  @test x isa Tomogram && geometry(x) == image && parent(x) == reference
  # the keywords of FDK as parameters
  x = reconstruct("fdk", data; grid..., window=:ramp, redundancy=ParkerWeights())
  @test parent(x) == FDK(image, g; window=:ramp, redundancy=ParkerWeights()) * y
  # the element type of the data
  x = reconstruct("fdk", CTScan(Float64.(y), g); grid...)
  @test eltype(x) == Float64 && parent(x) == FDK(image, g; eltype=Float64) * Float64.(y)
  # the plan, built and applied twice
  algo = build(CTRecoPlan("fdk"; grid...))
  @test algo isa AnalyticReconstruction && parent(reconstruct(algo, data)) == reference
  @test parent(reconstruct(algo, data)) == reference
  # intensities need a flat field; the FDK step alone takes line integrals only
  @test_throws ArgumentError reconstruct("fdk", CTScan(y, g; kind=Intensities()); grid...)
  step = FDKParameters(; grid=ImageGridParameters(; grid...))
  @test_throws ArgumentError step(AnalyticReconstruction, CTScan(y, g; kind=Intensities()))
  # the FDK step in another algorithm
  @test parent(step(IterativeReconstruction, data)) == reference
end

@testitem "Plans: files and modules" tags = [:plans] begin
  @test "fdk" in CTReco.getRecoPlanList()
  @test any(endswith(joinpath("reco_plans", "fdk.toml")), CTReco.getRecoPlanList(; full=true))
  @test_throws ArgumentError CTRecoPlan("nonexistent")
  # a folder of plans of one's own is searched first
  dir = mktempdir()
  cp(joinpath(pkgdir(CTReco), "reco_plans", "fdk.toml"), joinpath(dir, "ownfdk.toml"))
  CTReco.addRecoPlanPath(dir)
  CTReco.addRecoPlanPath(dir)
  @test count(==(dir), CTReco.recoPlanPaths) == 1 && first(CTReco.recoPlanPaths) == dir
  @test "ownfdk" in CTReco.getRecoPlanList()
  @test CTRecoPlan("ownfdk") isa RecoPlan
  # a plan file given by its path
  @test CTRecoPlan(joinpath(dir, "ownfdk.toml")) isa RecoPlan
  CTReco.addRecoPlanModule(Base)
  @test Base in CTReco.getRecoPlanModules()
end

@testitem "Plans: preprocessing" tags = [:plans] begin
  g = parallel_beam(; angles=range(0, pi, 31)[1:30], nu=24, nv=1, du=1.0)
  grid = (; recoSize=(16, 16), spacing=(1, 1), center=(0, 0))
  image = GridGeometry((16, 16); center=(0, 0), space=CTScanner())
  y = rand(datasize(g)...)
  reference = parent(reconstruct("fbp", CTScan(y, g); grid...))
  @test reference == FDK(image, g; eltype=Float64) * y
  # intensities with a flat field (of the detector) and a dark field
  dark = fill(10.0, 24, 1)
  intensities = 1000 .* exp.(-y) .+ dark
  data = CTScan(intensities, g; kind=Intensities(), flatfield=fill(1010.0, 24, 1), darkfield=dark)
  @test parent(reconstruct("fbp", data; grid...)) ≈ reference
  # the dark field of raw counts, as integers
  data = CTScan(round.(Int, 1000 .* intensities), g; kind=Intensities(), flatfield=fill(1010000, 24, 1),
                darkfield=fill(10000, 24, 1))
  @test parent(reconstruct("fbp", data; grid...)) ≈ reference rtol = 1e-5
  # a known offset instead of the dark field, or none
  data = CTScan(intensities, g; kind=Intensities(), flatfield=fill(1010.0, 24, 1))
  @test parent(reconstruct("fbp", data; grid..., dark=ConstantDarkField(10.0))) ≈ reference
  data = CTScan(1000 .* exp.(-y), g; kind=Intensities(), flatfield=fill(1000.0, 24, 1), darkfield=dark)
  @test parent(reconstruct("fbp", data; grid..., dark=NoDarkField())) ≈ reference
  # an air scan at half the exposure
  data = CTScan(intensities, g; kind=Intensities(), flatfield=fill(510.0, 24, 1), darkfield=dark)
  @test parent(reconstruct("fbp", data; grid..., flat=FlatField(; scale=2.0))) ≈ reference
  # a constant flat field instead of the data's; without either, an error
  data = CTScan(1000 .* exp.(-y), g; kind=Intensities())
  @test parent(reconstruct("fbp", data; grid..., flat=ConstantFlatField(1000.0))) ≈ reference
  @test_throws ArgumentError reconstruct("fbp", data; grid...)
  # a constant flat field with the dark field of the data
  data = CTScan(intensities, g; kind=Intensities(), darkfield=dark)
  @test parent(reconstruct("fbp", data; grid..., flat=ConstantFlatField(1010.0))) ≈ reference
  # a tube output that drifts from view to view, seen by the columns at the edge of the detector,
  # where the object has no attenuation
  edge = copy(y)
  edge[[1, 2, 23, 24], :, :] .= 0
  reference = parent(reconstruct("fbp", CTScan(edge, g); grid...))
  drift = reshape(range(0.8, 1.2, 30), 1, 1, 30)
  data = CTScan(1000 .* drift .* exp.(-edge), g; kind=Intensities(), flatfield=fill(1000.0, 24, 1))
  @test parent(reconstruct("fbp", data; grid..., drift=ReferenceCells(; columns=[1, 2, 23, 24]))) ≈ reference
  @test !(parent(reconstruct("fbp", data; grid...)) ≈ reference)
  # cells without counts are cut at the floor
  pre = LineIntegralParameters(; flat=ConstantFlatField(1000.0), floor=1e-3)
  counts = 1000 .* exp.(-y)
  counts[1] = 0
  converted = pre(AnalyticReconstruction, CTScan(counts, g; kind=Intensities()))
  @test datakind(converted) === LineIntegrals() && projections(converted)[1] ≈ -log(1e-3)
  unchanged = CTScan(y, g)
  @test pre(AnalyticReconstruction, unchanged) === unchanged
end

@testitem "Plans: launch" tags = [:plans, :gpu] setup = [Backends] begin
  g = circular_cone_beam(; angles=range(0, 2pi, 25)[1:24], dso=60, dsd=100, nu=24, nv=12, du=1.2)
  grid = (; recoSize=(16, 16, 8), spacing=(1, 1, 1), center=(0, 0, 0))
  data = CTScan(rand(Float32, datasize(g)), g)
  # the launch of the plan is the launch of the projector
  launch = LaunchConfig(; layout=(4, 2), workgroupsize=8)
  projection = ProjectorParameters(; grid=ImageGridParameters(; grid...), launch)
  @test projection(IterativeReconstruction, data).launch === launch
  for arrayType in arrayTypes
    # the launch distributes the work over the threads: the image is the same up to the order of the sums
    for (plan, kwargs, launches) in (
        ("fdk", (;), (LaunchConfig(; layout=()), LaunchConfig(; layout=(4,)), LaunchConfig(; workgroupsize=8))),
        ("iterative", (; iterations=2), (LaunchConfig(; layout=()), launch)),
        ("ossart", (; iterations=2, subsets=4), (LaunchConfig(; layout=()), launch)))
      reference = parent(reconstruct(plan, data; grid..., kwargs..., arrayType))
      for launch in launches
        @test parent(reconstruct(plan, data; grid..., kwargs..., arrayType, launch)) ≈ reference
      end
    end
    # a layout of another projector
    @test_throws ArgumentError reconstruct("fdk", data; grid..., arrayType, launch)
    @test_throws ArgumentError reconstruct("iterative", data; grid..., arrayType, launch=LaunchConfig(; layout=(4,)))
  end
end
