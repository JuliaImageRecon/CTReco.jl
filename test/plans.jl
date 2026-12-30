@testitem "Plans: fdk" tags = [:plans] begin
  g = circular_cone_beam(; angles=range(0, 2pi, 25)[1:24], dso=60, dsd=100, nu=24, nv=12, du=1.2)
  grid = (; recoSize=(16, 16, 8), spacing=(1, 1, 1), center=(0, 0, 0))
  image = GridGeometry((16, 16, 8); center=(0, 0, 0), space=CTScanner())
  y = rand(Float32, datasize(g))
  data = CTScan(y, g)
  reference = FDK(image, g) * y
  x = reconstruct("fdk", data; grid...)
  @test Tomograms.dims(x) == (:x, :y, :z)[1:ndims(x)]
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
  # the FDK plan of the algorithm is computed once for the scan, and again for another element type
  @test cacheinfo(algo, :FDK).hits == 1
  reconstruct(algo, CTScan(Float64.(y), g))
  @test cacheinfo(algo, :FDK).misses == 2
  # the algorithm without a plan
  direct = AnalyticReconstruction(; reconstruction=FDKParameters(; grid=ImageGridParameters(; grid...)))
  @test parent(reconstruct(direct, data)) == reference
  # intensities need a flat field; the FDK step alone takes line integrals only
  @test_throws ArgumentError reconstruct("fdk", CTScan(y, g; kind=Intensities()); grid...)
  step = FDKParameters(; grid=ImageGridParameters(; grid...))
  @test_throws ArgumentError step(AnalyticReconstruction, CTScan(y, g; kind=Intensities()))
  # wrong settings of the filter are found by build, with their paths
  err = try build(CTRecoPlan("fdk"; grid..., window=:hanning, cutoff=2)) catch e; e end
  @test err isa PlanErrors && [e.path for e in err.errors] == ["reconstruction.window", "reconstruction.cutoff"]
  # the FDK step in another algorithm
  @test parent(step(IterativeReconstruction, data)) == reference
end

@testitem "Plans: files and modules" tags = [:plans] begin
  @test "fdk" in CTRecoPlans()
  @test testplans(CT())
  @test_throws ArgumentError CTRecoPlan("nonexistent")
  # keywords reach the default steps of the preprocessing
  for name in ("fbp", "fdk", "iterative", "ossart", "sart", "sirt")
    @test (@test_logs CTRecoPlan(name; scale=2.0)).preprocessing.flat.scale == 2.0
  end
  # a folder of plans of one's own is searched first
  dir = mktempdir()
  cp(joinpath(pkgdir(CTReco), "reconstructions", "fdk.toml"), joinpath(dir, "ownfdk.toml"))
  addplans!(CT(), dir)
  @test "ownfdk" in CTRecoPlans()
  @test CTRecoPlan("ownfdk") isa RecoPlan{<:AnalyticReconstruction}
  # every plan has a form, and its settings with choices start with one of them
  @test getproperty.(CTRecoForms(), :name)[end-5:end] == ["fbp", "fdk", "iterative", "ossart", "sart", "sirt"]
  for name in ("fbp", "fdk", "iterative", "ossart", "sart", "sirt")
    form = CTRecoForm(name; recoSize=(8, 8))
    @test build(form) isa CTReco.AbstractCTRecoAlgorithm
    @test all(e -> isempty(e.choices) || !isnothing(AbstractImageReconstruction.choice(form, e.key)), form)
    @test all(e -> !isnothing(e.help), form)
  end
  # a choice of the preprocessing has settings of its own
  form = CTRecoForm("fdk"; recoSize=(8, 8, 4), dark="constant", darkValue=100, flat="constant", flatValue=1e5)
  pre = build(form).preprocessing
  @test pre.dark.value == 100 && pre.flat.value == 1e5 && !haskey(form, :scale)
  @test_throws PlanError form.window = "Han"
  # the solvers, each with its own settings, or a spec with keywords for its options
  form = CTRecoForm("iterative"; recoSize=(8, 8), solver="ADMM", iterations=7, rho=0.2)
  @test build(form).solverParams.solver == ADMMSpec(; iterations=7, rho=0.2)
  form.solver = "FISTA"
  # a penalty parameter is no step size, but the iterations are kept
  @test ismissing(form.rho) && form.iterations == 7
  form.rho = 0.5
  @test build(form).solverParams.solver == FISTASpec(; iterations=7, rho=0.5)
  # the shorthands for forms
  form = RecoForm(CTRecoPlan("ossart"), [FormEntry(:iterations, "solverParams.solver.iterations")]; label = "Own")
  saveForm(joinpath(dir, "ownform.toml"), form, CT())
  @test "ownform" in getproperty.(CTRecoForms(), :name)
  @test CTRecoForm("ownform"; iterations = 3).iterations == 3
  # a plan file given by its path
  @test CTRecoPlan(joinpath(dir, "ownfdk.toml")) isa RecoPlan
end

@testitem "Plans: values saved and loaded" tags = [:plans] begin
  using CTReco.RegularizedLeastSquares: MeasurementBasedNormalization, NoNormalization, SystemMatrixBasedNormalization
  # every value is saved, loaded with its exact type and saved again to the same file
  function roundtrip(plan)
    text = sprint(io -> savePlan(io, plan, CT()))
    loaded = loadPlan(IOBuffer(text), CT())
    @test sprint(io -> savePlan(io, loaded, CT())) == text
    loaded
  end
  # the version of the parameters in the header, not that of a package: the same for modalities of other packages
  struct OwnCT <: AbstractCTModality end
  @test AbstractImageReconstruction.planversion(OwnCT()) == AbstractImageReconstruction.planversion(CT()) == v"0.1"
  @test occursin("version = \"0.1.0\"", sprint(io -> savePlan(io, CTRecoPlan("fdk"), CT())))
  for window in (:ramp, CTReco.fdk), redundancy in (FullScan(), ParkerWeights()),
      launch in (DefaultLaunch(), TunedLaunch(), TunedLaunch(; maxbufferMB=64), CustomLaunch(; voxels=4),
                 CustomLaunch(; forwardprojection=:blocks, backprojection=:rays, bufferMB=0.5, tile=[8, 1, 8]))
    loaded = roundtrip(CTRecoPlan("fdk"; window, redundancy, launch)).reconstruction
    @test loaded.window === window && loaded.redundancy === redundancy
    @test typeof(build(loaded.launch)) === typeof(launch)
    @test all(name -> getproperty(loaded.launch, name) == getproperty(launch, name), fieldnames(typeof(launch)))
  end
  for space in (CTScanner(), DefaultSpace(), LPS(), RAS(), nothing)
    @test roundtrip(CTRecoPlan("fdk"; recoSize=(8, 8, 4), space)).reconstruction.grid.space === space
  end
  penalties = [TV(1e-3), L2(0.1), L1(0.5f0)]
  constraints = [PositiveProjection(), RealProjection()]
  for normalizeReg in (NoNormalization(), MeasurementBasedNormalization(), SystemMatrixBasedNormalization())
    loaded = roundtrip(CTRecoPlan("iterative"; penalties, constraints, solver=FISTASpec(; normalizeReg))).solverParams
    @test map(typeof, loaded.regParams.penalties) == map(typeof, penalties) && loaded.regParams.penalties == penalties
    @test map(typeof, loaded.regParams.constraints) == map(typeof, constraints)
    @test build(loaded.solver) == FISTASpec(; normalizeReg)
  end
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
  # both fields of a calibration measurement, a type with only these functions
  struct Calibration <: AbstractCTData
    dark::Matrix{Float64}
    flat::Union{Matrix{Float64},Nothing}
  end
  CTReco.darkfield(c::Calibration) = c.dark
  CTReco.flatfield(c::Calibration) = c.flat
  data = CTScan(intensities, g; kind=Intensities())
  scan = Calibration(dark, fill(1010.0, 24, 1))
  @test parent(reconstruct("fbp", data; grid..., darkScan=scan, flatScan=scan)) ≈ reference
  @test_throws DimensionMismatch reconstruct("fbp", data; grid..., darkScan=Calibration(dark[1:3, :], nothing), flatScan=scan)
  @test_throws "no flat field" reconstruct("fbp", data; grid..., flatScan=Calibration(dark, nothing))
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

@testitem "Plans: help" tags = [:plans] begin
  text(args...) = sprint(show, MIME"text/plain"(), CTReco.help(args...))
  for name in ("fbp", "fdk", "iterative", "sirt", "sart", "ossart")
    @test occursin("recoSize = missing (required)", text(name))
  end
  @test occursin("\"ADMM\"", text("iterative", :solver)) && text(CTRecoForm("fdk"), :window) == text("fdk", :window)
end

@testitem "Plans: launch" tags = [:plans, :gpu] setup = [Backends] begin
  g = circular_cone_beam(; angles=range(0, 2pi, 25)[1:24], dso=60, dsd=100, nu=24, nv=12, du=1.2)
  grid = (; recoSize=(16, 16, 8), spacing=(1, 1, 1), center=(0, 0, 0))
  data = CTScan(rand(Float32, datasize(g)), g)
  # the parameters as the LaunchConfig of the projector
  ray = CustomLaunch(; forwardprojection=:blocks, backprojection=:rays, bufferMB=0.5, tile=[4, 2])
  config(launch; kwargs...) =
    ProjectorParameters(; grid=ImageGridParameters(; grid...), launch, kwargs...)(IterativeReconstruction, data).launch
  @test isnothing(config(DefaultLaunch()))
  @test config(ray) == LaunchConfig(; forwardprojection=:blocks, backprojection=:rays, buffersize=2^19, layout=(4, 2))
  @test config(CustomLaunch()) == LaunchConfig()
  @test config(CustomLaunch(; tile=[])) == LaunchConfig(; layout=())
  @test config(CustomLaunch(; voxels=4); projector=VoxelDrivenProjector) == LaunchConfig(; layout=(4,))
  # invalid settings, and settings of the other kind of projector
  @test_throws "must be :auto, :rays or :blocks" CustomLaunch(; forwardprojection=:voxels)
  @test_throws "not used" CustomLaunch(; forwardprojection=:rays, backprojection=:rays, bufferMB=1)
  @test_throws "tile" CustomLaunch(; tile=[8])
  @test_throws "positive" TunedLaunch(; maxbufferMB=0)
  @test_throws "positive" CustomLaunch(; voxels=0)
  @test_throws "takes voxels" config(ray; projector=VoxelDrivenProjector)
  @test_throws "takes tile" config(CustomLaunch(; voxels=4))
  @test_throws "takes voxels" reconstruct("fdk", data; grid..., launch=ray)
  # the forms
  form = CTRecoForm("fdk"; grid..., launch="custom", voxels=4)
  @test build(RecoPlan(form)).reconstruction.launch == CustomLaunch(; voxels=4)
  form = CTRecoForm("ossart"; grid..., launch="tuned", maxbufferMB=64)
  @test build(RecoPlan(form)).projection.projection.launch == TunedLaunch(; maxbufferMB=64)
  form = CTRecoForm("iterative"; grid..., launch="custom", forwardprojection="blocks", bufferMB=0.5)
  @test build(RecoPlan(form)).projection.launch == CustomLaunch(; forwardprojection=:blocks, bufferMB=0.5)
  # one form for all projectors
  form = CTRecoForm("ossart"; grid..., launch="custom", projector="voxel", voxels=4, iterations=1)
  @test parent(reconstruct(build(RecoPlan(form)), data)) isa Array{Float32,3}
  # algorithms of one plan and its copies measure once for the same scan and grid, and again for another grid
  for (name, launch) in (("fdk", TunedLaunch()), ("iterative", TunedLaunch(; maxbufferMB=1)))
    plan = CTRecoPlan(name; grid..., launch)
    reference = parent(reconstruct(name, data; grid...))
    for _ in 1:2
      @test parent(reconstruct(build(copy(plan)), data)) ≈ reference
    end
    @test cacheinfo(plan, :launch).misses == 1
    setAll!(plan, :recoSize, (12, 12, 8))
    reconstruct(build(plan), data)
    @test cacheinfo(plan, :launch).misses == 2
  end
  for arrayType in arrayTypes
    # the launch distributes the work over the threads: the image is the same up to the order of the sums
    for (plan, kwargs, launches) in (
        ("fdk", (;), (CustomLaunch(; voxels=1), CustomLaunch(; voxels=4), TunedLaunch())),
        ("iterative", (; iterations=2), (CustomLaunch(; tile=[]), ray, TunedLaunch())),
        ("ossart", (; iterations=2, subsets=4), (CustomLaunch(; tile=[]), ray)))
      reference = parent(reconstruct(plan, data; grid..., kwargs..., arrayType))
      for launch in launches
        @test parent(reconstruct(plan, data; grid..., kwargs..., arrayType, launch)) ≈ reference
      end
    end
  end
  # only the listed types are saved: not a space of another package
  struct OwnSpace <: Tomograms.AbstractSpace end
  @test_throws ArgumentError savePlan(IOBuffer(), CTRecoPlan("fdk"; recoSize=(8, 8, 4), space=OwnSpace()), CT())
end
