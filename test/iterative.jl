@testsnippet Blocks begin
  # a slice with two steps of attenuation, and its parallel-beam scan
  g = parallel_beam(; angles=range(0, pi, 61)[1:60], nu=48, nv=1, du=1.0)
  image = GridGeometry((32, 32); center=(0, 0))
  truth = zeros(Float32, 32, 32)
  truth[10:22, 12:24] .= 1
  truth[14:16, 15:18] .= 2
  y = JosephProjector(image, g) * truth
  data = CTScan(y, g)
  relerror(x) = sqrt(sum(abs2, parent(x) .- truth) / sum(abs2, truth))
end

@testitem "Iterative: plans" tags = [:iterative] setup = [Blocks] begin
  fbp = relerror(reconstruct("fbp", data; image))
  # with positivity, every plan improves on filtered back projection on noise-free data (measured:
  # fbp 0.23, iterative (CGNR, 10 iterations) 0.048, sirt 0.098, sart 0.026, ossart 0.045)
  for name in ("iterative", "sirt", "sart", "ossart")
    x = reconstruct(name, data; image, constraints=[PositiveProjection()])
    @test x isa Tomogram && geometry(x) == image && parent(x) isa Array{Float32}
    @test relerror(x) < fbp / 2
  end
  @test build(ctreco_plan("sart"; image)).parameter.projection.subsets === :views
  @test build(ctreco_plan("ossart"; image)).parameter.solverParams.solver === OSSARTSpec
  # parameters by name: the projector, the subsets, the solver, its options and the penalties
  @test relerror(reconstruct("ossart", data; image, subsets=6, iterations=20, projector=SiddonProjector)) < 0.1
  x = reconstruct("iterative", data; image, solver=FISTASpec, iterations=100, penalties=[TV(1e-3)],
                  constraints=[PositiveProjection()])
  @test relerror(x) < 0.02   # measured 0.0097
  # the element type of the data
  @test eltype(reconstruct("iterative", CTScan(Float64.(y), g); image)) == Float64
  @test_throws Exception reconstruct("iterative", data; image, iterations=0)
end

@testitem "Iterative: problem" tags = [:iterative] setup = [Blocks] begin
  # the data in the order of the rows of the operator, for any subsets
  for subsets in (1, 4, 7, :views)
    problem = ctproblem(image, g, y; subsets)
    term = problem.data
    @test size(problem.xdomain) == size(image)
    @test term.A * vec(truth) ≈ term.b
    @test (term.AHA === nothing) == (subsets != 1)
  end
  term = ctproblem(image, g, y; subsets=4).data
  @test length(term.A.ops) == 4 && term.A.rows[2] == 48*15+1:48*30
  @test CTReco.Iterative.viewsubsets(3, 7) == [1:3:7, 2:3:7, 3:3:7]
  @test_throws ArgumentError ctproblem(image, g, y; subsets=0)
  @test_throws ArgumentError ctproblem(image, g, y; subsets=61)
  @test_throws ArgumentError ctproblem(image, g, y; subsets=:rows)
  @test_throws DimensionMismatch ctproblem(image, g, y[1:end-1])
  # the problem as the step states it, which takes line integrals only
  algo = IterativeReconstruction
  @test ProjectorParameters(; image, subsets=4)(algo, data).data.b == term.b
  @test_throws ArgumentError ProjectorParameters(; image)(algo, CTScan(y, g; kind=Intensities()))
  # the solver, its options and the penalties
  solver = LeastSquaresParameters(; solver=FISTASpec, iterations=7, relaxation=0.5,
                                  regParams=RegularizationParameters(; penalties=[TV(0.1)]))
  spec, penalties, constraints = solver(algo)
  @test spec == FISTASpec(; iterations=7) && penalties == [TV(0.1)] && isempty(constraints)
  @test first(LeastSquaresParameters(; solver=OSSARTSpec, relaxation=0.5)(algo)) == OSSARTSpec(; relaxation=0.5)
  @test first(LeastSquaresParameters()(algo)) == CGNRSpec()
end

@testitem "Iterative: detector sampling" tags = [:iterative] setup = [Blocks] begin
  # the blocks of the subsets are the rows of the operator of all views: with random positions per
  # view, the data of the sampled operator are matched by every subset (sampling the subsets
  # instead would number their views anew and place the rays elsewhere)
  for (projector, detector) in ((JosephProjector, DetectorSampling(JitteredPoints(2, 1; seed=4))),
                                (SiddonProjector, DetectorSampling(RegularPoints(3, 1); weights=GaussianWeights(0.5))),
                                (VoxelDrivenProjector, DetectorSampling(RegularPoints(2, 1))))
    ys = sampled(projector(image, g); detector) * truth
    for subsets in (1, 4, :views)
      term = ctproblem(image, g, ys; projector, detector, subsets).data
      @test term.A * vec(truth) ≈ term.b
    end
  end
  @test ctproblem(image, g, y; detector=DetectorSampling(RegularPoints(2, 1))).data.A isa JosephProjector
  @test ctproblem(image, g, y; projector=VoxelDrivenProjector,
                  detector=DetectorSampling(RegularPoints(2, 1))).data.A isa SampleSum
  @test_throws ArgumentError ctproblem(image, g, y; projector=DistanceDrivenProjector,
                                       detector=DetectorSampling(RegularPoints(2, 1)))
  # as a parameter of the plans: data of cells with 4 rays, reconstructed with the same model
  # (measured 0.040; 0.071 with one ray per cell)
  detector = DetectorSampling(RegularPoints(4, 1))
  cells = CTScan(sampled(JosephProjector(image, g); detector) * truth, g)
  x = reconstruct("sart", cells; image, detector, constraints=[PositiveProjection()])
  @test relerror(x) < 0.05
  @test build(ctreco_plan("ossart"; image, detector)).parameter.projection.detector == detector
end

@testitem "Iterative: cone beam from intensities" tags = [:iterative] begin
  g = circular_cone_beam(; angles=range(0, 2pi, 41)[1:40], dso=60, dsd=100, nu=32, nv=16, du=1.5)
  image = GridGeometry((16, 16, 8); spacing=(1.5, 1.5, 1.5), center=(0, 0, 0))
  truth = zeros(Float32, 16, 16, 8)
  truth[5:12, 6:11, 3:6] .= 0.05f0
  y = JosephProjector(image, g) * truth
  x = reconstruct("ossart", CTScan(y, g); image, iterations=20)
  @test sqrt(sum(abs2, parent(x) .- truth) / sum(abs2, truth)) < 0.2
  # the same from intensities with a flat field
  counts = CTScan(1.0f4 .* exp.(-y), g; kind=Intensities(), flatfield=fill(1.0f4, 32, 16))
  @test parent(reconstruct("ossart", counts; image, iterations=20)) ≈ parent(x) rtol = 1e-3
end

@testitem "Iterative: devices" tags = [:iterative, :gpu] setup = [Backends, Blocks] begin
  # on the device against the CPU: the same steps, in another order of the sums
  for name in ("iterative", "ossart"), arrayType in arrayTypes
    reference = parent(reconstruct(name, data; image))
    x = reconstruct(name, data; image, arrayType)
    @test parent(x) isa Array{Float32}
    @test parent(x) ≈ reference rtol = 1e-4
  end
  detector = DetectorSampling(JitteredPoints(2, 1; seed=4))
  for arrayType in arrayTypes
    reference = parent(reconstruct("ossart", data; image, detector))
    @test parent(reconstruct("ossart", data; image, detector, arrayType)) ≈ reference rtol = 1e-4
  end
end
