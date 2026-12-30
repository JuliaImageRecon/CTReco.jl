# AbstractImageReconstruction.jl, which CTReco reexports, exports loadListener and plan_sweep without
# defining them, and the put! of its algorithms, put!(algo, inputs...), is ambiguous with the put! of
# ThreadPools.jl, put!(fn, pool, args...). Both are excluded; all other names and methods are tested.
@testitem "Aqua" tags = [:aqua] begin
  using Aqua
  Aqua.test_all(CTReco; ambiguities=(exclude=[Base.put!],), undefined_exports=false)
  undefined = filter(name -> !isdefined(CTReco, name), names(CTReco))
  @test issubset(undefined, [:loadListener, :plan_sweep])
end

@testitem "Names of the packages below" tags = [:aqua] begin
  using CTReco: AbstractImageReconstruction, CTOperators, TomographicProblems, Tomograms
  # loading CTReco is enough: everything exported there is exported here
  for m in (AbstractImageReconstruction, CTOperators, TomographicProblems, Tomograms)
    @test all(name -> Base.isexported(CTReco, name), filter(name -> Base.isexported(m, name), names(m)))
  end
  @test CTReco.tune === CTOperators.tune
end
