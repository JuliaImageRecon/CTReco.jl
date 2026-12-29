# Writes the forms of the plans in this folder: `julia --project reconstructions/forms.jl`. The plans stay as they are in the
# files. Settings without a help text take the docstring of their parameter.
using CTReco
using CTReco.RegularizedLeastSquares: NoNormalization, MeasurementBasedNormalization

sub(plan, entries...; help=nothing) = RecoForm(plan, collect(FormEntry, entries); help)

solverplan(T; options...) = RecoPlan(T; normalizeReg=NoNormalization(), options...)

# The settings of the solvers with their usual texts. `setting(name; label, help, ...)` changes them for one solver.
const ADVANCED = "Advanced solver options"
const SETTINGS = (
  iterations=(label="Iterations", limits=(1, 1000), group="Solver"),
  relaxation=(label="Relaxation", limits=(0.01, 1.99), group="Solver"),
  subsets=(label="Subsets", group="Solver"),
  rho=(label="Step size", group="Solver"),
  restart=(label="Restart", group="Solver", choices=["none" => :none, "gradient" => :gradient]),
  iterationsInner=(label="Inner iterations", limits=(1, 1000), group="Solver"),
  iterationsCG=(label="Inner CG iterations", limits=(1, 1000), group="Solver"),
  # not SystemMatrixBasedNormalization, which needs the rows of the operator
  normalizeReg=(label="Penalty scaling", group=ADVANCED,
                choices=["none" => NoNormalization(), "measurement" => MeasurementBasedNormalization()]),
  vary_rho=(label="Penalty adaptation", group=ADVANCED, choices=["none" => :none, "balance" => :balance, "PnP" => :PnP]),
  theta=(label="Acceleration start", group=ADVANCED),
  sigma_fac=(label="Momentum factor", limits=(0, 1), group=ADVANCED),
  relTol=(label="Relative tolerance", group=ADVANCED),
  absTol=(label="Absolute tolerance", group=ADVANCED),
  tolInner=(label="Inner CG tolerance", group=ADVANCED))
setting(name; prefix="", texts...) = FormEntry(name, "$prefix$name"; SETTINGS[name]..., texts...)
settings(names...; kwargs...) = [setting(name; kwargs...) for name in names]

function preprocessing(plan)
  pre = plan.preprocessing
  dark = FormEntry(:dark, "preprocessing.dark"; label="Dark field", group="Preprocessing",
    choices=["measured" => sub(pre.dark, FormEntry(:darkScan, "scan"; label="Dark field scan");
                               help="The dark field of the data or of a separate measurement."),
             "constant" => sub(RecoPlan(ConstantDarkField), FormEntry(:darkValue, "value"; label="Dark value"); help="One value for all detector cells."),
             "none" => sub(RecoPlan(NoDarkField); help="No correction.")])
  flat = FormEntry(:flat, "preprocessing.flat"; label="Flat field", group="Preprocessing",
    choices=["measured" => sub(pre.flat, FormEntry(:flatScan, "scan"; label="Flat field scan"),
                               FormEntry(:scale; label="Scale");
                               help="The flat field of the data or of a separate measurement."),
             "constant" => sub(RecoPlan(ConstantFlatField), FormEntry(:flatValue, "value"; label="Flat value"); help="One value for all detector cells.")])
  drift = FormEntry(:drift, "preprocessing.drift"; label="Drift correction", group="Preprocessing",
    choices=["none" => sub(pre.drift; help="No correction."),
             "reference" => sub(RecoPlan(ReferenceCells), FormEntry(:columns; label="Columns"),
                                FormEntry(:rows; label="Rows"); help="Uses detector cells next to the object.")])
  [dark, flat, drift]
end
grid(path) = [
  FormEntry(:recoSize, "$path.recoSize"; label="Image size", unit="voxels", group="Image"),
  FormEntry(:fov, "$path.fov"; label="Field of view", group="Image"),
  FormEntry(:spacing, "$path.spacing"; label="Voxel size", group="Image"),
  FormEntry(:center, "$path.center"; label="Center", group="Image")]
device(path) = FormEntry(:arrayType, "$path.arrayType"; label="Device", group="Computation")
function launch(plan, path, tuned, custom)
  plan.launch = RecoPlan(DefaultLaunch)
  FormEntry(:launch, "$path.launch"; label="Launch", group="Computation", choices=[
    "default" => sub(plan.launch; help="The rules of CTOperators.jl for the device and the scan."),
    "tuned" => sub(RecoPlan(TunedLaunch), tuned...; help="Measures the fastest setting before the first reconstruction."),
    "custom" => custom])
end

function analytic(plan)
  [FormEntry(:window, "reconstruction.window"; label="Filter window", group="Filter",
     choices=["none" => :ramp, "Shepp-Logan" => :shepplogan, "cosine" => :cosine, "Hamming" => :hamming, "Hann" => :hann]),
   FormEntry(:cutoff, "reconstruction.cutoff"; label="Cutoff frequency", group="Filter", limits=(0.01, 1)),
   FormEntry(:redundancy, "reconstruction.redundancy"; label="Scan range", group="Filter",
     choices=["full" => FullScan(), "short" => ParkerWeights()]),
   grid("reconstruction.grid")..., preprocessing(plan)..., device("reconstruction"),
   launch(plan.reconstruction, "reconstruction", [],
          sub(RecoPlan(CustomLaunch), FormEntry(:voxels; label="Voxels per thread"); help="Settings for the back projection."))]
end
function iterative(name, plan)
  solver = plan.solverParams.solver
  solver.normalizeReg = NoNormalization()
  projection = name == "iterative" ? "projection" : "projection.projection"
  entries = if name == "iterative"
    penalty = setting(:rho; label="Penalty parameter")
    tolerances = settings(:relTol, :absTol, :tolInner)
    [FormEntry(:solver, "solverParams.solver"; label="Solver", group="Solver", choices=[
      "CGNR" => sub(solver, settings(:iterations, :normalizeReg, :relTol)...;
        help="Conjugate gradients, fast without penalties. Takes only L2 penalties."),
      "FISTA" => sub(solverplan(FISTASpec; restart=:none),
        settings(:iterations, :rho, :restart, :normalizeReg, :theta, :relTol)...;
        help="Accelerated gradient steps, for one penalty."),
      "OptISTA" => sub(solverplan(OptISTASpec), settings(:iterations, :rho, :normalizeReg, :theta, :relTol)...;
        help="A variant of FISTA with optimized steps."),
      "POGM" => sub(solverplan(POGMSpec; restart=:none),
        settings(:iterations, :rho, :restart, :normalizeReg, :theta, :sigma_fac, :relTol)...;
        help="A variant of FISTA that often needs fewer iterations."),
      "ADMM" => sub(solverplan(ADMMSpec; vary_rho=:none), setting(:iterations), penalty,
        settings(:iterationsCG, :normalizeReg, :vary_rho)..., tolerances...;
        help="Splits the problem, for several penalties."),
      "SplitBregman" => sub(solverplan(SplitBregmanSpec), settings(:iterations, :iterationsInner)..., penalty,
        settings(:iterationsCG, :normalizeReg)..., tolerances...;
        help="Splits the problem like ADMM, with an additional loop."),
      "OSSART" => sub(solverplan(OSSARTSpec), settings(:iterations, :relaxation, :normalizeReg)...;
        help="Weighted corrections of the image with all views, like the plan SIRT.")])]
  else
    subsets = name == "ossart" ? settings(:subsets; prefix="projection.") : FormEntry[]
    [settings(:iterations, :relaxation, :normalizeReg; prefix="solverParams.solver."); subsets]
  end
  regularization = [
    FormEntry(:penalties, "solverParams.regParams.penalties"; label="Penalties", group="Regularization"),
    FormEntry(:enforcePositive, "solverParams.regParams.constraints.enforcePositive"; label="Positive values", group="Regularization")]
  projector = FormEntry(:projector, "$projection.projector"; label="Projector", group="Computation",
    choices=["Joseph" => JosephProjector, "Siddon" => SiddonProjector, "distance" => DistanceDrivenProjector, "voxel" => VoxelDrivenProjector])
  custom = sub(RecoPlan(CustomLaunch; forwardprojection=:auto, backprojection=:auto),
    FormEntry(:forwardprojection; label="Forward projection", choices=["automatic" => :auto, "rays" => :rays, "blocks" => :blocks]),
    FormEntry(:backprojection; label="Back projection", choices=["automatic" => :auto, "rays" => :rays, "voxels" => :voxels]),
    FormEntry(:bufferMB; label="Buffer", unit="MB"),
    FormEntry(:tile; label="Rays per tile", group="Advanced computation options"),
    FormEntry(:voxels; label="Voxels per thread", group="Advanced computation options");
    help="Settings for the projector.")
  projecting = name == "iterative" ? plan.projection : plan.projection.projection
  [entries; regularization; grid("$projection.grid"); preprocessing(plan); projector; device(projection);
   launch(projecting, projection, [FormEntry(:maxbufferMB; label="Largest buffer", unit="MB")], custom)]
end
TEXTS = Dict(
  "fbp" => ("Filtered back projection", "Fast reconstruction of parallel-beam scans in one pass."),
  "fdk" => ("FDK", "Fast reconstruction of circular cone-beam scans in one pass."),
  "iterative" => ("Iterative reconstruction", "Fits the image to the data step by step, for any scan geometry."),
  "ossart" => ("OS-SART", "Iterative reconstruction with groups of views, faster than SIRT."),
  "sart" => ("SART", "Iterative reconstruction that uses the views one after the other."),
  "sirt" => ("SIRT", "Iterative reconstruction that uses all views in each step, slow with little noise."))
for (name, (label, help)) in TEXTS
  file = joinpath(@__DIR__, "$name.toml")
  plan = loadPlan(file, CT())
  entries = name in ("fbp", "fdk") ? analytic(plan) : iterative(name, plan)
  saveForm(file, RecoForm(plan, entries; label, help), CT())
end
