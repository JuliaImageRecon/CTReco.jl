# # What a CT Scanner Measures
#
# The reconstructions compute the attenuation of the object from line integrals. A scanner measures
# intensities. This page explains the steps between the two: why the logarithm is taken, what the
# dark and flat fields correct, why the corrections come before the logarithm, and how the noise of
# the counts carries over into the line integrals.

using CTReco, CairoMakie, Random

# ## Turning intensities into line integrals
#
# Along a ray, X-rays are attenuated exponentially: an object with attenuation coefficient `μ`
# leaves, of the intensity `I_0` that enters it,
#
# ```math
# I = I_0 \exp\left(-\int \mu \, \mathrm{d}s\right)
# ```
#
# (Beer-Lambert). The logarithm of the transmitted fraction is the line integral,
# `p = -log(I / I_0)`, and the line integrals are linear in the attenuation: the projectors of
# CTOperators.jl compute them. [From Intensities to Line Integrals](https://JuliaImageRecon.github.io/CTOperators.jl/dev/generated/explanation/intensities/)
# of CTOperators.jl explains what happens when a cell averages over rays of different line
# integrals, and where this law is only an approximation.
#
# ## What the detector adds
#
# A real detector cell does not count `I` itself:
#
# - **Offset**: its electronics add a signal `D` even without X-rays, the dark current. It is
#   measured with the tube off: the dark field.
# - **Gain**: every cell converts photons into a signal with its own efficiency, and the beam is not
#   equally bright across the detector. Both multiply the signal per cell. Together with the offset,
#   they are measured with the tube on and no object: the flat field `F`, also called the air scan.
# - **Drift**: the tube does not emit exactly the same intensity in every view. A change of the
#   tube output multiplies all cells of a view alike.
#
# With a cell signal `I = g I_0 \exp(-p) + D` (gain `g`) and the flat field `F = g I_0 + D`, the gain
# and the intensity cancel in
#
# ```math
# \frac{I - D}{F - D} = \exp(-p), \qquad p = -\log \frac{I - D}{F - D}.
# ```
#
# This is what [`LineIntegralParameters`](@ref) computes, with exchangeable steps for `D`, `F` and the
# drift ([Correct Dark Field, Flat Field and Drift](@ref)).
#
# ## Why the order of corrections matters
#
# The offset adds to the signal and the gain multiplies it, so the offset must be subtracted before
# dividing, and both before the logarithm. An error of the gain of a cell, left uncorrected, adds
# `-log g` to all line integrals of that cell, in every view: in a reconstruction, each such cell draws
# a ring about the rotation axis ([From Raw Intensities](@ref) shows them). A drift of the view adds
# the same amount to all line integrals of a view, which back projects as a band across the image.
#
# ## How noise grows with attenuation
#
# The number of photons a cell counts is random: Poisson distributed, with a variance equal to its
# expected value `N`. The logarithm carries this over into the line integral, with a standard
# deviation of about `1/√N`: the fewer photons arrive, the noisier the line integral. Behind a long
# path through dense material, `N = N_0 \exp(-p)` becomes small, and the noise grows exponentially with
# the line integral. The standard deviation of `p`, simulated with 10^4 counts for each line integral
# and `N_0 = 10^4` photons per cell without the object:

Random.seed!(2)
N0 = 1.0e4
p = range(0, 8, 33)
## Poisson counts: by multiplication of uniform numbers for small means, else normal
function poisson(λ)
  λ > 50 && return max(0, round(Int, λ + sqrt(λ) * randn()))
  k, t = 0, rand()
  while t > exp(-λ)
    k += 1
    t *= rand()
  end
  k
end
function noise(q)
  lines = [-log(max(poisson(N0 * exp(-q)), 1) / N0) for _ in 1:10^4]   # at least one count
  m = sum(lines) / length(lines)
  sqrt(sum(abs2, lines .- m) / (length(lines) - 1))
end
simulated = noise.(p)
fig = Figure(size=(600, 340)) #hide
ax = Axis(fig[1, 1]; xlabel="line integral p", ylabel="standard deviation of p", yscale=log10) #hide
lines!(ax, p, 1 ./ sqrt.(N0 .* exp.(-p)); label="1/√N") #hide
scatter!(ax, p, simulated; color=:darkorange, label="simulated") #hide
axislegend(ax; position=:lt) #hide
save("measurement_noise.png", fig) #hide
nothing #hide
# ![The noise of the line integral against the line integral](measurement_noise.png)

# Above a line integral of about 6, fewer than 25 photons arrive, and the noise grows faster than
# `1/√N`. A cell may then count none, or less than the offset, and `(I - D) / (F - D)` becomes 0 or
# negative: the simulation counts such cells as one photon, and `floor` of
# [`LineIntegralParameters`](@ref) clips their fraction. Such photon starvation behind metal causes
# streaks in the reconstruction; the iterative plans of CTReco weight all line integrals equally.
