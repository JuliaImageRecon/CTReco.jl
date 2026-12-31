# # Compressed Sensing with Wavelets
#
# Compressed sensing reconstructs an image from few measurements, if the image can be described by few numbers. The
# numbers do not have to be pixels: a transform of the image can have only few large coefficients. This tutorial shows
# an image in the domain of a wavelet transform, and reconstructs a slice from 30 views with a penalty on its
# wavelet coefficients. The transform runs on the CPU.

using CTReco, ImagePhantoms, LinearOperatorCollection, Wavelets
include(joinpath(pkgdir(CTReco), "docs", "utils", "figures.jl")) #hide
include(joinpath(pkgdir(CTReco), "docs", "utils", "scans.jl")) #hide
nothing #hide

# ## Measuring few views
#
# The scan is the sparse one of [Sparse Views](@ref): the Shepp-Logan phantom on 128 × 128 pixels of 1 mm and 30
# parallel-beam views, simulated on a grid twice as fine.

grid = (; recoSize=(128, 128), spacing=(1, 1))
image = GridGeometry(grid.recoSize; grid.spacing, center=(0, 0))
fine = GridGeometry((256, 256); spacing=(0.5, 0.5), center=(0, 0))
shepp = shepp_logan(SheppLoganToft(); fovs=(128, 128))
x_true = Float32.(phantom(axiscoords(image, 1), axiscoords(image, 2), shepp, 2))
x_fine = Float32.(phantom(axiscoords(fine, 1), axiscoords(fine, 2), shepp, 2))
geometry = parallel_beam(; angles=range(0, pi, 31)[1:30], nu=192, nv=1, du=1.0)
data = CTScan(JosephProjector(fine, geometry) * x_fine, geometry);

# ## Looking at the wavelet domain
#
# A wavelet transform splits an image into a smaller, coarse version and the details that are missing in it, along `x`,
# along `y` and along both. It repeats this for the coarse version, so that the details are sorted by their size and
# their position. `WaveletOp` of
# [LinearOperatorCollection.jl](https://github.com/JuliaImageRecon/LinearOperatorCollection.jl) is this transform as an
# operator on the vector of all pixels. We choose the wavelet `sym4` of Wavelets.jl. The operator is orthogonal, so its
# adjoint `W'` transforms the coefficients back into the image:

W = WaveletOp(Float32; shape=grid.recoSize, wt=wavelet(WT.sym4))
coefficients(x) = reshape(W * vec(parent(x)), grid.recoSize)
frompixels = coefficients(x_true)
reshape(W' * vec(frompixels), grid.recoSize) ≈ x_true

# We compare the coefficients of the phantom with those of a filtered back projection of the 30 views:

x_fbp = reconstruct("fbp", data; grid...)
fig = coefficients_figure([("phantom", frompixels), ("FBP, 30 views", coefficients(x_fbp))]) #hide
save("wavelets_domain.png", fig) #hide
nothing #hide
# ![Wavelet coefficients of the phantom and of the filtered back projection](wavelets_domain.png)

# The coarse versions are in the lower left corner. Each step to the right or up shows details of half the size. The
# coefficients of the phantom are large only at the edges of its regions, and almost zero elsewhere. The streaks of the
# filtered back projection are spread over the whole image, and so are its coefficients.
#
# Few coefficients are therefore enough for the phantom. We keep only the largest 10 % and transform them back:

using LinearAlgebra
function keeplargest(c, fraction)
  smallest = partialsort(vec(abs.(c)), round(Int, fraction * length(c)); rev=true)
  reshape(W' * vec(c .* (abs.(c) .>= smallest)), size(c))
end
x_few = keeplargest(frompixels, 0.1)
round(norm(x_few - x_true) / norm(x_true); digits=3)

# The relative error is about 7 %, although 90 % of the coefficients are gone.

# ## Reconstructing with a penalty on the coefficients
#
# The reconstruction looks for an image that fits the data and has few large coefficients. It minimizes
#
# ```math
# \frac{1}{2} \lVert A x - y \rVert_2^2 + λ \lVert W x \rVert_1 ,
# ```
#
# where the 1-norm is the sum of the absolute values of the coefficients. This penalty is written as
# `Transformed(W, L1(λ))`. FISTA alternates two steps: it improves the fit to the data, and then reduces all
# coefficients by a small amount that is proportional to `λ`. Those smaller than this amount become zero, which removes
# the artifacts, while the large coefficients of the edges stay:

settings = (; grid..., solver="FISTA", iterations=200, enforcePositive=true)
x_plain = reconstruct("iterative", data; settings...)
x_wavelet = reconstruct("iterative", data; settings..., penalties=[Transformed(W, L1(2.0))]);

fig = images_figure([("phantom", x_true), ("FBP", x_fbp), ("FISTA", x_plain), ("FISTA + wavelets", x_wavelet)]; #hide
                    colorrange=(0, 0.4), truth=x_true, rows=2) #hide
save("wavelets_images.png", fig) #hide
nothing #hide
# ![Phantom and reconstructions from 30 views](wavelets_images.png)

# Without a penalty, FISTA fits the data with an image full of small artifacts. The wavelet penalty removes most of them. The
# coefficients of both images show how:

fig = coefficients_figure([("FISTA", coefficients(x_plain)), ("FISTA + wavelets", coefficients(x_wavelet))]) #hide
save("wavelets_result.png", fig) #hide
nothing #hide
# ![Wavelet coefficients of the reconstructions without and with the penalty](wavelets_result.png)

# With the penalty, most of the fine details are zero, and those at the edge of the head remain. The fine
# coefficients of the small structures inside are removed too, so their edges are smoother. A smaller `λ` keeps
# more of them and more of the artifacts.
#
# ## Trying other transforms
#
# Which transform suits best depends on the object. Another wavelet is another `wt`, for example `wavelet(WT.haar)` for
# regions with constant values. FISTA needs an orthogonal transform such as these. ADMM also takes other linear operators
# for `W`. Total variation, `TV(λ)`, penalizes the jumps between neighboring pixels in the same way, see
# [Sparse Views](@ref). [Reconstruction as an Inverse Problem](@ref) describes the problem and its solvers, and
# [Add Parameters of Your Own](@ref) shows how a penalty is built for the image grid.
