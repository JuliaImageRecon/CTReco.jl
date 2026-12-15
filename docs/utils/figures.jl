# Figures and helpers shared by the documentation pages (included with #hide).

using CairoMakie, LinearAlgebra

# relative error of a reconstruction (a Tomogram or an array) against the true image
relerr(x, x_true) = round(norm(parent(x) .- x_true) / norm(x_true); sigdigits=2)

# images side by side, in one gray scale, without axes; `images` are (title, array) pairs of 2D arrays
function images_figure(images; colorrange, size_per=260, rows=1)
  cols = cld(length(images), rows)
  fig = Figure(size=(size_per * cols, (size_per + 30) * rows))
  for (i, (title, img)) in enumerate(images)
    ax = Axis(fig[fld1(i, cols), mod1(i, cols)]; aspect=DataAspect(), title, xticksvisible=false,
              yticksvisible=false, xticklabelsvisible=false, yticklabelsvisible=false)
    heatmap!(ax, parent(img); colormap=:grays, colorrange)
  end
  fig
end

# axial slice `z` (top row) and sagittal slice `x` (bottom row, `z` up) of 3D images
function slices_figure(images; z, x, colorrange, size_per=240)
  fig = Figure(size=(size_per * length(images), 2 * size_per + 40))
  for (i, (title, img)) in enumerate(images), (j, s) in enumerate((parent(img)[:, :, z], parent(img)[x, :, :]))
    ax = Axis(fig[j, i]; aspect=DataAspect(), title=j == 1 ? title : "", xticksvisible=false, yticksvisible=false,
              xticklabelsvisible=false, yticklabelsvisible=false)
    heatmap!(ax, s; colormap=:grays, colorrange)
  end
  fig
end
