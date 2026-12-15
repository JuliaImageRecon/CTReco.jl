# Drawings of scans shared by the documentation pages (included with #hide): the scan from above, in
# 3D, the directions of its rays and the rays of a detector cell.

using CairoMakie
using LinearAlgebra: normalize
using Tomograms: axiscoords, spacing

# the outer faces of the voxels along dimension d
function image_extent(image, d)
  lo, hi = extrema(axiscoords(image, d))
  h = spacing(image)[d] / 2
  lo - h, hi + h
end

function image_square!(ax, image)
  (x0, x1), (y0, y1) = image_extent(image, 1), image_extent(image, 2)
  poly!(ax, Rect2f(x0, y0, x1 - x0, y1 - y0); color=(:gray, 0.3), strokecolor=:gray40, strokewidth=1)
end

# fan beams from above: the image (gray square), the source of every view (gray dots), and for the
# first view the source, some rays (orange) and the detector (blue); `scans` are (title, geometry)
function topview_figure(scans, image; limits, size_per=300)
  fig = Figure(size=(size_per * length(scans), size_per + 40))
  for (j, (title, g)) in enumerate(scans)
    ax = Axis(fig[1, j]; aspect=DataAspect(), title, limits, xlabel="x (mm)", ylabel=j == 1 ? "y (mm)" : "")
    image_square!(ax, image)
    scatter!(ax, g.source[1, :], g.source[2, :]; color=:gray60, markersize=4)
    cells = [ray(g, iu) for iu in 1:detectorsize(g)[1]]
    xy(p) = Point2f(p[1], p[2])
    linesegments!(ax, [xy(a) => xy(b) for (a, b) in cells[round.(Int, range(1, length(cells), 9))]]; color=(:orange, 0.6))
    lines!(ax, [xy(b) for (_, b) in cells]; color=:steelblue, linewidth=4)
    scatter!(ax, [xy(g.source[:, 1])]; color=:orange, markersize=12)
  end
  fig
end

# cone beams in 3D: the image (gray box), the path of the source (orange line), and for the view
# `view` the source, some rays and the detector (blue); `scans` are (title, geometry, view)
function cone_scans_figure(scans, image; size_per=430)
  fig = Figure(size=(size_per * length(scans), size_per))
  for (j, (title, g, view)) in enumerate(scans)
    ax = Axis3(fig[1, j]; title, aspect=:data, azimuth=1.2pi, elevation=0.12pi, xlabel="x (mm)", ylabel="y (mm)",
               zlabel="z (mm)", protrusions=(50, 20, 20, 20))
    ext = [image_extent(image, d) for d in 1:3]
    corners = [Point3f(a, b, c) for a in ext[1], b in ext[2], c in ext[3]]
    linesegments!(ax, [corners[i] => corners[j] for i in eachindex(corners), j in eachindex(corners)
                       if i < j && count(corners[i] .!= corners[j]) == 1]; color=:gray40)
    lines!(ax, Point3f.(eachcol(g.source)); color=(:orange, 0.6))
    source, center, u, v = (Point3f(a[:, view]) for a in (g.source, g.center, g.u, g.v))
    nu, nv = detectorsize(g)
    cell(iu, iv) = Point3f(center + (iu - (nu + 1) / 2) * u + (iv - (nv + 1) / 2) * v)
    linesegments!(ax, [source => cell(iu, iv) for iu in range(1, nu, 5) for iv in range(1, nv, 3)]; color=(:orange, 0.5))
    detector = [cell(0.5, 0.5), cell(nu + 0.5, 0.5), cell(nu + 0.5, nv + 0.5), cell(0.5, nv + 0.5)]
    mesh!(ax, detector, [1 2 3; 1 3 4]; color=(:steelblue, 0.35), transparency=true)
    lines!(ax, detector[[1, 2, 3, 4, 1]]; color=:steelblue)
    scatter!(ax, [source]; color=:orange, markersize=12)
  end
  fig
end

# the directions of the rays of all views of parallel beams, as lines through the center of the
# image; `scans` are (title, geometry)
function directions_figure(scans, image; reach, size_per=300)
  fig = Figure(size=(size_per * length(scans), size_per + 30))
  for (j, (title, g)) in enumerate(scans)
    ax = Axis(fig[1, j]; aspect=DataAspect(), title, limits=(-reach, reach, -reach, reach))
    hidedecorations!(ax)
    image_square!(ax, image)
    directions = [Point2f(normalize(g.direction[1:2, k])) for k in 1:nviews(g)]
    linesegments!(ax, [-reach * p => reach * p for p in directions]; color=:orange, linewidth=0.6)
  end
  fig
end

# the data of 2D scans, detector cell against view, each with its own color range; `sinograms` are
# (title, label of the colorbar, array)
function sinograms_figure(sinograms; size_per=420)
  fig = Figure(size=(size_per * length(sinograms), 320))
  for (j, (title, label, y)) in enumerate(sinograms)
    ax = Axis(fig[1, 2j-1]; title, xlabel="view", ylabel="cell (u)")
    hm = heatmap!(ax, permutedims(y[:, 1, :]); colormap=:grays)
    Colorbar(fig[1, 2j], hm; label)
  end
  fig
end

# the rays of three detector cells of width `du` through pixels of width `dx`, for each number of rays
# per cell in `counts`
function cell_rays_figure(counts; du, dx, size_per=330)
  fig = Figure(size=(size_per * length(counts), size_per))
  half, height = 1.5du, 2.5du
  for (j, n) in enumerate(counts)
    ax = Axis(fig[1, j]; aspect=DataAspect(), title=n == 1 ? "one ray per cell" : "$n rays per cell",
              limits=(-half - dx, half + dx, -2dx, height + dx), xlabel="u (mm)")
    hideydecorations!(ax)
    hidexdecorations!(ax; label=false, ticks=false, ticklabels=false)
    for a in -half:dx:half
      lines!(ax, [a, a], [dx, height]; color=:gray70, linewidth=0.8)
    end
    for b in dx:dx:height
      lines!(ax, [-half, half], [b, b]; color=:gray70, linewidth=0.8)
    end
    for c in (-du, 0, du)
      for s in 1:n
        a = c + ((s - 0.5) / n - 0.5) * du
        lines!(ax, [a, a], [-0.5dx, height + dx]; color=:orange, linewidth=2)
      end
      lines!(ax, [c - 0.47du, c + 0.47du], [-dx, -dx]; color=:steelblue, linewidth=6)
    end
  end
  fig
end

# the field of view of fan beams from above: the region the scan measures (green circle), the box of
# the image around it (gray), and for the first view the source, the fan (orange) and the detector
# (blue); `scans` are (title, geometry)
function fov_figure(scans; limits, size_per=330)
  fig = Figure(size=(size_per * length(scans), size_per + 40))
  for (j, (title, g)) in enumerate(scans)
    ax = Axis(fig[1, j]; aspect=DataAspect(), title, limits, xlabel="x (mm)", ylabel=j == 1 ? "y (mm)" : "")
    (w, h), (x, y) = fov(g), fov_center(g)
    poly!(ax, Rect2f(x - w / 2, y - h / 2, w, h); color=(:gray, 0.2), strokecolor=:gray40, strokewidth=1)
    xy(p) = Point2f(p[1], p[2])
    rays = [ray(g, iu) for iu in 1:detectorsize(g)[1]]
    source = xy(first(rays)[1])
    fan = [source, xy(first(rays)[2]), xy(last(rays)[2])]
    poly!(ax, fan; color=(:orange, 0.25), strokecolor=:orange, strokewidth=1)
    lines!(ax, [xy(b) for (_, b) in rays]; color=:steelblue, linewidth=4)
    lines!(ax, [Point2f(x + w / 2 * cos(a), y + h / 2 * sin(a)) for a in range(0, 2pi, 100)]; color=:seagreen, linewidth=2)
    scatter!(ax, [source]; color=:orange, markersize=12)
  end
  fig
end
