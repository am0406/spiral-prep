// C++ twins of the hot functions of grow_track_graph.py, under the same names
// and signatures. The Python file is the reference; it uses these when the
// module is built and its own versions otherwise.
#include <chrono>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/string.h>

#include "grow_track_graph/fill.hpp"
#include "grow_track_graph/lattice.hpp"
#include "grow_track_graph/raster.hpp"
#include "grow_track_graph/refine.hpp"
#include "grow_track_graph/slim_mesh.hpp"
#include "grow_track_graph/trim.hpp"

namespace nb = nanobind;
namespace grow = vc::grow;
using namespace nb::literals;

namespace {

using Vector = nb::ndarray<nb::numpy, const double, nb::ndim<1>, nb::c_contig>;
using IdVector = nb::ndarray<nb::numpy, const int64_t, nb::ndim<1>, nb::c_contig>;
using PointsUV = nb::ndarray<nb::numpy, const double, nb::shape<-1, 2>, nb::c_contig>;
using PointsXYZ = nb::ndarray<nb::numpy, const double, nb::shape<-1, 3>, nb::c_contig>;
using Grid = nb::ndarray<nb::numpy, const double, nb::shape<-1, -1, 3>, nb::c_contig>;
using Simplices = nb::ndarray<nb::numpy, const int32_t, nb::shape<-1, 3>, nb::c_contig>;

template <typename T>
nb::object own(std::vector<T>&& values, std::initializer_list<size_t> shape)
{
    auto* held = new std::vector<T>(std::move(values));
    nb::capsule owner(held, [](void* pointer) noexcept { delete static_cast<std::vector<T>*>(pointer); });
    return nb::cast(nb::ndarray<nb::numpy, T>(held->data(), shape.size(), shape.begin(), owner));
}

nb::object own_mask(grow::Mask&& mask)  // 0 / 1 bytes, as a boolean array
{
    const size_t count = mask.size();
    return own(std::move(mask), {count}).attr("view")("?");
}

grow::Points points_of(const PointsUV& uv, const PointsXYZ& xyz)
{
    if (uv.shape(0) != xyz.shape(0))
        throw std::invalid_argument("uv and xyz have different lengths");
    return {uv.data(), xyz.data(), uv.shape(0)};
}

const int64_t* ids_of(const IdVector& ids, const grow::Points& points)
{
    if (ids.shape(0) != points.count)
        throw std::invalid_argument("track_ids and uv have different lengths");
    return ids.data();
}

template <typename Work>
auto without_gil(Work&& work)
{
    nb::gil_scoped_release release;
    return work();
}

// scipy's _gaussian_kernel1d (truncate=4), from the center outward. numpy
// computes it, because its exp and its sum round in their own way.
grow::GaussianFilter gaussian_filter(double sigma)
{
    const nb::module_ numpy = nb::module_::import_("numpy");
    const auto radius = static_cast<int64_t>(4.0 * sigma + 0.5);
    const nb::object x = numpy.attr("arange")(-radius, radius + 1);
    const nb::object phi = numpy.attr("exp")(nb::float_(-0.5 / (sigma * sigma)) * (x * x));
    const nb::object kernel = phi / phi.attr("sum")();
    const auto values = nb::cast<Vector>(kernel);
    return grow::GaussianFilter(std::vector<double>(values.data() + radius, values.data() + 2 * radius + 1));
}

// The bytes of a memory-mapped array, whatever their alignment.
const unsigned char* mapped(const nb::object& owner, const char* name, const char* dtype)
{
    const nb::object array = owner.attr(name);
    if (nb::cast<std::string>(array.attr("dtype").attr("str")) != dtype)
        throw nb::type_error((std::string(name) + " has an unexpected dtype").c_str());
    return nb::cast<nb::ndarray<nb::numpy, const uint8_t, nb::c_contig>>(array.attr("view")("u1")).data();
}

double seconds_since(std::chrono::steady_clock::time_point start)  // as round(seconds, 1)
{
    const std::chrono::duration<double> elapsed = std::chrono::steady_clock::now() - start;
    return std::round(elapsed.count() * 10.0) / 10.0;
}

class PyGrower {
public:
    PyGrower(nb::object tracks, nb::object crossings, const grow::Parameters& parameters)
        : tracks_(std::move(tracks)), crossings_(std::move(crossings)),
          grower_(stores(tracks_, crossings_), parameters) {}

    void grow(const nb::object& seed)
    {
        const auto row = nb::cast<int64_t>(tracks_.attr("validate_track")(seed));
        nb::gil_scoped_release release;
        auto start = std::chrono::steady_clock::now();
        grower_.grow_lattice(row);
        grower_.diag[grow::Count::grow_seconds] = seconds_since(start);
        start = std::chrono::steady_clock::now();
        grower_.finalize_graph();
        grower_.diag[grow::Count::graph_finalize_seconds] = seconds_since(start);
    }

    nb::dict refine_uv()
    {
        const nb::object empty = nb::module_::import_("numpy").attr("empty");
        const grow::RefineStats stats = grow::refine_uv(grower_, [&](size_t size) {
            const nb::object array = empty(size);
            double* data = nb::cast<nb::ndarray<nb::numpy, double, nb::ndim<1>, nb::c_contig>>(array).data();
            return grow::NumpyVector{data, size, [array] { return nb::cast<double>(array.attr("dot")(array)); }};
        });
        nb::dict out;
        out["nodes"] = stats.nodes;
        out["median_shift"] = stats.median_shift;
        out["p95_shift"] = stats.p95_shift;
        return out;
    }

    nb::tuple surface_points_arcs(double rast_extrap) const
    {
        grow::SurfacePoints points = grower_.surface_points_arcs(rast_extrap);
        const size_t count = points.arcs.size();
        return nb::make_tuple(own(std::move(points.uv), {count, 2}), own(std::move(points.xyz), {count, 3}),
                              own(std::move(points.track_ids), {count}), own(std::move(points.arcs), {count}));
    }

    int publish_consensus_gaps(PointsUV uv, PointsXYZ xyz, double window, double tol, double reach_uv,
                               int min_neighbors, double max_extend)
    {
        nb::gil_scoped_release release;
        return grower_.publish_consensus_gaps(uv.data(), xyz.data(), uv.shape(0), window, tol, reach_uv,
                                              min_neighbors, max_extend);
    }

    nb::tuple fill_points(const nb::dict& kept_arcs, double spacing, double fill_gap) const
    {
        std::vector<std::vector<double>> kept;
        for (const int32_t track : grower_.accepted()) {
            const nb::int_ row(grower_.row(track));
            auto& arcs = kept.emplace_back();
            if (kept_arcs.contains(row)) {
                const auto values = nb::cast<Vector>(kept_arcs[row]);
                arcs.assign(values.data(), values.data() + values.size());
            }
        }
        grow::FillPoints points = grow::fill_points(grower_, kept, spacing, fill_gap);
        const size_t count = points.uv.size() / 2;
        return nb::make_tuple(own(std::move(points.uv), {count, 2}), own(std::move(points.xyz), {count, 3}));
    }

    nb::list accepted() const
    {
        nb::list rows;
        for (const int32_t track : grower_.accepted())
            rows.append(grower_.row(track));
        return rows;
    }

    nb::list discarded() const
    {
        nb::list rows;
        for (const int64_t row : grower_.discarded_rows())
            rows.append(row);
        return rows;
    }

    nb::dict diag() const
    {
        nb::dict out;
        for (const grow::Count key : grower_.diag.order) {
            const double value = grower_.diag.value[static_cast<size_t>(key)];
            const char* name = grow::kCountNames[static_cast<size_t>(key)];
            if (key == grow::Count::grow_seconds || key == grow::Count::graph_finalize_seconds)
                out[name] = value;
            else
                out[name] = static_cast<int64_t>(value);
        }
        return out;
    }

    // For inspection: anchors (s, u, v), cleared spans (lo, hi) and evidence
    // (s, u, v, partner row, position on the partner) per accepted track.
    nb::dict tracks() const
    {
        nb::dict out;
        for (const int32_t track : grower_.accepted()) {
            const grow::TrackUV& tuv = grower_.track_uv(track);
            nb::list anchors, spans, evidence;
            for (const grow::Anchor& a : tuv.anchors)
                anchors.append(nb::make_tuple(a.s, a.u, a.v));
            for (const grow::Span& span : tuv.ok_spans)
                spans.append(nb::make_tuple(span.lo, span.hi));
            for (const grow::Evidence& e : tuv.evidence)
                evidence.append(nb::make_tuple(e.s, e.u, e.v, grower_.row(e.partner), e.s_partner));
            out[nb::int_(grower_.row(track))] = nb::make_tuple(anchors, spans, evidence);
        }
        return out;
    }

private:
    static grow::Stores stores(const nb::object& tracks, const nb::object& crossings)
    {
        // The .vctracks arrays are files of their own and therefore aligned.
        grow::Stores out;
        out.track_count = nb::cast<int64_t>(tracks.attr("track_count"));
        out.coordinates = reinterpret_cast<const int32_t*>(mapped(tracks, "coordinates", "<i4"));
        out.offsets = reinterpret_cast<const int64_t*>(mapped(tracks, "offsets", "<i8"));
        out.family_codes = reinterpret_cast<const int8_t*>(mapped(tracks, "family_codes", "|i1"));
        out.arclengths = reinterpret_cast<const double*>(mapped(tracks, "arclengths", "<f8"));
        out.crossing_offsets = {mapped(crossings, "offsets", "<i8")};
        out.partners = {mapped(crossings, "partners", "<i4")};
        out.self_local = {mapped(crossings, "self_local", "<i4")};
        out.partner_local = {mapped(crossings, "partner_local", "<i4")};
        out.positions = {mapped(crossings, "positions", "<f8")};
        return out;
    }

    nb::object tracks_, crossings_;  // keep the mappings alive
    grow::GraphLatticeGrower grower_;
};

nb::object trim_offsheet_points(PointsUV uv, PointsXYZ xyz, IdVector track_ids, double residual_tol,
                                int iterations, int window)
{
    const grow::Points points = points_of(uv, xyz);
    const int64_t* ids = ids_of(track_ids, points);
    return own_mask(without_gil([&] {
        return grow::trim_offsheet_points(points, ids, residual_tol, iterations, window);
    }));
}

nb::object z_consistency_trim(PointsUV uv, PointsXYZ xyz, IdVector track_ids, double cell,
                              double sigma_cells, double tol, int window)
{
    const grow::Points points = points_of(uv, xyz);
    const int64_t* ids = ids_of(track_ids, points);
    const grow::GaussianFilter smooth = gaussian_filter(sigma_cells);
    return own_mask(without_gil([&] {
        return grow::z_consistency_trim(points, ids, cell, tol, window, smooth);
    }));
}

nb::object irls_trim(PointsUV uv, PointsXYZ xyz, double cell, double sigma_cells, int iterations,
                     double tau, double residual_tol)
{
    const grow::Points points = points_of(uv, xyz);
    const grow::GaussianFilter smooth = gaussian_filter(sigma_cells);
    return own_mask(without_gil([&] {
        return grow::irls_trim(points, cell, iterations, tau, residual_tol, smooth);
    }));
}

nb::dict sheet_thickness_stats(PointsUV uv, PointsXYZ xyz, double cell, double thick_tol)
{
    const grow::Thickness found = without_gil([&] { return grow::sheet_thickness(points_of(uv, xyz), cell, thick_tol); });
    nb::dict out;
    out["thick_cell_frac"] = static_cast<double>(found.thick) / static_cast<double>(std::max<int64_t>(1, found.cells));
    out["thickness_cells"] = found.cells;
    return out;
}

// The triangulation Qhull makes. scipy lists neighbors by opposite vertex.
grow::Triangles qhull_triangles(const PointsUV& uv)
{
    const nb::object delaunay = nb::module_::import_("scipy.spatial").attr("Delaunay")(uv);
    const auto simplices = nb::cast<Simplices>(delaunay.attr("simplices"));
    const auto neighbors = nb::cast<Simplices>(delaunay.attr("neighbors"));
    grow::Triangles mesh;
    for (size_t t = 0; t < simplices.shape(0); ++t) {
        mesh.vertices.push_back({simplices(t, 0), simplices(t, 1), simplices(t, 2)});
        mesh.neighbors.push_back({neighbors(t, 2), neighbors(t, 0), neighbors(t, 1)});
    }
    return mesh;
}

// Rasterizes over the exact Delaunay triangulation or, on request, Qhull's.
// They differ only where four or more points lie on one circle. Points on one
// line always go to Qhull, which refuses them in its own words.
grow::Raster raster_of(const PointsUV& uv, const double* xyz, double spacing, double support_radius, bool qhull)
{
    const grow::Points points{uv.data(), xyz, uv.shape(0)};
    for (size_t i = 0; i < 2 * points.count; ++i)
        if (!(std::abs(points.uv[i]) < 1e6))  // NaN or far out: the solver failed
            throw std::invalid_argument("uv is not finite or out of range");
    grow::Triangles mesh;
    if (qhull || grow::nearly_collinear(points))
        mesh = qhull_triangles(uv);
    return without_gil([&] {
        if (mesh.vertices.empty())
            mesh = grow::Delaunay::triangulate(points.uv, points.count);
        return grow::Rasterizer(points, mesh, spacing, support_radius).run();
    });
}

nb::object own_grid(std::vector<double>&& xyz, const grow::Shape& shape)
{
    return own(std::move(xyz), {static_cast<size_t>(shape.rows), static_cast<size_t>(shape.columns), 3});
}

nb::tuple rasterize(PointsUV uv, PointsXYZ xyz, double spacing, double support_radius, bool smooth,
                    const nb::object& /*query_workers*/, bool qhull)
{
    const grow::Points points = points_of(uv, xyz);
    if (!points.count)
        throw std::invalid_argument("zero-size array to reduction operation minimum which has no identity");
    grow::Raster raster = raster_of(uv, xyz.data(), spacing, support_radius, qhull);
    if (smooth)
        grow::masked_gaussian_smooth(raster.xyz.data(), raster.shape, gaussian_filter(2.0));
    nb::list shape;
    shape.append(raster.shape.rows);
    shape.append(raster.shape.columns);
    nb::dict stats;
    stats["grid_shape"] = shape;
    stats["valid_vertices"] = raster.valid;
    stats["support_radius"] = support_radius;
    stats["spacing"] = spacing;
    stats["input_points"] = points.count;
    return nb::make_tuple(own_grid(std::move(raster.xyz), raster.shape), stats);
}

grow::Shape shape_of(const Grid& grid)
{
    return {static_cast<int64_t>(grid.shape(0)), static_cast<int64_t>(grid.shape(1))};
}

nb::object masked_gaussian_smooth(Grid grid, double sigma)
{
    std::vector<double> xyz(grid.data(), grid.data() + grid.size());
    const grow::GaussianFilter smooth = gaussian_filter(sigma);
    without_gil([&] { grow::masked_gaussian_smooth(xyz.data(), shape_of(grid), smooth); });
    return own_grid(std::move(xyz), shape_of(grid));
}

nb::tuple mask_folded_cells(Grid grid, int dilate, double normal_sigma)
{
    std::vector<double> xyz(grid.data(), grid.data() + grid.size());
    const grow::GaussianFilter smooth = gaussian_filter(normal_sigma);
    const int64_t masked = without_gil([&] {
        return grow::mask_folded_cells(xyz.data(), shape_of(grid), dilate, smooth);
    });
    nb::dict stats;
    stats["fold_masked_vertices"] = masked;
    return nb::make_tuple(own_grid(std::move(xyz), shape_of(grid)), stats);
}

// The solver is libigl's, called through its Python package as in the Python version.
nb::object solve_slim(const grow::SlimMesh& mesh, int iterations)
{
    const nb::module_ numpy = nb::module_::import_("numpy"), igl = nb::module_::import_("igl");
    const nb::object fortran = numpy.attr("asfortranarray");
    auto copy = [&](auto values, size_t columns) {
        const size_t rows = values.size() / columns;
        return fortran(own(std::move(values), {rows, columns}));
    };
    const nb::object data = igl.attr("slim_precompute")(
        copy(mesh.xyz, 3), copy(mesh.faces, 3), copy(mesh.uv, 2), igl.attr("SYMMETRIC_DIRICHLET"),
        numpy.attr("zeros")(0, numpy.attr("int32")), fortran(numpy.attr("zeros")(nb::make_tuple(0, 2))), 0.0);
    return numpy.attr("ascontiguousarray")(igl.attr("slim_solve")(data, iterations));
}

nb::tuple slim_reparameterize(Grid grid, double spacing, int decimate, int iterations,
                              const nb::object& /*query_workers*/, bool fine_raster, double fold_normal_sigma,
                              int fold_dilate, bool qhull)
{
    if (fine_raster)
        throw std::invalid_argument("fine_raster is only available in the Python version");
    nb::dict stats;
    const grow::SlimMesh mesh(grid.data(), shape_of(grid), spacing, decimate);
    if (mesh.vertex_count() < 16) {
        stats["slim"] = "skipped: too few vertices";
        return nb::make_tuple(grid, stats);
    }
    const std::pair<double, double> before = mesh.distortion(mesh.uv.data());
    const auto solved = nb::cast<PointsUV>(solve_slim(mesh, iterations));
    const std::pair<double, double> after = mesh.distortion(solved.data());
    // Rasterize the solved mesh directly.
    grow::Raster raster = raster_of(solved, mesh.xyz.data(), spacing, decimate * spacing, qhull);
    const int64_t masked = grow::mask_folded_cells(raster.xyz.data(), raster.shape, fold_dilate,
                                                   gaussian_filter(fold_normal_sigma));
    stats["slim_iterations"] = iterations;
    stats["mesh_vertices"] = mesh.vertex_count();
    stats["sd_energy_mean_before"] = before.first;
    stats["sd_energy_p95_before"] = before.second;
    stats["sd_energy_mean_after"] = after.first;
    stats["sd_energy_p95_after"] = after.second;
    stats["reraster_source"] = "decimated_slim_mesh";
    stats["reraster_valid_vertices"] = raster.valid;
    stats["fold_masked_vertices"] = masked;
    return nb::make_tuple(own_grid(std::move(raster.xyz), raster.shape), stats);
}

}  // namespace

NB_MODULE(grow_track_graph, module)
{
    nb::class_<PyGrower>(module, "GraphLatticeGrower")
        .def("__init__",
             [](PyGrower* self, nb::object tracks, nb::object crossings, double uv_radius,
                double pair_tol_abs, double pair_tol_frac, double transverse_frac, double extrap_limit,
                int min_obs, double min_track_arclength, double anchor_reach, int min_connect,
                double evidence_spacing, double rail_agree_frac, int rail_min_votes,
                double proposal_agree_frac, int span_witnesses, double witness_min_offset,
                double witness_max_offset, double witness_shear_tol, const std::string& graph_trim,
                double max_span, double blind_gap, bool anchor_corroborate, double growth_min_span) {
                 new (self) PyGrower(std::move(tracks), std::move(crossings),
                     {uv_radius, pair_tol_abs, pair_tol_frac, transverse_frac, extrap_limit, min_obs,
                      min_track_arclength, anchor_reach, min_connect, evidence_spacing, rail_agree_frac,
                      rail_min_votes, proposal_agree_frac, span_witnesses, witness_min_offset,
                      witness_max_offset, witness_shear_tol, graph_trim != "none", max_span, blind_gap,
                      anchor_corroborate, growth_min_span});
             },
             "tracks"_a, "crossings"_a, nb::kw_only(), "uv_radius"_a, "pair_tol_abs"_a = 6.0,
             "pair_tol_frac"_a = 0.25, "transverse_frac"_a = 0.6, "extrap_limit"_a = 200.0,
             "min_obs"_a = 2, "min_track_arclength"_a, "anchor_reach"_a, "min_connect"_a,
             "evidence_spacing"_a, "rail_agree_frac"_a, "rail_min_votes"_a, "proposal_agree_frac"_a,
             "span_witnesses"_a, "witness_min_offset"_a, "witness_max_offset"_a, "witness_shear_tol"_a,
             "graph_trim"_a, "max_span"_a, "blind_gap"_a, "anchor_corroborate"_a, "growth_min_span"_a)
        .def("grow", &PyGrower::grow, "seed"_a)
        .def("refine_uv", &PyGrower::refine_uv)
        .def("surface_points_arcs", &PyGrower::surface_points_arcs, "rast_extrap"_a = 100.0)
        .def("publish_consensus_gaps", &PyGrower::publish_consensus_gaps, "uv_kept"_a, "xyz_kept"_a,
             nb::kw_only(), "window"_a = 40.0, "tol"_a = 5.0, "reach_uv"_a = 50.0,
             "min_neighbors"_a = 30, "max_extend"_a = 120.0)
        .def("fill_points", &PyGrower::fill_points, "kept_arcs"_a, nb::kw_only(), "spacing"_a, "fill_gap"_a)
        .def_prop_ro("accepted", &PyGrower::accepted)
        .def_prop_ro("discarded", &PyGrower::discarded)
        .def_prop_ro("diag", &PyGrower::diag)
        .def("tracks", &PyGrower::tracks);

    module.def("trim_offsheet_points", &trim_offsheet_points, "uv"_a, "xyz"_a, "track_ids"_a, nb::kw_only(),
               "residual_tol"_a = 6.0, "iterations"_a = 2, "window"_a = 9);
    module.def("z_consistency_trim", &z_consistency_trim, "uv"_a, "xyz"_a, "track_ids"_a, nb::kw_only(),
               "cell"_a = 8.0, "sigma_cells"_a = 4.0, "tol"_a = 12.0, "window"_a = 9);
    module.def("irls_trim", &irls_trim, "uv"_a, "xyz"_a, nb::kw_only(), "cell"_a = 4.0,
               "sigma_cells"_a = 2.0, "iterations"_a = 3, "tau"_a = 5.0, "residual_tol"_a = 7.0);
    module.def("sheet_thickness_stats", &sheet_thickness_stats, "uv"_a, "xyz"_a, nb::kw_only(),
               "cell"_a = 24.0, "thick_tol"_a = 7.0);
    module.def("rasterize", &rasterize, "uv"_a, "xyz"_a, nb::kw_only(), "spacing"_a = 2.0,
               "support_radius"_a = 35.0, "smooth"_a = true, "query_workers"_a = nb::none(), "qhull"_a = false);
    module.def("masked_gaussian_smooth", &masked_gaussian_smooth, "grid"_a, "sigma"_a = 2.0);
    module.def("mask_folded_cells", &mask_folded_cells, "grid"_a, nb::kw_only(), "dilate"_a = 2,
               "normal_sigma"_a = 5.0);
    module.def("slim_reparameterize", &slim_reparameterize, "grid"_a, nb::kw_only(), "spacing"_a = 2.0,
               "decimate"_a = 4, "iterations"_a = 8, "query_workers"_a = nb::none(), "fine_raster"_a = false,
               "fold_normal_sigma"_a = 5.0, "fold_dilate"_a = 2, "qhull"_a = false);
}
